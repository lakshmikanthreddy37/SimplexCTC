#!/usr/bin/env python3
"""Literature-comparator stress benchmark and k* step-recovery simulation.

Tier 2.3 repairs RC-V2-11..RC-V2-13:
- C5 uses a scale-invariant subcompositional ILR balance on CP10K relative
  frequencies with a fixed CP10K-scale pseudocount and matched
  B_cluster - B_pseudo patient pairs.
- C4 implements the authentic frozen WP4 matched-pair estimator: exact-k
  summed pseudo-cluster vs intact cluster, two-direction hypergeometric
  downsampling to min(L_nat, L_pseudo), min_keep_frac=0.25, frozen
  equal-weight log2(1 + CP10K) 40-gene score, and patient-level paired
  differences S(nat) - S(pseudo).
- CSV effect labels are `NULL_EFFECT` / `ALT_EFFECT` (never raw `NULL`/`ALT`),
  eliminating the pandas default-NA parse trap.

All outputs are explicitly synthetic simulation results; no biological or
clinical validation is claimed.
"""
from __future__ import annotations

import csv
import hashlib
import json
import math
import multiprocessing as mp
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import fallback_engine as eng  # noqa: E402

OUT = ROOT / "results" / "reproduced" / "pipeline"
CKPT = OUT / "checkpoints"
COUNTS_NPZ = ROOT / "data/external_cohorts/GSE111065_raw/derived/GSE111065_counts_and_logcpm.npz"
PANEL_CSV = ROOT / "results" / "tables" / "SUPPLEMENTARY_TABLE_40_GENE_PANEL.csv"

METHODS = [
    "C1_naive_cell_level_wilcoxon_t",
    "C2_cp10k_unmatched_no_k",
    "C3_log_before_average_pseudo",
    "C4_frozen_wp4_40gene_scalar",
    "C5_aitchison_ilr_balance",
    "C6_celluquence_v2_tripartite_simplex",
]
G = 60
PANEL_G = 40
NONPANEL_G = 20
P_PATIENTS = 6
N_REPLICATES = 300
ALPHA = 0.05
TRUE_EFFECT_LOG_SHIFT = 0.60
BETA_BASELINE = 0.6
L_CELL = 2000.0
SEED = 20261219
K_GRID = [2, 3, 4, 6, 8]
KSTAR_REPS = 500
KSTAR_P_GRID = [6, 12, 20]
EFFECT_NULL = "NULL_EFFECT"
EFFECT_ALT = "ALT_EFFECT"
C5_TAU_CP10K = 0.5
C5_TARGET_PANEL_GENES = 10
C4_MIN_KEEP_FRAC = 0.25
C4_MIN_POST_MATCH_DEPTH = 1000


def stable_seed(*parts) -> int:
    return int(hashlib.sha256("|".join(str(x) for x in parts).encode()).hexdigest()[:8], 16)


def _load_profiles():
    panel_rows = list(csv.DictReader(PANEL_CSV.open(newline="", encoding="utf-8")))
    panel_symbols = [r["gene_symbol"] for r in panel_rows]
    z = np.load(COUNTS_NPZ, allow_pickle=True)
    genes = [str(g) for g in z["genes"].tolist()]
    idx = {g: i for i, g in enumerate(genes)}
    counts = np.asarray(z["counts"], dtype=np.float64)
    tot = counts.sum(axis=1)
    sub = counts[:, [idx[g] for g in panel_symbols]]
    prof = (sub / tot[:, None] * 1e4).mean(axis=0)
    prof = prof / prof.sum()
    # 60-gene synthetic universe: 40 empirical panel genes + 20 orthogonal
    # synthetic non-panel/escort genes (never presented as real annotations).
    p60 = np.zeros(G, dtype=np.float64)
    p60[:PANEL_G] = 0.75 * prof
    p60[PANEL_G:] = 0.25 / NONPANEL_G
    p60 /= p60.sum()
    all_names = panel_symbols + [f"SYN_ORTHOGONAL_ESCORT_{i:02d}" for i in range(NONPANEL_G)]
    # Escort profiles concentrated on orthogonal synthetic genes:
    # 0 platelet, 1 CAF, 2 endothelial (CD45-), 3 WBC (CD45+).
    E = np.zeros((G, 4), dtype=np.float64)
    for ci in range(4):
        v = np.zeros(G, dtype=np.float64)
        sl = slice(PANEL_G + 5 * ci, PANEL_G + 5 * (ci + 1))
        v[sl] = 0.85 / 5.0
        v += 0.15 * p60
        E[:, ci] = v / v.sum()
    return panel_symbols, prof, p60, all_names, E


PANEL_SYMBOLS, PANEL_PROFILE, P60, ALL_NAMES, ESCORT_BASIS = _load_profiles()
ESCORT_BASIS_NORM = ESCORT_BASIS / ESCORT_BASIS.sum(axis=0, keepdims=True)
EF_BASIS = eng.module_indicator_subspace(ALL_NAMES, eng.CLUSTER_BIO_GENES)


def _normalize(v: np.ndarray) -> np.ndarray:
    v = np.maximum(np.asarray(v, dtype=np.float64), 0.0)
    s = v.sum()
    return v / s if s > 0 else np.full_like(v, 1.0 / len(v))


def _simulate_replicate(rng: np.random.Generator, cfg: dict) -> dict:
    dilution = float(cfg.get("denominator_dilution", 1.0))
    pcr = bool(cfg.get("pcr_duplication", False))
    esc_frac = float(cfg.get("escort_fraction", 0.0))
    esc_type = cfg.get("escort_type", "CD45neg_platelet_CAF_endothelial")
    sigma = float(cfg.get("sigma_delta", 0.0))
    effect_level = str(cfg.get("effect_level", EFFECT_NULL))
    k = int(cfg.get("k", 4))
    beta = float(cfg.get("beta", BETA_BASELINE))
    random_panel = bool(cfg.get("random_panel", False))
    if random_panel:
        panel_idx = np.sort(rng.choice(G, size=PANEL_G, replace=False))
    else:
        panel_idx = np.arange(PANEL_G)
    nonpanel_idx = np.setdiff1d(np.arange(G), panel_idx)

    esc_profile = ESCORT_BASIS.mean(axis=1)
    if esc_type == "CD45neg_platelet_CAF_endothelial":
        esc_profile = ESCORT_BASIS[:, :3].mean(axis=1)
    elif esc_type == "CD45pos_WBC":
        esc_profile = ESCORT_BASIS[:, 3]
    else:
        esc_profile = ESCORT_BASIS.mean(axis=1)

    eff = np.zeros(G, dtype=np.float64)
    if effect_level == EFFECT_ALT:
        eff[panel_idx[: min(10, len(panel_idx))]] = TRUE_EFFECT_LOG_SHIFT
        eff -= float(P60 @ eff)

    # Gene-specific stress inside the curated 4-module indicator subspace.
    stress = np.zeros(G, dtype=np.float64)
    if sigma > 0:
        coeff = rng.normal(0.0, 1.0, size=EF_BASIS.shape[1])
        v = EF_BASIS @ coeff
        v -= float(P60 @ v)
        var = float(P60 @ (v * v))
        if var > 0:
            stress = v * (sigma / math.sqrt(var))

    def draw(L: float, q: np.ndarray) -> np.ndarray:
        if pcr:
            r_nb = 2.0
            mu = L * q
            return rng.negative_binomial(r_nb, r_nb / (r_nb + np.maximum(mu, 1e-9))).astype(np.float64)
        return rng.multinomial(int(round(L)), q).astype(np.float64)

    cluster = np.zeros((P_PATIENTS, G), dtype=np.float64)
    single = np.zeros((P_PATIENTS, G), dtype=np.float64)
    pseudo = np.zeros((P_PATIENTS, G), dtype=np.float64)
    cells = []
    for i in range(P_PATIENTS):
        u = rng.normal(0.0, 0.25, size=G)
        q_single = _normalize(P60 * np.exp(u))
        q_cluster = _normalize(P60 * np.exp(u + eff + stress))
        if esc_frac > 0:
            q_cluster = _normalize((1.0 - esc_frac) * q_cluster + esc_frac * esc_profile)
        single[i] = draw(L_CELL, q_single)
        per_cell_L = L_CELL * (float(k) ** (beta - 1.0))
        cell_arr = np.zeros((k, G), dtype=np.float64)
        for ci in range(k):
            cell_arr[ci] = draw(per_cell_L, q_cluster)
        cluster[i] = cell_arr.sum(axis=0)
        # Exact-k summed pseudo-cluster from k independent single-CTC draws at
        # the single-cell library depth (matching the frozen WP4 pseudo arm).
        pseudo_arr = np.zeros((k, G), dtype=np.float64)
        for ci in range(k):
            pseudo_arr[ci] = draw(L_CELL, q_single)
        pseudo[i] = pseudo_arr.sum(axis=0)
        if dilution != 1.0:
            cluster[i, nonpanel_idx] *= dilution
            cell_arr[:, nonpanel_idx] *= dilution
        cells.append(cell_arr)
    return {
        "cluster": cluster, "single": single, "pseudo": pseudo, "cells": cells,
        "panel_idx": panel_idx, "nonpanel_idx": nonpanel_idx,
    }


def _paired_t_p(est: np.ndarray) -> float:
    est = np.asarray(est, dtype=np.float64)
    est = est[np.isfinite(est)]
    if len(est) < 2:
        return 1.0
    sd = float(np.std(est, ddof=1))
    if sd == 0.0:
        return 0.0 if abs(float(np.mean(est))) > 0 else 1.0
    return float(stats.ttest_1samp(est, 0.0).pvalue)


def _panel_cp10k(x: np.ndarray, panel_idx: np.ndarray) -> np.ndarray:
    """Endogenous-library CP10K (denominator includes all G genes)."""
    tot = np.maximum(x.sum(axis=-1, keepdims=True), 1.0)
    return x[..., panel_idx] / tot * 1e4


def _panel_only_cp10k(x: np.ndarray, panel_idx: np.ndarray) -> np.ndarray:
    """Panel-restricted CP10K (denominator sums only the 40 selected genes)."""
    sub = x[..., panel_idx]
    tot = np.maximum(sub.sum(axis=-1, keepdims=True), 1.0)
    return sub / tot * 1e4


def _wp4_40gene_score(counts: np.ndarray, panel_idx: np.ndarray) -> np.ndarray:
    """Frozen WP4 score: equal-weight mean_g log2(CP10K_endogenous_g + 1).

    The CP10K denominator is the full endogenous library (all simulated G
    genes), exactly as in frozen WP4 `score_40_gene_cluster_bio`.
    """
    arr = np.asarray(counts, dtype=np.float64)
    L_endo = np.maximum(arr.sum(axis=-1, keepdims=True), 1.0)
    cp10k = arr[..., panel_idx] / L_endo * 1e4
    return np.log2(cp10k + 1.0).mean(axis=-1)


def _alt_ilr_balance(x: np.ndarray, panel_idx: np.ndarray,
                     tau: float = C5_TAU_CP10K,
                     n_target: int = C5_TARGET_PANEL_GENES) -> np.ndarray:
    """Scale-invariant subcompositional ILR balance on the panel closure.

    CP10K relative frequencies are formed within the 40 selected panel genes
    (so non-panel denominator dilution cancels), a fixed relative pseudocount
    `tau` on the CP10K scale is added, and the CLR/ILR balance contrasts the
    first `n_target` biological panel genes against the remaining internal
    non-diluted panel reference genes.
    """
    sub = np.asarray(x, dtype=np.float64)[..., panel_idx]
    tot = np.maximum(sub.sum(axis=-1, keepdims=True), 1.0)
    cp10k = sub / tot * 1e4
    lx = np.log(cp10k + float(tau))
    clr = lx - lx.mean(axis=-1, keepdims=True)
    nt = min(int(n_target), clr.shape[-1] // 2)
    n_ref = int(clr.shape[-1]) - nt
    ilr_norm = math.sqrt(nt * n_ref / float(nt + n_ref))
    return ilr_norm * (clr[..., :nt].mean(axis=-1) - clr[..., nt:].mean(axis=-1))


def _run_methods(data: dict, cfg: dict, rng: np.random.Generator | None = None) -> dict:
    cluster = data["cluster"]
    single = data["single"]
    cells = data["cells"]
    panel_idx = data["panel_idx"]
    out = {}

    # C1 naive cell-level Wilcoxon/t: all cluster cells vs all single cells.
    cell_scores = []
    for arr in cells:
        cp = _panel_cp10k(arr, panel_idx)
        cell_scores.extend(np.log2(cp + 1.0).mean(axis=1).tolist())
    single_cp = _panel_cp10k(single, panel_idx)
    single_scores = np.log2(single_cp + 1.0).mean(axis=1)
    cell_scores = np.asarray(cell_scores, dtype=np.float64)
    try:
        p_c1 = float(stats.mannwhitneyu(cell_scores, single_scores, alternative="two-sided").pvalue)
    except Exception:
        p_c1 = 1.0
    out["C1_naive_cell_level_wilcoxon_t"] = {
        "estimate": float(cell_scores.mean() - single_scores.mean()),
        "pvalue": p_c1, "reject": p_c1 < ALPHA,
    }

    # C2 CP10K unmatched no k.
    c2_est = _panel_cp10k(cluster, panel_idx).mean(axis=1) - _panel_cp10k(single, panel_idx).mean(axis=1)
    p_c2 = _paired_t_p(c2_est)
    out["C2_cp10k_unmatched_no_k"] = {
        "estimate": float(np.mean(c2_est)), "pvalue": p_c2, "reject": p_c2 < ALPHA,
    }

    # C3 log-before-average pseudocount: gene-wise log2(panel-only CP10K + 1)
    # averaged over the selected panel genes.
    c3_c = np.log2(_panel_only_cp10k(cluster, panel_idx) + 1.0).mean(axis=1)
    c3_s = np.log2(_panel_only_cp10k(single, panel_idx) + 1.0).mean(axis=1)
    c3_est = c3_c - c3_s
    p_c3 = _paired_t_p(c3_est)
    out["C3_log_before_average_pseudo"] = {
        "estimate": float(np.mean(c3_est)), "pvalue": p_c3, "reject": p_c3 < ALPHA,
    }

    # C4 authentic frozen WP4 matched-pair estimator: exact-k summed
    # pseudo-cluster vs intact cluster, two-direction multivariate
    # hypergeometric downsampling to min(L_nat, L_pseudo) with
    # min_keep_frac=0.25, frozen equal-weight log2(1 + CP10K_endo) 40-gene
    # score, and patient-level paired differences S(nat) - S(pseudo).
    pseudo = data["pseudo"]
    if rng is None:
        rng = np.random.default_rng(stable_seed("WP-V2-3-C4", cfg.get("condition", ""), SEED))
    c4_diffs = []
    c4_rejected_pairs = 0
    for i in range(P_PATIENTS):
        c_nat = np.rint(cluster[i]).astype(np.int64)
        c_pse = np.rint(pseudo[i]).astype(np.int64)
        L_nat = int(c_nat.sum())
        L_pse = int(c_pse.sum())
        target = min(L_nat, L_pse)
        if (L_nat <= 0 or L_pse <= 0
                or (target / L_nat) < C4_MIN_KEEP_FRAC
                or (target / L_pse) < C4_MIN_KEEP_FRAC
                or target < C4_MIN_POST_MATCH_DEPTH):
            c4_rejected_pairs += 1
            continue
        nat_ds = (eng.multivariate_hypergeom_downsample(c_nat, target, rng)
                  if target < L_nat else c_nat)
        pse_ds = (eng.multivariate_hypergeom_downsample(c_pse, target, rng)
                  if target < L_pse else c_pse)
        s_nat = float(_wp4_40gene_score(nat_ds[None, :], panel_idx)[0])
        s_pse = float(_wp4_40gene_score(pse_ds[None, :], panel_idx)[0])
        c4_diffs.append(s_nat - s_pse)
    if len(c4_diffs) >= 2:
        c4_est = np.asarray(c4_diffs, dtype=np.float64)
        p_c4 = _paired_t_p(c4_est)
        c4_mean = float(np.mean(c4_est))
    else:
        p_c4 = 1.0
        c4_mean = float("nan")
    out["C4_frozen_wp4_40gene_scalar"] = {
        "estimate": c4_mean, "pvalue": p_c4, "reject": p_c4 < ALPHA,
        "n_patients_used": len(c4_diffs),
        "n_pairs_rejected": c4_rejected_pairs,
        "min_keep_frac": C4_MIN_KEEP_FRAC,
    }

    # C5 scale-invariant subcompositional ILR balance on the selected panel
    # closure: CP10K relative frequencies, fixed tau=0.5 CP10K pseudocount,
    # first 10 biological panel genes vs the remaining 30 internal
    # non-diluted reference panel genes; matched B_cluster - B_pseudo pairs.
    c5_est = _alt_ilr_balance(cluster, panel_idx) - _alt_ilr_balance(pseudo, panel_idx)
    p_c5 = _paired_t_p(c5_est)
    out["C5_aitchison_ilr_balance"] = {
        "estimate": float(np.mean(c5_est)), "pvalue": p_c5, "reject": p_c5 < ALPHA,
        "tau_cp10k": C5_TAU_CP10K,
        "target_panel_genes": C5_TARGET_PANEL_GENES,
    }

    # C6 Celluquence v2 tripartite simplex.
    # Bulk (cluster pseudobulk) projection supplies the descriptive raw
    # exteriority contrast, escort fraction and orthogonal rho_perp residual.
    # The hypothesis test uses the individual cluster cells at matched per-cell
    # depth vs the depth-matched single CTC, with the escort mixture attenuation
    # removed by the fitted tumor-weight ratio (1-eps_single)/(1-eps_cluster).
    if rng is None:
        rng = np.random.default_rng(stable_seed("WP-V2-3-C6", cfg.get("condition", ""), SEED))
    raw_delta_e = np.empty(P_PATIENTS, dtype=np.float64)
    cell_adj_delta_e = np.empty(P_PATIENTS, dtype=np.float64)
    eps_hat = np.empty(P_PATIENTS, dtype=np.float64)
    eps_single = np.empty(P_PATIENTS, dtype=np.float64)
    rho_vals = np.empty(P_PATIENTS, dtype=np.float64)
    rho_l2_vals = np.empty(P_PATIENTS, dtype=np.float64)
    gap_max = 0.0
    for i in range(P_PATIENTS):
        others = [j for j in range(P_PATIENTS) if j != i]
        basis_counts = single[others]
        P_basis = eng.zero_safe_dirichlet_smoothing(basis_counts, alpha0=1.0, eta=1e-3)
        A = np.hstack([P_basis, ESCORT_BASIS_NORM])
        n_t = P_basis.shape[1]
        # Bulk cluster projection (descriptive metrics + residual).
        th_c, ext_c, gap_c, _ = eng.project_poisson_kl(cluster[i], A, tol=1e-8, max_iter=5000)
        gap_max = max(gap_max, float(gap_c))
        eps_hat[i] = float(th_c[n_t:].sum())
        L = float(cluster[i].sum())
        mu = np.maximum(L * (A @ th_c), 1e-300)
        pos = cluster[i] > 0
        res = np.zeros(G, dtype=np.float64)
        res[pos] = np.sign(cluster[i][pos] - mu[pos]) * np.sqrt(np.maximum(
            2.0 * (cluster[i][pos] * np.log(cluster[i][pos] / mu[pos])
                   - (cluster[i][pos] - mu[pos])), 0.0
        ))
        rm = eng.residual_emergence_metrics(
            res, ALL_NAMES, eng.CLUSTER_BIO_GENES, L, rho_basis="modules"
        )
        rho_vals[i] = float(rm["rho_perp"])
        rho_l2_vals[i] = float(rm["r_emerg_l2_norm"])

        # Raw single projection at its natural depth.
        th_s_raw, ext_s_raw, gap_s, _ = eng.project_poisson_kl(single[i], A, tol=1e-8, max_iter=5000)
        gap_max = max(gap_max, float(gap_s))
        raw_delta_e[i] = float(ext_c - ext_s_raw)

        # Depth-matched single projection and per-cell cluster projections.
        cells_i = np.asarray(cells[i], dtype=np.float64)
        L_cell = int(round(float(np.median(cells_i.sum(axis=1)))))
        if int(round(float(single[i].sum()))) == L_cell:
            th_s, ext_s = th_s_raw, ext_s_raw
        else:
            s_thin = eng.multivariate_hypergeom_downsample(single[i], L_cell, rng)
            th_s, ext_s, gap_st, _ = eng.project_poisson_kl(s_thin, A, tol=1e-8, max_iter=5000)
            gap_max = max(gap_max, float(gap_st))
        e_s = float(th_s[n_t:].sum())
        eps_single[i] = e_s
        cell_ext = []
        cell_eps = []
        for j in range(cells_i.shape[0]):
            th_j, ext_j, gap_j, _ = eng.project_poisson_kl(cells_i[j], A, tol=1e-8, max_iter=5000)
            gap_max = max(gap_max, float(gap_j))
            cell_ext.append(float(ext_j))
            cell_eps.append(float(th_j[n_t:].sum()))
        e_c = float(np.mean(cell_eps))
        corr = (1.0 - e_s) / max(1.0 - e_c, 1e-3)
        cell_adj_delta_e[i] = float(np.mean(cell_ext) * corr - ext_s)

    p_c6 = _paired_t_p(cell_adj_delta_e)
    out["C6_celluquence_v2_tripartite_simplex"] = {
        "estimate": float(np.mean(cell_adj_delta_e)),
        "pvalue": p_c6, "reject": p_c6 < ALPHA,
        "raw_Delta_E_cal": float(np.mean(raw_delta_e)),
        "Delta_E_cal_cell_matched": float(np.mean(cell_adj_delta_e)),
        "rho_perp": float(np.mean(rho_vals)),
        "rho_perp_orthogonal_l2_norm": float(np.mean(rho_l2_vals)),
        "escort_fraction_estimate": float(np.mean(eps_hat)),
        "escort_fraction_single_estimate": float(np.mean(eps_single)),
        "poisson_kkt_gap_max": float(gap_max),
    }
    return out


def _conditions() -> list[dict]:
    conds = []
    # S1 random 40-gene panels with sublinear effective-depth recovery beta=0.6.
    for k in [2, 4, 8]:
        for eff in [EFFECT_NULL, EFFECT_ALT]:
            conds.append({
                "suite": "S1_random_40gene_sublinear_beta06",
                "condition": f"k{k}_beta0.6_random40",
                "k": k, "beta": 0.6, "random_panel": True,
                "denominator_dilution": 1.0, "pcr_duplication": False,
                "escort_fraction": 0.0, "escort_type": "none",
                "sigma_delta": 0.0, "effect_level": eff,
            })
    # S2 3x non-panel denominator dilution.
    for dil in [1.0, 3.0]:
        for eff in [EFFECT_NULL, EFFECT_ALT]:
            conds.append({
                "suite": "S2_nonpanel_3x_denominator_dilution",
                "condition": f"dilution_{dil:g}x",
                "k": 4, "beta": 1.0, "random_panel": False,
                "denominator_dilution": dil, "pcr_duplication": False,
                "escort_fraction": 0.0, "escort_type": "none",
                "sigma_delta": 0.0, "effect_level": eff,
            })
    # S3 non-UMI PCR duplication.
    for pcr in [False, True]:
        for eff in [EFFECT_NULL, EFFECT_ALT]:
            conds.append({
                "suite": "S3_nonUMI_PCR_duplication",
                "condition": "pcr_duplication" if pcr else "umi_baseline",
                "k": 4, "beta": 1.0, "random_panel": False,
                "denominator_dilution": 1.0, "pcr_duplication": pcr,
                "escort_fraction": 0.0, "escort_type": "none",
                "sigma_delta": 0.0, "effect_level": eff,
            })
    # S4 cryptic escort injection 0/5/10/20% orthogonal synthetic categories.
    for et in ["CD45neg_platelet_CAF_endothelial", "CD45pos_WBC"]:
        for frac in [0.0, 0.05, 0.10, 0.20]:
            for eff in [EFFECT_NULL, EFFECT_ALT]:
                conds.append({
                    "suite": "S4_cryptic_escort_injection",
                    "condition": f"escort_{et}_{int(round(frac * 100))}pct",
                    "k": 4, "beta": 1.0, "random_panel": False,
                    "denominator_dilution": 1.0, "pcr_duplication": False,
                    "escort_fraction": frac, "escort_type": et,
                    "sigma_delta": 0.0, "effect_level": eff,
                })
    # S5 gene-specific dissociation stress: raw Delta_E_cal vs orthogonal rho_perp.
    for sg in [0.0, 0.2, 0.5]:
        conds.append({
            "suite": "S5_gene_specific_dissociation_sigma",
            "condition": f"sigma_delta_{sg:g}",
            "k": 4, "beta": 1.0, "random_panel": False,
            "denominator_dilution": 1.0, "pcr_duplication": False,
            "escort_fraction": 0.0, "escort_type": "none",
            "sigma_delta": sg, "effect_level": EFFECT_NULL,
        })
    return conds


def _run_condition(cfg: dict) -> tuple[str, list[dict]]:
    """Run all replicate rows for one stress condition (worker entrypoint)."""
    key = json.dumps(cfg, sort_keys=True)
    rng = np.random.default_rng(stable_seed("WP-V2-3-LIT", key, SEED))
    recs = {m: [] for m in METHODS}
    for _ in range(N_REPLICATES):
        data = _simulate_replicate(rng, cfg)
        fits = _run_methods(data, cfg, rng)
        for m in METHODS:
            recs[m].append(fits[m])
    rows = []
    for m in METHODS:
        rr = recs[m]
        est = np.asarray([float(x["estimate"]) for x in rr], dtype=np.float64)
        rej = np.asarray([bool(x["reject"]) for x in rr], dtype=bool)
        n_valid = int(np.isfinite(est).sum())
        row = {
            "suite": cfg["suite"], "condition": cfg["condition"],
            "method": m, "n_replicates": N_REPLICATES, "n_valid": n_valid,
            "effect_level": cfg["effect_level"],
            "true_effect_log_shift": TRUE_EFFECT_LOG_SHIFT if cfg["effect_level"] == EFFECT_ALT else 0.0,
            "reject_rate": float(rej.mean()) if len(rej) else float("nan"),
            "false_positive_rate": float(rej.mean()) if cfg["effect_level"] == EFFECT_NULL else float("nan"),
            "true_positive_rate": float(rej.mean()) if cfg["effect_level"] == EFFECT_ALT else float("nan"),
            "mean_estimate": float(np.nanmean(est)) if n_valid else float("nan"),
            "estimate_sd": float(np.nanstd(est, ddof=1)) if n_valid > 1 else float("nan"),
            "k": cfg["k"], "beta": cfg["beta"],
            "random_panel": cfg["random_panel"],
            "denominator_dilution": cfg["denominator_dilution"],
            "pcr_duplication": cfg["pcr_duplication"],
            "escort_fraction": cfg["escort_fraction"],
            "escort_type": cfg["escort_type"],
            "sigma_delta": cfg["sigma_delta"],
            "raw_Delta_E_cal_mean": float(np.nanmean([x.get("raw_Delta_E_cal", np.nan) for x in rr])) if m == METHODS[-1] else float("nan"),
            "Delta_E_cal_cell_matched_mean": float(np.nanmean([x.get("Delta_E_cal_cell_matched", np.nan) for x in rr])) if m == METHODS[-1] else float("nan"),
            "rho_perp_mean": float(np.nanmean([x.get("rho_perp", np.nan) for x in rr])) if m == METHODS[-1] else float("nan"),
            "rho_perp_orthogonal_l2_norm_mean": float(np.nanmean([x.get("rho_perp_orthogonal_l2_norm", np.nan) for x in rr])) if m == METHODS[-1] else float("nan"),
            "escort_fraction_estimate_mean": float(np.nanmean([x.get("escort_fraction_estimate", np.nan) for x in rr])) if m == METHODS[-1] else float("nan"),
            "escort_fraction_single_estimate_mean": float(np.nanmean([x.get("escort_fraction_single_estimate", np.nan) for x in rr])) if m == METHODS[-1] else float("nan"),
            "poisson_kkt_gap_max": float(np.nanmax([x.get("poisson_kkt_gap_max", np.nan) for x in rr])) if m == METHODS[-1] else float("nan"),
        }
        rows.append(row)
    return key, rows


def run_literature_benchmark(workers: int = 4) -> tuple[pd.DataFrame, dict]:
    CKPT.mkdir(parents=True, exist_ok=True)
    ckpt = CKPT / "wp_v2_3_literature_comparator_checkpoint.jsonl"
    conds = _conditions()
    current_keys = {json.dumps(cfg, sort_keys=True) for cfg in conds}
    done: dict[str, list[dict]] = {}
    stale_checkpoint_records = 0
    if ckpt.is_file():
        kept_lines = []
        for line in ckpt.read_text(encoding="utf-8").splitlines():
            if line.strip():
                rec = json.loads(line)
                if rec.get("key") in current_keys:
                    done[rec["key"]] = rec["rows"]
                    kept_lines.append(line)
                else:
                    stale_checkpoint_records += 1
        # Drop stale v2.2 records so the checkpoint has exactly one record per
        # current v2.3 condition (33 lines), never duplicated old/new rows.
        ckpt.write_text("\n".join(kept_lines) + ("\n" if kept_lines else ""), encoding="utf-8")
    pending = [cfg for cfg in conds if json.dumps(cfg, sort_keys=True) not in done]
    new_runs = 0
    if pending:
        ctx = mp.get_context("fork")
        with ckpt.open("a", encoding="utf-8") as fh, ProcessPoolExecutor(max_workers=workers, mp_context=ctx) as ex:
            futs = [ex.submit(_run_condition, cfg) for cfg in pending]
            for fut in as_completed(futs):
                key, rows = fut.result()
                done[key] = rows
                fh.write(json.dumps({"key": key, "rows": rows}, sort_keys=True) + "\n")
                fh.flush()
                new_runs += 1
    all_rows = [r for cfg in conds for r in done[json.dumps(cfg, sort_keys=True)]]
    df = pd.DataFrame(all_rows)
    summary = {
        "contract_version": "WP-V2-3-LITERATURE-COMPARATOR-v2.3",
        "n_rows": int(len(df)),
        "n_conditions": len(conds),
        "n_replicates_per_row": N_REPLICATES,
        "methods": METHODS,
        "suites": sorted(df["suite"].unique().tolist()),
        "effect_labels": [EFFECT_NULL, EFFECT_ALT],
        "csv_parse_trap_fixed": True,
        "c4_definition": (
            "Authentic frozen WP4 matched-pair estimator: exact-k summed "
            "pseudo-cluster vs intact cluster per patient; two-direction "
            "multivariate hypergeometric downsampling to "
            "min(L_nat, L_pseudo) with min_keep_frac=0.25 and target depth "
            ">=1000; frozen equal-weight 40-gene score "
            "mean_g log2(CP10K_endo_g + 1); patient-level paired t-test on "
            "S(nat) - S(pseudo)."
        ),
        "c5_definition": (
            "Scale-invariant subcompositional ILR balance on the 40-gene "
            "panel closure: CP10K relative frequencies per profile, fixed "
            "relative pseudocount tau=0.5 CP10K, standardized ILR balance "
            "sqrt(n_A*n_B/(n_A+n_B)) * (mean log CP10K_A - mean log CP10K_B) "
            "contrasting the first 10 biological panel genes (n_A=10) with "
            "the remaining 30 internal non-diluted reference panel genes "
            "(n_B=30); patient-level paired t-test on B_cluster - B_pseudo "
            "matched pairs."
        ),
        "c4_min_keep_frac": C4_MIN_KEEP_FRAC,
        "c4_min_post_match_depth": C4_MIN_POST_MATCH_DEPTH,
        "c5_tau_cp10k": C5_TAU_CP10K,
        "c5_target_panel_genes": C5_TARGET_PANEL_GENES,
        "stale_checkpoint_records_dropped": stale_checkpoint_records,
        "new_runs": new_runs,
        "workers": int(workers),
        "checkpoint_file": str(ckpt.relative_to(ROOT)),
        "escort_categories": [
            "CD45- platelet", "CD45- CAF", "CD45- endothelial", "CD45+ WBC",
        ],
        "escort_fractions": [0.0, 0.05, 0.10, 0.20],
        "sigma_delta_grid": [0.0, 0.2, 0.5],
        "beta_sublinear": 0.6,
        "denominator_dilution": 3.0,
        "note": "All synthetic simulation comparator outputs; no biological/clinical validation claim.",
    }
    return df, summary


def run_kstar_recovery() -> tuple[pd.DataFrame, dict]:
    """True step transition k*=4 (k=2,3 null; k=4,6,8 cooperative) and pure null."""
    rows = []
    for scenario, true_kstar in [("STEP_KSTAR_4", 4), ("PURE_NULL_KSTAR_NONE", None)]:
        for P in KSTAR_P_GRID:
            rng = np.random.default_rng(stable_seed("WP-V2-3-KSTAR", scenario, P, SEED))
            estimates = []
            detect_by_k = {k: 0 for k in K_GRID}
            for _ in range(KSTAR_REPS):
                patient_sd = 1.0
                se = patient_sd / math.sqrt(P)
                tcrit = float(stats.t.ppf(1.0 - ALPHA, df=P - 1))
                rejects = {}
                for k in K_GRID:
                    eff = 0.0
                    if true_kstar is not None and k >= true_kstar:
                        eff = 0.60 * math.sqrt(k / float(true_kstar))
                    x = rng.normal(eff, patient_sd, size=P)
                    tstat = float(np.mean(x) / (np.std(x, ddof=1) / math.sqrt(P)))
                    rej = bool(tstat > tcrit)
                    rejects[k] = rej
                    if rej:
                        detect_by_k[k] += 1
                # Cooperative step rule: smallest k such that every k'>=k rejects.
                k_hat = None
                for k in K_GRID:
                    if all(rejects[kp] for kp in K_GRID if kp >= k):
                        k_hat = k
                        break
                estimates.append(k_hat)
            n = len(estimates)
            est_num = np.asarray([9 if e is None else e for e in estimates], dtype=float)
            non_none = np.asarray([e for e in estimates if e is not None], dtype=float)
            exact = float(np.mean([e == true_kstar for e in estimates])) if true_kstar is not None else float("nan")
            false_alarm = float(np.mean([e is not None for e in estimates])) if true_kstar is None else float("nan")
            row = {
                "scenario": scenario,
                "true_kstar": true_kstar if true_kstar is not None else "NONE",
                "P": P,
                "n_replicates": n,
                "k_grid": "|".join(str(k) for k in K_GRID),
                "exact_recovery_rate": exact,
                "median_kstar_estimate": float(np.median(est_num)),
                "median_kstar_estimate_excluding_none": float(np.median(non_none)) if len(non_none) else float("nan"),
                "median_estimate_label": (
                    str(int(np.median(non_none))) if len(non_none) else "NONE"
                ),
                "fraction_none": float(np.mean([e is None for e in estimates])),
                "false_kstar_alarm_rate": false_alarm,
                "k2_detection_rate": detect_by_k[2] / n,
                "k3_detection_rate": detect_by_k[3] / n,
                "k4_detection_rate": detect_by_k[4] / n,
                "k6_detection_rate": detect_by_k[6] / n,
                "k8_detection_rate": detect_by_k[8] / n,
                "estimator_rule": "smallest k such that one-sided alpha=0.05 t-rejects for every k' >= k in k_grid",
            }
            rows.append(row)
    df = pd.DataFrame(rows)
    summary = {
        "n_rows": int(len(df)),
        "n_replicates": KSTAR_REPS,
        "P_grid": KSTAR_P_GRID,
        "k_grid": K_GRID,
        "true_step_kstar": 4,
        "pure_null_kstar": "NONE",
        "note": "Synthetic step-recovery simulation only; no biological validation claim.",
    }
    return df, summary
