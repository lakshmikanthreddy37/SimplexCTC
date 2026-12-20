#!/usr/bin/env python3
"""WP-V2-4: GSE111065 diagnostics in Tumor-Only Simplex Mode.

All analysis here is EXPLORATORY. No purified non-malignant escort reference
cells exist on disk for GSE111065; escort calibration is therefore blocked
(`BLOCKED_NO_PURIFIED_EXTERNAL_ESCORT_REF_ON_DISK`) and no single CTC is used
as an escort/stromal reference. The target cluster profile is projected onto
Dirichlet-smoothed same-lineage single-CTC vertices only (`A_0 = Ptilde`).
"""
from __future__ import annotations

import csv
import hashlib
import json
import math
import multiprocessing as mp
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import fallback_engine as eng  # noqa: E402
import wp_state  # noqa: E402

OUT = ROOT / "results" / "reproduced" / "pipeline"
DIAG = OUT / "diagnostics"
COUNTS_NPZ = ROOT / "data/external_cohorts/GSE111065_raw/derived/GSE111065_counts_and_logcpm.npz"
SAMPLE_MANIFEST = ROOT / "results/celluquence_dry_lab_closure_20261216/sample_manifest.csv"
TC_RESULTS = ROOT / "results/celluquence_methods_manuscript_v1_2_reviewer_response/TECHNICAL_COMPLEXITY_RESULTS.csv"
TC_SUMMARY = ROOT / "results/celluquence_methods_manuscript_v1_2_reviewer_response/TECHNICAL_COMPLEXITY_SUMMARY.csv"
FLOW = ROOT / "results/celluquence_methods_manuscript_v1_20261218/tables/ARM_A_CLUSTER_FLOW.csv"

SEED = 20261219
EXPECTED_PAIR_R = 0.532907954310488
EXPECTED_PAIR_RHO = 0.5889328063241106
EXPECTED_ENDO_R = 0.5322355581910626
ESCORT_MODE = "BLOCKED_NO_PURIFIED_EXTERNAL_ESCORT_REF_ON_DISK"
ALPHAS = [0.1, 1.0, 5.0]
CAL_B = 200
MIN_KEEP_FRAC = 0.25
BOOT_ENT = 200
CANONICAL_COVARIATES = {
    "PTPRC_CD45": ["PTPRC"],
    "PPBP_PF4": ["PPBP", "PF4"],
    "COL1A1_FAP": ["COL1A1", "FAP"],
    "PECAM1_CD31": ["PECAM1"],
}
CURATED_MODULES = {k: list(v) for k, v in eng.CLUSTER_BIO_GENES.items()}
DISSOCIATION_STRESS_GENES = list(eng.DISSOCIATION_STRESS_GENES)
MODULE_SHORT_NAMES = {
    "adhesion": "adhesion_desmosome",
    "stemness": "stemness",
    "hypoxia": "hypoxia",
    "epithelial": "epithelial",
}
RETENTION_THRESHOLDS = [0.10, 0.25, 0.50, 0.75]
RETENTION_K_GRID = [2, 3, 4, 6]
LINEAGE_BOOT_B = 2000
CHECKPOINT_CONTRACT_VERSION = "WP-V2-4-v2.2-FIX1-FIX2-U-DISSOC"

_COUNTS = None
_GENES_ENDO = None
_GENE_TO_COL = None
_META = None


def utc_now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def stable_seed(*parts) -> int:
    key = "|".join(str(x) for x in parts)
    return int(hashlib.sha256(key.encode("utf-8")).hexdigest()[:8], 16)


def reconcile_pairs() -> tuple[pd.DataFrame, dict]:
    tc = pd.read_csv(TC_RESULTS)
    pairs = tc[tc["level"] == "pair"].copy()
    flow = pd.read_csv(FLOW)
    matched = flow[flow["eligible_depth_matched"] == True].copy()  # noqa: E712
    assert len(pairs) == 45 and len(matched) == 45
    m = pairs.merge(
        matched[["gsm_accession", "donor_or_lineage", "origin_class", "final_disposition",
                 "natural_pre_depth", "pseudo_pre_depth", "target_depth",
                 "natural_post_match_depth", "pseudo_post_match_depth", "keep_frac"]],
        on="gsm_accession", suffixes=("", "_flow"), validate="one_to_one",
    )
    assert len(m) == 45
    for col in ["donor_or_lineage", "origin_class"]:
        assert (m[col].astype(str) == m[f"{col}_flow"].astype(str)).all()
    assert np.allclose(m["keep_frac"].astype(float), m["keep_frac_flow"].astype(float), atol=1e-12, rtol=0)
    assert np.array_equal(m["post_match_depth"].astype(np.int64), m["target_depth"].astype(np.int64))
    assert ((m["post_match_depth"] == m["natural_post_match_depth"]) &
            (m["post_match_depth"] == m["pseudo_post_match_depth"])).all()
    assert set(m["final_disposition"]) == {"MATCHED_PSEUDO_DOWNSAMPLED", "MATCHED_NATURAL_DOWNSAMPLED"}
    assert (m["origin_class"] == "Human_Source_Lineage").sum() == 7
    assert (m["origin_class"] == "Xenograft_Model").sum() == 38
    assert m.loc[m["origin_class"] == "Human_Source_Lineage", "donor_or_lineage"].nunique() == 4
    assert m.loc[m["origin_class"] == "Xenograft_Model", "donor_or_lineage"].nunique() == 3
    assert m["donor_or_lineage"].nunique() == 7
    assert (m["final_disposition"] == "MATCHED_PSEUDO_DOWNSAMPLED").sum() == 41
    assert (m["final_disposition"] == "MATCHED_NATURAL_DOWNSAMPLED").sum() == 4

    x = m["delta_S_wp4_40gene"].to_numpy(float)
    y_all = m["delta_S_tech_n_det"].to_numpy(float)
    y_endo = m["delta_S_tech_endo_n_det"].to_numpy(float)
    r_all, p_all = stats.pearsonr(x, y_all)
    r_endo, p_endo = stats.pearsonr(x, y_endo)
    rho, rho_p = stats.spearmanr(x, y_all)
    assert abs(float(r_all) - EXPECTED_PAIR_R) <= 1e-12
    assert abs(float(rho) - EXPECTED_PAIR_RHO) <= 1e-12
    assert abs(float(r_endo) - EXPECTED_ENDO_R) <= 1e-12

    lm = tc[tc["level"] == "lineage_mean"].copy()
    assert len(lm) == 7 and lm["donor_or_lineage"].nunique() == 7
    lin_all = float(stats.pearsonr(lm["delta_S_wp4_40gene"], lm["delta_S_tech_n_det"])[0])
    lin_endo = float(stats.pearsonr(lm["delta_S_wp4_40gene"], lm["delta_S_tech_endo_n_det"])[0])
    hum = lm[lm["origin_class"] == "Human_Source_Lineage"]
    assert len(hum) == 4
    hum_all = float(stats.pearsonr(hum["delta_S_wp4_40gene"], hum["delta_S_tech_n_det"])[0])

    out = pd.DataFrame({
        "gsm_accession": m["gsm_accession"],
        "donor_or_lineage": m["donor_or_lineage"],
        "origin_class": m["origin_class"],
        "human_lineage_flag": m["origin_class"].eq("Human_Source_Lineage"),
        "k": m["k"].astype(int),
        "post_match_depth": m["post_match_depth"].astype(np.int64),
        "keep_frac": m["keep_frac"].astype(float),
        "downsampled_component": np.where(
            m["final_disposition"] == "MATCHED_PSEUDO_DOWNSAMPLED",
            "PSEUDO_CLUSTER", "NATURAL_CLUSTER"),
        "final_disposition": m["final_disposition"],
        "delta_S_wp4_40gene": m["delta_S_wp4_40gene"].astype(float),
        "delta_S_tech_n_det": m["delta_S_tech_n_det"].astype(float),
        "delta_S_tech_endo_n_det": m["delta_S_tech_endo_n_det"].astype(float),
    }).sort_values(["donor_or_lineage", "gsm_accession"]).reset_index(drop=True)
    assert len(out) == 45 and out["gsm_accession"].is_unique

    # Per-lineage correlations (descriptive) where m_p >= 3.
    per_lineage_rows = []
    excluded_lineages = []
    for donor, g in out.groupby("donor_or_lineage", sort=True):
        m_p = int(len(g))
        if m_p < 3:
            excluded_lineages.append({"donor_or_lineage": str(donor), "m_p": m_p})
            continue
        xl = g["delta_S_wp4_40gene"].to_numpy(float)
        yl = g["delta_S_tech_endo_n_det"].to_numpy(float)
        pr, pp = stats.pearsonr(xl, yl)
        sr, sp = stats.spearmanr(xl, yl)
        per_lineage_rows.append({
            "donor_or_lineage": str(donor),
            "origin_class": str(g["origin_class"].iloc[0]),
            "m_p": m_p,
            "pearson_r_wp4_vs_tech_endo": float(pr),
            "pearson_p_descriptive": float(pp),
            "spearman_rho_wp4_vs_tech_endo": float(sr),
            "spearman_p_descriptive": float(sp),
        })

    def _lineage_means_corr_block(xcol: str, ycol: str) -> dict:
        groups = {}
        family_specs = {
            "all_7_lineages": lm_all,
            "human_only_4_lineages": lm_all[lm_all["origin_class"] == "Human_Source_Lineage"],
            "xenograft_only_3_lineages": lm_all[lm_all["origin_class"] == "Xenograft_Model"],
        }
        for name, sub in family_specs.items():
            xv = sub[xcol].to_numpy(float)
            yv = sub[ycol].to_numpy(float)
            pr, pp = stats.pearsonr(xv, yv)
            sr, sp = stats.spearmanr(xv, yv)
            boot_r = []
            boot_s = []
            rng_b = np.random.default_rng(stable_seed("LINEAGE_BOOT", xcol, ycol, name, LINEAGE_BOOT_B, SEED))
            n_lin = len(sub)
            for _ in range(LINEAGE_BOOT_B):
                idx_b = rng_b.integers(0, n_lin, size=n_lin)
                xb = xv[idx_b]
                yb = yv[idx_b]
                if np.std(xb) == 0.0 or np.std(yb) == 0.0:
                    continue
                rb = float(stats.pearsonr(xb, yb)[0])
                sb = float(stats.spearmanr(xb, yb)[0])
                if np.isfinite(rb):
                    boot_r.append(rb)
                if np.isfinite(sb):
                    boot_s.append(sb)
            groups[name] = {
                "n_lineages": int(n_lin),
                "pearson_r": float(pr),
                "pearson_p_descriptive": float(pp),
                "pearson_boot_ci_low": float(np.percentile(boot_r, 2.5)) if boot_r else None,
                "pearson_boot_ci_high": float(np.percentile(boot_r, 97.5)) if boot_r else None,
                "spearman_rho": float(sr),
                "spearman_p_descriptive": float(sp),
                "spearman_boot_ci_low": float(np.percentile(boot_s, 2.5)) if boot_s else None,
                "spearman_boot_ci_high": float(np.percentile(boot_s, 97.5)) if boot_s else None,
                "n_bootstrap_requested": int(LINEAGE_BOOT_B),
                "n_bootstrap_valid_pearson": int(len(boot_r)),
                "n_bootstrap_valid_spearman": int(len(boot_s)),
            }
        return {
            "variable_pair": [xcol, ycol],
            "bootstrap_method": "lineage-clustered bootstrap: resample lineages with replacement, recompute correlation of resampled lineage means; degenerate constant resamples omitted and counted",
            "B": int(LINEAGE_BOOT_B),
            "groups": groups,
        }

    lm_all = out.groupby(["donor_or_lineage", "origin_class"], as_index=False).agg(
        m_p=("gsm_accession", "size"),
        delta_S_wp4_40gene=("delta_S_wp4_40gene", "mean"),
        delta_S_tech_n_det=("delta_S_tech_n_det", "mean"),
        delta_S_tech_endo_n_det=("delta_S_tech_endo_n_det", "mean"),
    )
    assert len(lm_all) == 7
    lineage_means_endo = _lineage_means_corr_block("delta_S_wp4_40gene", "delta_S_tech_endo_n_det")
    lineage_means_all = _lineage_means_corr_block("delta_S_wp4_40gene", "delta_S_tech_n_det")

    summary = {
        "status": "EXPLORATORY_RECONCILIATION_ONLY",
        "n_pairs": 45,
        "n_lineages": 7,
        "human_pairs": 7,
        "human_lineages": 4,
        "xenograft_pairs": 38,
        "xenograft_lineages": 3,
        "n_pseudo_downsampled": 41,
        "n_natural_downsampled": 4,
        "depth_equal_all_45": True,
        "k_distribution": {str(int(k)): int(v) for k, v in out["k"].value_counts().sort_index().items()},
        "pair_level": {
            "pearson_r_all_features": float(r_all), "pearson_p_all_features": float(p_all),
            "pearson_r_endogenous_only": float(r_endo), "pearson_p_endogenous_only": float(p_endo),
            "spearman_rho": float(rho), "spearman_p": float(rho_p),
        },
        "pair_level_pvalue_role": "DESCRIPTIVE_DIAGNOSTIC_ONLY_NOT_INFERENTIAL",
        "pair_level_pvalue_note": (
            "N=45 pair-level p-values are descriptive diagnostics only: pairs are not independent "
            "(multiple targets per lineage, no blood-draw identifier, 38/45 xenograft-model pairs, "
            "4 linear lineages in the same frozen cohort) and are not used for inferential claims."
        ),
        "lineage_level": {
            "n_lineages": 7, "pearson_r_all_features": lin_all,
            "pearson_r_endogenous_only": lin_endo,
            "human_n_lineages": 4, "human_pearson_r_all_features": hum_all,
            "p_values_descriptive_only": True,
        },
        "per_lineage_correlations_m_p_ge_3": per_lineage_rows,
        "per_lineage_correlations_excluded_m_p_lt_3": excluded_lineages,
        "lineage_clustered_bootstrap": {
            "B": int(LINEAGE_BOOT_B),
            "resampling_unit": "donor_or_lineage (with replacement)",
            "lineage_means_wp4_vs_tech_endo_n_det": lineage_means_endo,
            "lineage_means_wp4_vs_tech_n_det_all_features": lineage_means_all,
        },
        "lineage_means_correlations": {
            "wp4_vs_tech_endo_n_det": lineage_means_endo["groups"],
            "wp4_vs_tech_n_det_all_features": lineage_means_all["groups"],
        },
        "frozen_sources": {
            "technical_complexity_results": str(TC_RESULTS.relative_to(ROOT)),
            "technical_complexity_results_sha256": sha256_file(TC_RESULTS),
            "technical_complexity_summary": str(TC_SUMMARY.relative_to(ROOT)),
            "technical_complexity_summary_sha256": sha256_file(TC_SUMMARY),
            "arm_a_cluster_flow": str(FLOW.relative_to(ROOT)),
            "arm_a_cluster_flow_sha256": sha256_file(FLOW),
        },
        "limitations": [
            "No blood-draw identifier is present in GSE111065; matching is within source-lineage x origin, not verified same-draw.",
            "4 human lineages / 3 xenograft lineages are too few for reliable covariate adjustment; pair-level correlation is reported unresidualized.",
            "45 pairs include 38 xenograft-model pairs and only 7 human-patient pairs; not a biological/clinical validation cohort.",
            "No purified non-malignant escort reference cells exist on disk for GSE111065; escort calibration is BLOCKED_NO_PURIFIED_EXTERNAL_ESCORT_REF_ON_DISK and no single CTC is used as an escort proxy.",
        ],
    }
    return out, summary


def _load_data() -> tuple[np.ndarray, list[str], dict[str, int], pd.DataFrame]:
    z = np.load(COUNTS_NPZ, allow_pickle=True)
    sample_ids = [str(s) for s in z["sample_ids"].tolist()]
    genes = [str(g) for g in z["genes"].tolist()]
    counts_all = np.asarray(z["counts"], dtype=np.float64)
    assert counts_all.shape == (171, len(genes)) and sample_ids == list(pd.read_csv(
        ROOT / "results/celluquence_scientific_model_completion_20261217/tables/sample_features.csv"
    )["sample_id"])
    meta = pd.read_csv(SAMPLE_MANIFEST)
    meta = meta[meta["included_in_primary_171"] == True].copy()  # noqa: E712
    assert len(meta) == 171
    ercc = np.array([g.upper().startswith("ERCC-") for g in genes], dtype=bool)
    endo_idx = np.flatnonzero(~ercc)
    genes_endo = [genes[i] for i in endo_idx]
    counts = counts_all[:, endo_idx]
    G = counts.shape[1]
    assert G == 33121
    meta = meta.set_index("gsm_accession", drop=False)
    gsm_to_npz = {str(r.gsm_accession): int(r.npz_index) for r in meta.itertuples()}
    single_mask = (meta["y_cluster"].astype(int) == 0).to_numpy()
    cluster_mask = (meta["y_cluster"].astype(int) == 1).to_numpy()
    assert int(single_mask.sum()) == 94 and int(cluster_mask.sum()) == 77
    assert (counts.sum(axis=1) > 0).all()
    return counts, genes_endo, gsm_to_npz, meta


def _covariate_values(target_counts: np.ndarray, gene_to_col: dict[str, int]) -> dict:
    L = float(target_counts.sum())
    out = {}
    for name, genes in CANONICAL_COVARIATES.items():
        vals = []
        for g in genes:
            if g in gene_to_col:
                cp10k = float(target_counts[gene_to_col[g]]) / L * 1e4
                vals.append(math.log2(cp10k + 1.0))
        out[f"cov_{name}"] = float(np.mean(vals)) if vals else float("nan")
    return out


def _evaluate_pair_worker(task: dict) -> dict:
    counts = _COUNTS
    genes = _GENES_ENDO
    gene_to_col = _GENE_TO_COL
    meta = _META
    gsm = str(task["gsm_accession"])
    donor = str(task["donor_or_lineage"])
    origin = str(task["origin_class"])
    k = int(task["k"])
    G = counts.shape[1]
    gsm_to_npz = task["gsm_to_npz"]
    single_gsms = task["single_gsms"]
    N_pool = len(single_gsms)
    target_counts = counts[gsm_to_npz[gsm]]
    L_target = float(target_counts.sum())
    pool_idx = [gsm_to_npz[s] for s in single_gsms]
    X_pool = counts[pool_idx]
    assert len(single_gsms) == len(set(single_gsms))
    seed_pair = stable_seed("WP-V2-4", gsm, k, SEED)
    rng = np.random.default_rng(seed_pair)

    # Main Tumor-Only Simplex Mode: A0 = Ptilde from ALL eligible same-lineage singles.
    P_main = eng.zero_safe_dirichlet_smoothing(X_pool, alpha0=1.0, eta=1e-3)
    theta, ext, gap, it = eng.project_poisson_kl(target_counts, P_main, tol=1e-8, max_iter=5000)
    assert abs(float(theta.sum()) - 1.0) <= 1e-10 and gap <= 1e-8
    K_eff, _w = eng.tumor_mixing_entropy(theta)
    # Vertex bootstrap CI for K_eff (B_ent = 200, resample tumor vertices).
    K_boot = []
    for _ in range(BOOT_ENT):
        idx_b = rng.integers(0, N_pool, size=N_pool)
        A_b = P_main[:, idx_b]
        th_b, _, gap_b, _ = eng.project_poisson_kl(target_counts, A_b, tol=1e-8, max_iter=5000)
        assert gap_b <= 1e-8
        Kb, _ = eng.tumor_mixing_entropy(th_b)
        K_boot.append(float(Kb))
    ci_low, ci_high = np.percentile(K_boot, [2.5, 97.5])

    # Smoothing sensitivity alpha0 in {0.1, 1.0, 5.0}.
    alpha_out = {}
    for alpha0 in ALPHAS:
        Pa = eng.zero_safe_dirichlet_smoothing(X_pool, alpha0=alpha0, eta=1e-3)
        if alpha0 == 1.0:
            tha, exta, gapa, ita = theta, ext, gap, it
        else:
            tha, exta, gapa, ita = eng.project_poisson_kl(target_counts, Pa, tol=1e-8, max_iter=5000)
        assert gapa <= 1e-8 and abs(float(tha.sum()) - 1.0) <= 1e-10
        Ka, _ = eng.tumor_mixing_entropy(tha)
        tag = str(alpha0).replace(".", "_")
        alpha_out[f"K_eff_alpha0_{tag}"] = float(Ka)
        alpha_out[f"exteriority_alpha0_{tag}"] = float(exta)
        alpha_out[f"gap_alpha0_{tag}"] = float(gapa)

    # Deviance residual and curated-subspace metrics.
    L = L_target
    mu = np.maximum(L * (P_main @ theta), 1e-300)
    pos = target_counts > 0
    res = np.zeros(G, dtype=np.float64)
    res[pos] = np.sign(target_counts[pos] - mu[pos]) * np.sqrt(np.maximum(
        2.0 * (target_counts[pos] * np.log(target_counts[pos] / mu[pos])
               - (target_counts[pos] - mu[pos])), 0.0
    ))
    metrics = eng.residual_emergence_metrics(
        res, genes, CURATED_MODULES, L,
        dissociation_genes=DISSOCIATION_STRESS_GENES,
    )
    logo_rows = eng.module_logo_sensitivity(res, genes, CURATED_MODULES)
    for lr in logo_rows:
        lr["gsm_accession"] = gsm
        lr["donor_or_lineage"] = donor

    # Vertex-count/depth-matched leave-k-out null calibration (Delta E_cal, Z_cal).
    if N_pool >= k + 5:
        try:
            cal = eng.leave_k_out_calibration(
                target_counts, X_pool, k, np.empty((G, 0)),
                B=CAL_B, min_keep_frac=MIN_KEEP_FRAC, alpha0=1.0, eta=1e-3,
                seed=stable_seed("cal", gsm, k, SEED), tol=1e-8, max_iter=5000,
            )
            cal_status = "OK"
            delta_e_cal = float(cal.mean_delta_e)
            z_cal = float(cal.z_cal_se)
            z_cal_effect = float(cal.z_cal)
            cal_sd = float(cal.sd_delta_e)
            cal_se = float(cal.se_delta_e)
            cal_n = int(cal.n_valid)
            cal_ret = float(cal.retention_mean)
        except Exception:
            cal_status = "INSUFFICIENT_VALID_REPLICATES"
            delta_e_cal = z_cal = z_cal_effect = cal_sd = cal_se = cal_ret = float("nan")
            cal_n = 0
    else:
        cal_status = "INSUFFICIENT_SINGLE_POOL"
        delta_e_cal = z_cal = z_cal_effect = cal_sd = cal_se = cal_ret = float("nan")
        cal_n = 0

    covs = _covariate_values(target_counts, gene_to_col)
    mod_aliases = {
        f"mod_{short}_frac": float(metrics[f"module_projection_frac_{mod}"])
        for short, mod in MODULE_SHORT_NAMES.items()
    }
    metrics_row = {
        k_: float(v_) if isinstance(v_, (int, float, np.floating)) else v_
        for k_, v_ in metrics.items()
        if k_ not in ("dissociation_subspace_genes", "dissociation_subspace_basis")
    }
    row = {
        "gsm_accession": gsm,
        "donor_or_lineage": donor,
        "origin_class": origin,
        "human_lineage_flag": bool(origin == "Human_Source_Lineage"),
        "k": k,
        "L_endogenous": int(L_target),
        "n_single_pool": int(N_pool),
        "n_tumor_vertices": int(N_pool),
        "escort_mode": ESCORT_MODE,
        "tumor_only_simplex_mode": True,
        "alpha0_main": 1.0,
        "K_eff": float(K_eff),
        "K_eff_norm_by_N": float(K_eff / max(int(N_pool), 1)),
        "K_eff_ci_low": float(ci_low),
        "K_eff_ci_high": float(ci_high),
        "K_eff_boot_B": BOOT_ENT,
        "exteriority_tumor_only": float(ext),
        "certified_gap_tumor_only": float(gap),
        "iterations_tumor_only": int(it),
        **alpha_out,
        **metrics_row,
        **mod_aliases,
        "Delta_E_cal": delta_e_cal,
        "Z_cal": z_cal,
        "Z_cal_effect_size": z_cal_effect,
        "Delta_E_cal_sd": cal_sd,
        "Delta_E_cal_se": cal_se,
        "cal_n_valid": cal_n,
        "cal_retention_mean": cal_ret,
        "cal_status": cal_status,
        **covs,
    }
    return {"row": row, "logo": logo_rows}


def _pool_retention_table(pair_df: pd.DataFrame, single_counts: dict[str, int]) -> pd.DataFrame:
    rows = []
    k_grid = list(range(2, 9))
    for donor in sorted(pair_df["donor_or_lineage"].unique()):
        sub = pair_df[pair_df["donor_or_lineage"] == donor]
        N = int(single_counts.get(donor, 0))
        origin = str(sub["origin_class"].iloc[0])
        for k in k_grid:
            obs = sub[sub["k"] == k]
            rows.append({
                "scope": "lineage",
                "donor_or_lineage": donor,
                "origin_class": origin,
                "k": int(k),
                "single_pool_N": N,
                "pool_retention_frac_N_minus_k_over_N": float(max(N - k, 0) / N) if N > 0 else float("nan"),
                "min_pool_requirement_N_ge_k_plus_5": bool(N >= k + 5),
                "n_observed_pairs_at_k": int(len(obs)),
                "median_keep_frac_observed": float(obs["keep_frac"].median()) if len(obs) else float("nan"),
                "min_keep_frac_observed": float(obs["keep_frac"].min()) if len(obs) else float("nan"),
                "max_keep_frac_observed": float(obs["keep_frac"].max()) if len(obs) else float("nan"),
                "median_post_match_depth_observed": float(obs["post_match_depth"].median()) if len(obs) else float("nan"),
            })
    return pd.DataFrame(rows)


def _retention_threshold_sweep(pair_df: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for thr in RETENTION_THRESHOLDS:
        for k in RETENTION_K_GRID:
            for origin in sorted(pair_df["origin_class"].astype(str).unique()):
                sub = pair_df[(pair_df["k"] == k) & (pair_df["origin_class"] == origin)]
                n = int(len(sub))
                kept = int((sub["keep_frac"].astype(float) >= thr).sum()) if n else 0
                dropped = int(n - kept)
                rows.append({
                    "min_keep_frac": float(thr),
                    "k": int(k),
                    "origin_class": origin,
                    "n_pairs_total": n,
                    "n_kept": kept,
                    "n_dropped": dropped,
                    "kept_fraction": float(kept / n) if n > 0 else float("nan"),
                    "dropped_fraction": float(dropped / n) if n > 0 else float("nan"),
                    "median_keep_frac_observed": float(sub["keep_frac"].median()) if n else float("nan"),
                    "min_keep_frac_observed": float(sub["keep_frac"].min()) if n else float("nan"),
                    "max_keep_frac_observed": float(sub["keep_frac"].max()) if n else float("nan"),
                })
    return pd.DataFrame(rows)


def main() -> int:
    global _COUNTS, _GENES_ENDO, _GENE_TO_COL, _META
    DIAG.mkdir(parents=True, exist_ok=True)
    t_start = time.perf_counter()
    pair_df, pair_summary = reconcile_pairs()
    pair_csv = DIAG / "gse111065_45pair_reconciliation.csv"
    pair_json = DIAG / "gse111065_45pair_summary.json"
    pair_df.to_csv(pair_csv, index=False)
    pair_json.write_text(json.dumps(pair_summary, indent=2), encoding="utf-8")

    counts, genes_endo, gsm_to_npz, meta = _load_data()
    gene_to_col = {g: i for i, g in enumerate(genes_endo)}
    for mod, glist in CURATED_MODULES.items():
        missing = [g for g in glist if g not in gene_to_col]
        assert not missing, f"missing curated module genes: {missing}"
    matched_dissoc = [g for g in DISSOCIATION_STRESS_GENES if g in gene_to_col]
    assert len(DISSOCIATION_STRESS_GENES) == 20
    assert len(matched_dissoc) == 20, f"U_dissoc matched {len(matched_dissoc)}/20 in GSE111065 endogenous genes"
    panel_gene_set = set(eng.panel_genes())
    assert set(matched_dissoc).isdisjoint(panel_gene_set), "U_dissoc must be disjoint from the 40-gene panel"

    single_meta = meta[meta["y_cluster"].astype(int) == 0].copy()
    single_by_lineage = {
        str(lin): sorted(g["gsm_accession"].astype(str).tolist())
        for lin, g in single_meta.groupby("source_lineage")
    }
    single_counts = {str(k): len(v) for k, v in single_by_lineage.items()}

    _COUNTS = counts
    _GENES_ENDO = genes_endo
    _GENE_TO_COL = gene_to_col
    _META = meta

    tasks = []
    for r in pair_df.itertuples():
        donor = str(r.donor_or_lineage)
        tasks.append({
            "gsm_accession": str(r.gsm_accession),
            "donor_or_lineage": donor,
            "origin_class": str(r.origin_class),
            "k": int(r.k),
            "gsm_to_npz": gsm_to_npz,
            "single_gsms": single_by_lineage.get(donor, []),
        })

    results = []
    ckdir = OUT / "checkpoints" / "wp_v2_4_pairs"
    ckdir.mkdir(parents=True, exist_ok=True)

    def _load_saved(gsm: str):
        p = ckdir / f"{gsm}.json"
        if p.is_file():
            try:
                obj = json.loads(p.read_text(encoding="utf-8"))
                row = obj.get("row")
                required_new = {
                    "K_eff_norm_by_N",
                    "mod_adhesion_frac", "mod_stemness_frac",
                    "mod_hypoxia_frac", "mod_epithelial_frac",
                }
                if (obj.get("contract_version") == CHECKPOINT_CONTRACT_VERSION
                        and obj.get("task_gsm") == gsm
                        and isinstance(row, dict)
                        and row.get("gsm_accession") == gsm
                        and int(row.get("dissociation_subspace_rank", -1)) == 20
                        and required_new.issubset(row)
                        and isinstance(obj.get("logo"), list)):
                    return obj
            except Exception:
                pass
        return None

    def _save(task: dict, res: dict) -> None:
        obj = {"contract_version": CHECKPOINT_CONTRACT_VERSION,
               "task_gsm": task["gsm_accession"], "task_k": task["k"],
               "task_donor": task["donor_or_lineage"], **res}
        tmp = ckdir / f"{task['gsm_accession']}.json.tmp"
        tmp.write_text(json.dumps(obj), encoding="utf-8")
        tmp.replace(ckdir / f"{task['gsm_accession']}.json")

    pending = []
    for task in tasks:
        saved = _load_saved(task["gsm_accession"])
        if saved is not None:
            results.append({"row": saved["row"], "logo": saved["logo"]})
        else:
            pending.append(task)
    if results:
        print(f"WP-V2-4 resumed {len(results)} checkpointed pairs; pending={len(pending)}", flush=True)

    def _sequential_pending(todo: list[dict]) -> None:
        for t in todo:
            gsm = t["gsm_accession"]
            if _load_saved(gsm) is not None:
                continue
            res = _evaluate_pair_worker(t)
            _save(t, res)
            results.append(res)
            print(f"WP-V2-4 sequential pair {gsm} done ({len(results)}/{len(tasks)})", flush=True)

    if pending:
        failed_tasks = []
        try:
            ctx = mp.get_context("fork")
            with ProcessPoolExecutor(max_workers=4, mp_context=ctx) as ex:
                fut_map = {ex.submit(_evaluate_pair_worker, t): t for t in pending}
                for fut in as_completed(fut_map):
                    t = fut_map[fut]
                    try:
                        res = fut.result()
                    except Exception as exc:
                        failed_tasks.append(t)
                        print(f"WP-V2-4 pool pair {t['gsm_accession']} failed: "
                              f"{type(exc).__name__}: {exc}", flush=True)
                        continue
                    _save(t, res)
                    print(f"WP-V2-4 pool pair {t['gsm_accession']} done", flush=True)
        except Exception as exc:
            print(f"WP-V2-4 parallel pool interrupted: {type(exc).__name__}: {exc}; "
                  f"continuing missing pairs sequentially from checkpoints", flush=True)
        todo = [t for t in pending if _load_saved(t["gsm_accession"]) is None]
        if todo:
            _sequential_pending(todo)
    results = []
    for t in tasks:
        saved = _load_saved(t["gsm_accession"])
        assert saved is not None, f"missing pair result for {t['gsm_accession']}"
        results.append({"row": saved["row"], "logo": saved["logo"]})
    assert len(results) == len(tasks), f"missing pair results: {len(results)}/{len(tasks)}"

    rows = [r["row"] for r in results]
    logo_rows = [x for r in results for x in r["logo"]]
    demo = pd.DataFrame(rows).sort_values(["donor_or_lineage", "gsm_accession"]).reset_index(drop=True)
    assert len(demo) == 45 and demo["gsm_accession"].is_unique
    assert demo["cm_status_placeholder"].isna().all() if "cm_status_placeholder" in demo else True
    assert bool((demo["K_eff"] >= 1.0 - 1e-12).all())
    assert bool((demo["K_eff_ci_low"] <= demo["K_eff_ci_high"] + 1e-12).all())
    assert bool((demo["certified_gap_tumor_only"] <= 1e-8).all())
    assert bool((demo["theta_sum"] if "theta_sum" in demo else pd.Series([1.0])).notna().all())
    assert bool(demo["rho_perp"].between(0.0, 1.0 + 1e-12).all())
    assert bool((demo["dissociation_subspace_rank"].astype(int) == 20).all())
    assert bool(np.allclose(demo["K_eff_norm_by_N"].astype(float),
                            demo["K_eff"].astype(float) / demo["n_tumor_vertices"].astype(float),
                            rtol=0.0, atol=1e-12))
    assert bool(np.allclose(demo["rho_perp"].astype(float)
                            + demo["dissociation_subspace_projection_frac"].astype(float),
                            1.0, rtol=0.0, atol=1e-9))
    assert bool((demo["r_emerg"].fillna(-1.0) != demo["rho_perp"].fillna(-2.0)).all())
    assert bool(np.isfinite(demo[["K_eff", "exteriority_tumor_only", "rho_perp", "r_emerg_l2_norm"]].to_numpy()).all())
    assert bool((demo["n_single_pool"] == demo["n_tumor_vertices"]).all())
    assert bool((demo["escort_mode"] == ESCORT_MODE).all())
    assert set(demo["cal_status"]).issubset({"OK", "INSUFFICIENT_SINGLE_POOL", "INSUFFICIENT_VALID_REPLICATES"})
    assert (demo["cal_status"] == "INSUFFICIENT_SINGLE_POOL").sum() == int((demo["n_single_pool"] < demo["k"] + 5).sum())
    assert demo["certified_gap_tumor_only"].max() <= 1e-8

    demo_csv = DIAG / "exploratory_tripartite_demo.csv"
    demo_json = DIAG / "exploratory_tripartite_demo_summary.json"
    demo.to_csv(demo_csv, index=False)

    logo_df = pd.DataFrame(logo_rows).sort_values(["donor_or_lineage", "gsm_accession", "module"]).reset_index(drop=True)
    logo_df.to_csv(DIAG / "module_decomposition_and_logo.csv", index=False)

    # Kish P_eff using actual GSE111065 lineage m_p (pair targets per lineage).
    m_p = pair_df.groupby("donor_or_lineage").size().sort_index()
    P_total = int(m_p.sum())
    sum_sq = int((m_p ** 2).sum())
    P_eff = float(P_total ** 2 / sum_sq)
    lineage_origin = pair_df.groupby("donor_or_lineage")["origin_class"].first().to_dict()
    mp_rows = []
    for donor, mval in m_p.items():
        sub = demo[demo["donor_or_lineage"] == donor]
        mp_rows.append({
            "donor_or_lineage": donor,
            "origin_class": lineage_origin[donor],
            "m_p": int(mval),
            "share_of_pairs": float(mval / P_total),
            "single_pool_N": int(single_counts.get(donor, 0)),
            "k_min": int(sub["k"].min()),
            "k_max": int(sub["k"].max()),
            "k_mean": float(sub["k"].mean()),
            "P_total_pairs": P_total,
            "sum_m_p_sq": sum_sq,
            "P_eff_kish": P_eff,
            "P_eff_over_lineages": float(P_eff / len(m_p)),
            "design_effect": float(P_total / P_eff),
        })
    mp_df = pd.DataFrame(mp_rows)
    assert len(mp_df) == 7 and abs(float(mp_df["P_eff_kish"].iloc[0]) - P_eff) <= 1e-12
    mp_df.to_csv(DIAG / "mp_and_kish_peff.csv", index=False)

    # Lineage-level complexity summary.
    lin_rows = []
    for donor in sorted(demo["donor_or_lineage"].unique()):
        sub = demo[demo["donor_or_lineage"] == donor]
        lin_rows.append({
            "donor_or_lineage": donor,
            "origin_class": str(sub["origin_class"].iloc[0]),
            "human_lineage_flag": bool(sub["human_lineage_flag"].iloc[0]),
            "n_targets": int(len(sub)),
            "m_p": int(m_p[donor]),
            "n_single_pool": int(single_counts.get(donor, 0)),
            "k_min": int(sub["k"].min()),
            "k_max": int(sub["k"].max()),
            "median_K_eff": float(sub["K_eff"].median()),
            "median_K_eff_norm_by_N": float(sub["K_eff_norm_by_N"].median()),
            "median_K_eff_ci_low": float(sub["K_eff_ci_low"].median()),
            "median_K_eff_ci_high": float(sub["K_eff_ci_high"].median()),
            "median_exteriority_tumor_only": float(sub["exteriority_tumor_only"].median()),
            "median_K_eff_alpha0_0_1": float(sub["K_eff_alpha0_0_1"].median()),
            "median_K_eff_alpha0_1_0": float(sub["K_eff_alpha0_1_0"].median()),
            "median_K_eff_alpha0_5_0": float(sub["K_eff_alpha0_5_0"].median()),
            "median_Delta_E_cal": float(sub["Delta_E_cal"].median()) if sub["Delta_E_cal"].notna().any() else float("nan"),
            "median_Z_cal": float(sub["Z_cal"].median()) if sub["Z_cal"].notna().any() else float("nan"),
            "n_cal_valid": int((sub["cal_status"] == "OK").sum()),
            "n_cal_insufficient": int((sub["cal_status"] == "INSUFFICIENT_SINGLE_POOL").sum()),
            "P_eff_kish": P_eff,
        })
    lin_df = pd.DataFrame(lin_rows).sort_values("donor_or_lineage").reset_index(drop=True)
    assert len(lin_df) == 7
    lin_df.to_csv(DIAG / "complexity_lineage_level.csv", index=False)

    ret_df = _pool_retention_table(pair_df, single_counts)
    ret_df.to_csv(DIAG / "retention_curve_by_k.csv", index=False)
    sweep_df = _retention_threshold_sweep(pair_df)
    assert len(sweep_df) == len(RETENTION_THRESHOLDS) * len(RETENTION_K_GRID) * 2
    sweep_df.to_csv(DIAG / "retention_threshold_sweep.csv", index=False)

    k_eff_norm_by_lineage = {
        str(donor): float(sub["K_eff_norm_by_N"].median())
        for donor, sub in demo.groupby("donor_or_lineage", sort=True)
    }
    k_eff_norm_k2 = demo.loc[demo["k"] == 2, "K_eff_norm_by_N"].astype(float)
    k_eff_pool_collinearity = {
        "raw_K_eff_definition": "exp(-sum_i w_i log w_i) over all N_tumor_vertices same-lineage single-CTC simplex vertices; no constraint on vertex weight sparsity",
        "normalized_column": "K_eff_norm_by_N = K_eff / n_tumor_vertices",
        "collinearity_statement": (
            "Raw K_eff scales with the number of eligible same-lineage single-CTC vertices N. "
            "Per-lineage median K_eff/N spans approximately 0.51 to 0.98 across the 7 lineages, "
            "and at k=2 the observed K_eff/N ratio spans approximately 0.27 to 0.99 (median ~0.62). "
            "Raw K_eff is therefore collinear with pool size and is not compared across lineages "
            "without K_eff_norm_by_N. This is an identifiability limit of unconstrained simplex "
            "entropy on non-clustered single CTCs; K_eff does not identify a biological cluster count."
        ),
        "per_lineage_median_K_eff_norm_by_N": k_eff_norm_by_lineage,
        "per_lineage_median_ratio_min": float(min(k_eff_norm_by_lineage.values())),
        "per_lineage_median_ratio_max": float(max(k_eff_norm_by_lineage.values())),
        "k2_ratio_min": float(k_eff_norm_k2.min()),
        "k2_ratio_max": float(k_eff_norm_k2.max()),
        "k2_ratio_median": float(k_eff_norm_k2.median()),
        "spearman_raw_K_eff_vs_n_tumor_vertices": float(
            stats.spearmanr(demo["K_eff"].astype(float), demo["n_tumor_vertices"].astype(float))[0]
        ),
        "identifiability_limit": "unconstrained simplex entropy is collinear with available non-clustered single-CTC pool size; no biological cluster-count interpretation",
    }

    nsingle_map = demo.set_index("donor_or_lineage")["n_single_pool"].to_dict()
    audit = {
        "utc": utc_now(),
        "wp": "WP-V2-4",
        "engine": "python_fallback",
        "status": "EXPLORATORY_DIAGNOSTICS_ONLY",
        "escort_mode": ESCORT_MODE,
        "tumor_only_simplex_mode": True,
        "single_ctc_escort_selection": False,
        "escort_reference_profiles_selected": 0,
        "escort_basis_shape": [int(counts.shape[1]), 0],
        "single_ctc_used_as_escort_proxy": False,
        "escort_blocker": {
            "reason": "GSE111065 has no purified non-malignant escort reference transcriptomes on disk; all 94 single-CTC samples are tumour-origin single CTCs.",
            "no_single_ctc_escort_claims": True,
        },
        "tumor_only_basis": {
            "construction": "A_0 = Ptilde = zero_safe_dirichlet_smoothing(all eligible same-lineage single CTCs, alpha0=1.0, eta=1e-3)",
            "n_tumor_vertices_equals_n_single_pool": True,
            "same_lineage_only": True,
        },
        "canonical_lineage_covariates": CANONICAL_COVARIATES,
        "canonical_lineage_covariate_scale": "log2(1 + CP10K_endo) averaged over listed gene symbols per covariate",
        "curated_modules": CURATED_MODULES,
        "dissociation_stress_subspace": {
            "name": "U_dissoc",
            "requested_gene_count": len(DISSOCIATION_STRESS_GENES),
            "matched_gene_count": len(matched_dissoc),
            "matched_genes_exact": matched_dissoc,
            "all_20_matched_in_GSE111065_endogenous": len(matched_dissoc) == 20,
            "disjoint_from_40_gene_panel": True,
            "basis": "one indicator dimension per matched U_dissoc gene (20-column orthonormal gene-indicator basis)",
            "rank": 20,
            "rho_perp_definition": "fraction of deviance-residual squared norm orthogonal to the curated disjoint 20-gene dissociation-stress indicator subspace U_dissoc; never a cluster-vs-single contrast",
            "module_projections_separate": True,
            "biological_modules_never_projected_out_in_rho_perp": True,
        },
        "rho_perp_definition": (
            "fraction of deviance-residual squared norm orthogonal to the curated disjoint "
            "20-gene dissociation-stress indicator subspace U_dissoc (FOS, JUN, JUNB, JUND, FOSB, "
            "EGR1, ATF3, DUSP1, HSPA1A, HSPA1B, HSP90AA1, HSP90AB1, HSPB1, ZFP36, BTG2, IER2, "
            "NR4A1, GADD45B, DNAJB1, SOCS3; 20/20 matched); never a cluster-vs-single contrast"
        ),
        "r_emerg_definition": "separate residual metric: L2 deviance-residual norm / sqrt(L_endogenous); never equal to rho_perp",
        "r_emerg_l2_norm_definition": "Euclidean norm of the deviance residual vector over 33121 endogenous genes",
        "module_projection_definition": (
            "separate biological-module diagnostics: inner product of residual with unit-norm indicator "
            "of each curated module; frac = projection^2 / residual norm^2; the four modules are never "
            "projected out inside rho_perp and their fractions do not sum to 1 - rho_perp"
        ),
        "k_eff_pool_size_collinearity": k_eff_pool_collinearity,
        "calibration": {
            "method": "vertex-count/depth-matched leave-k-out null calibration",
            "B_requested": CAL_B,
            "thinning": "exact multivariate hypergeometric (multivariate_hypergeometric) to shared target depth",
            "min_keep_frac": MIN_KEEP_FRAC,
            "shared_basis_size": "N_prime = N - k",
            "min_pool_requirement": "N >= k + 5",
            "status_when_insufficient": "INSUFFICIENT_SINGLE_POOL",
            "Delta_E_cal_definition": "mean over B leave-k-out draws of (exteriority observed target vs leave-k-out basis - exteriority k-vertex pseudo-cluster vs same leave-k-out basis)",
            "Z_cal_definition": "Delta_E_cal / (sd(Delta_E) / sqrt(n_valid))",
            "n_pairs_valid": int((demo["cal_status"] == "OK").sum()),
            "n_pairs_insufficient_single_pool": int((demo["cal_status"] == "INSUFFICIENT_SINGLE_POOL").sum()),
            "n_pairs_other_invalid": int((~demo["cal_status"].isin(["OK", "INSUFFICIENT_SINGLE_POOL"])).sum()),
            "median_Delta_E_cal_valid": float(demo.loc[demo["cal_status"] == "OK", "Delta_E_cal"].median()),
            "median_Z_cal_valid": float(demo.loc[demo["cal_status"] == "OK", "Z_cal"].median()),
            "single_pool_N_by_lineage": {k_: int(v_) for k_, v_ in nsingle_map.items()},
        },
        "smoothing_sensitivity": {
            "alpha0_grid": ALPHAS,
            "eta": 1e-3,
            "K_eff_median_by_alpha0": {
                str(a).replace(".", "_"): float(demo[f"K_eff_alpha0_{str(a).replace('.', '_')}"].median())
                for a in ALPHAS
            },
        },
        "vertex_bootstrap": {
            "B_ent": BOOT_ENT,
            "method": "resample tumor vertices with replacement, recompute Poisson-KL projection and K_eff; 2.5/97.5 percentiles",
            "median_ci_width": float((demo["K_eff_ci_high"] - demo["K_eff_ci_low"]).median()),
        },
        "kish_peff": {
            "m_p_definition": "number of matched target cluster pairs per donor_or_lineage (GSE111065 has no patient ID; lineage is the exploratory grouping proxy)",
            "m_p_by_lineage": {str(k_): int(v_) for k_, v_ in m_p.items()},
            "P_total_pairs": P_total,
            "sum_m_p_sq": sum_sq,
            "P_eff_kish": P_eff,
            "n_lineages": int(len(m_p)),
            "design_effect_pairs_over_peff": float(P_total / P_eff),
        },
        "artifacts": {
            "gse111065_45pair_reconciliation.csv": "45 rows",
            "gse111065_45pair_summary.json": "45-pair reconciliation plus per-lineage correlations, lineage-mean correlations and lineage-clustered bootstrap CIs (B=2000)",
            "exploratory_tripartite_demo.csv": "45 rows Tumor-Only Simplex Mode",
            "exploratory_tripartite_demo_summary.json": "exploratory summary (no biological/clinical validation claim)",
            "mp_and_kish_peff.csv": "7 lineage rows",
            "complexity_lineage_level.csv": "7 lineage rows",
            "module_decomposition_and_logo.csv": f"{len(logo_df)} rows (45 targets x 4 modules)",
            "retention_curve_by_k.csv": f"{len(ret_df)} rows (lineage x k grid)",
            "retention_threshold_sweep.csv": f"{len(sweep_df)} rows (min_keep_frac x k x origin_class kept/dropped counts and fractions)",
            "technical_mode_audit.json": "technical mode/escort blocker/U_dissoc/K_eff collinearity audit",
            "wp_v2_4_methods.json": "methods and matched U_dissoc gene list",
        },
        "artifacts_rows": {
            "demo_rows": int(len(demo)),
            "logo_rows": int(len(logo_df)),
            "retention_curve_rows": int(len(ret_df)),
            "retention_threshold_sweep_rows": int(len(sweep_df)),
        },
        "runtime_sec": float(time.perf_counter() - t_start),
        "limitations": [
            "All outputs are exploratory computational diagnostics, not biological or clinical validation.",
            "Escort calibration is blocked because GSE111065 contains no purified non-malignant escort reference cells on disk; no single CTC is used as an escort proxy.",
            "The 45 pairs span 7 donor/lineage proxies (4 human-source, 3 xenograft-model); xenograft-model pairs are never relabelled as human and GSE111065 is not confirmatory evidence.",
            "Curated subspace metrics are descriptive only; rho_perp is orthogonal to the curated 20-gene dissociation-stress U_dissoc subspace and is not a cluster-vs-single contrast; the four biological module projections are separate and never projected out inside rho_perp.",
            "Raw K_eff is collinear with the number of eligible same-lineage single-CTC vertices N; K_eff_norm_by_N is reported and unconstrained simplex entropy does not identify a biological cluster count on non-clustered single CTCs.",
            "N=45 pair-level p-values and lineage-mean p-values are descriptive diagnostics only; pairs are not independent and lineage-clustered bootstrap CIs are reported with B=2000 instead of treating N=45 as an independent sample.",
        ],
    }
    (DIAG / "technical_mode_audit.json").write_text(json.dumps(audit, indent=2), encoding="utf-8")

    demo_summary = {
        "status": "EXPLORATORY_DIAGNOSTICS_ONLY",
        "tumor_only_simplex_mode": True,
        "escort_mode": ESCORT_MODE,
        "disclaimer": "Exploratory Tumor-Only Simplex Mode diagnostics on real GSE111065 counts; no biological/clinical validation claim and no single-CTC escort claim.",
        "input": {
            "counts_npz": str(COUNTS_NPZ.relative_to(ROOT)),
            "counts_npz_sha256": sha256_file(COUNTS_NPZ),
            "sample_manifest": str(SAMPLE_MANIFEST.relative_to(ROOT)),
            "sample_manifest_sha256": sha256_file(SAMPLE_MANIFEST),
            "n_samples": 171,
            "n_single_labelled": 94,
            "n_cluster_labelled": 77,
            "feature_space": "33121 endogenous genes (92 ERCC spike-in columns excluded from the 33213-gene NPZ)",
        },
        "n_target_samples": int(len(demo)),
        "basis_construction": {
            "mode": "TUMOR_ONLY_SIMPLEX_A0_EQ_PTILDE",
            "tumor_vertices": "ALL eligible same-lineage single-CTC raw-count profiles (no exclusions, no marker-high escort selection); Dirichlet smoothing alpha0=1.0, eta=1e-3",
            "escort_reference_profiles": 0,
            "escort_mode": ESCORT_MODE,
            "calibration": audit["calibration"],
            "smoothing_sensitivity": audit["smoothing_sensitivity"],
            "vertex_bootstrap": audit["vertex_bootstrap"],
            "curated_modules": CURATED_MODULES,
            "dissociation_stress_subspace": audit["dissociation_stress_subspace"],
            "canonical_lineage_covariates": CANONICAL_COVARIATES,
        },
        "tripartite_outputs": {
            "K_eff": "exp(-sum_i w_i log w_i) over fitted Tumor-Only simplex vertex weights (49-75 single-CTC vertices per lineage); raw K_eff scales with pool size N, so K_eff_norm_by_N = K_eff/n_tumor_vertices is reported separately",
            "K_eff_norm_by_N": "K_eff / n_tumor_vertices; raw K_eff is collinear with same-lineage single-CTC pool size and is an unconstrained simplex entropy identifiability limit on non-clustered single CTCs",
            "rho_perp": "fraction of deviance-residual squared norm orthogonal to the curated disjoint 20-gene dissociation-stress indicator subspace U_dissoc (20/20 matched; separate from the four biological modules; never a cluster-vs-single contrast)",
            "r_emerg": "separate scaled residual norm L2/sqrt(L_endogenous), never equal to rho_perp",
            "r_emerg_l2_norm": "L2 norm of deviance residual",
            "module_projection_*": "separate residual projections onto each curated biological module; each module is projected separately and never projected out inside rho_perp; module fractions do not partition 1-rho_perp",
            "Delta_E_cal": "vertex-count/depth-matched leave-k-out calibrated exteriority shift (B=200)",
            "Z_cal": "Delta_E_cal / SE(Delta_E_cal)",
        },
        "distribution_summary": {
            "K_eff_median": float(demo["K_eff"].median()),
            "K_eff_iqr": [float(demo["K_eff"].quantile(0.25)), float(demo["K_eff"].quantile(0.75))],
            "K_eff_ci_low_median": float(demo["K_eff_ci_low"].median()),
            "K_eff_ci_high_median": float(demo["K_eff_ci_high"].median()),
            "exteriority_tumor_only_median": float(demo["exteriority_tumor_only"].median()),
            "rho_perp_median": float(demo["rho_perp"].median()),
            "rho_perp_iqr": [float(demo["rho_perp"].quantile(0.25)), float(demo["rho_perp"].quantile(0.75))],
            "r_emerg_median": float(demo["r_emerg"].median()),
            "r_emerg_l2_norm_median": float(demo["r_emerg_l2_norm"].median()),
            "Delta_E_cal_median_valid": audit["calibration"]["median_Delta_E_cal_valid"],
            "Z_cal_median_valid": audit["calibration"]["median_Z_cal_valid"],
            "n_cal_OK": audit["calibration"]["n_pairs_valid"],
            "n_cal_INSUFFICIENT_SINGLE_POOL": audit["calibration"]["n_pairs_insufficient_single_pool"],
            "max_certified_gap_tumor_only": float(demo["certified_gap_tumor_only"].max()),
            "P_eff_kish": P_eff,
            "K_eff_norm_by_N_median": float(demo["K_eff_norm_by_N"].median()),
            "dissociation_subspace_rank": 20,
            "dissociation_subspace_genes_matched": matched_dissoc,
        },
        "k_eff_pool_size_collinearity": k_eff_pool_collinearity,
        "runtime_sec": audit["runtime_sec"],
        "limitations": audit["limitations"],
    }
    demo_json.write_text(json.dumps(demo_summary, indent=2), encoding="utf-8")

    methods = {
        "utc": utc_now(),
        "wp": "WP-V2-4",
        "engine": "python_fallback",
        "status": "EXPLORATORY_DIAGNOSTICS_ONLY",
        "disclaimer": "Exploratory diagnostic outputs only; no biological or clinical validation claim and no confirmatory use of GSE111065.",
        "escort_mode": ESCORT_MODE,
        "tumor_only_simplex_mode": True,
        "pair_reconciliation": {
            "artifact_csv": str(pair_csv.relative_to(ROOT)),
            "artifact_summary_json": str(pair_json.relative_to(ROOT)),
            "n_pairs": pair_summary["n_pairs"],
            "pair_level": pair_summary["pair_level"],
            "pair_level_pvalue_role": pair_summary["pair_level_pvalue_role"],
            "per_lineage_correlations_m_p_ge_3": pair_summary["per_lineage_correlations_m_p_ge_3"],
            "lineage_means_correlations": pair_summary["lineage_means_correlations"],
            "lineage_clustered_bootstrap_B": pair_summary["lineage_clustered_bootstrap"]["B"],
            "lineage_clustered_bootstrap": pair_summary["lineage_clustered_bootstrap"],
            "reconciliation_status": "EXACT_MATCH_TO_FROZEN_DERIVED_TABLES",
        },
        "dissociation_stress_subspace": audit["dissociation_stress_subspace"],
        "k_eff_pool_size_collinearity": k_eff_pool_collinearity,
        "exploratory_tripartite_demo": {
            "artifact_csv": str(demo_csv.relative_to(ROOT)),
            "artifact_summary_json": str(demo_json.relative_to(ROOT)),
            "status": demo_summary["status"],
            "n_target_samples": demo_summary["n_target_samples"],
            "distribution_summary": demo_summary["distribution_summary"],
            "basis_construction": demo_summary["basis_construction"],
        },
        "diagnostics_artifacts": audit["artifacts"],
        "technical_mode_audit_json": str((DIAG / "technical_mode_audit.json").relative_to(ROOT)),
    }
    methods_path = DIAG / "wp_v2_4_methods.json"
    methods_path.write_text(json.dumps(methods, indent=2), encoding="utf-8")

    checks = [
        len(pair_df) == 45 and len(demo) == 45,
        pair_summary["human_pairs"] == 7 and pair_summary["human_lineages"] == 4,
        pair_summary["xenograft_pairs"] == 38 and pair_summary["xenograft_lineages"] == 3,
        pair_summary["n_pseudo_downsampled"] == 41 and pair_summary["n_natural_downsampled"] == 4,
        abs(pair_summary["pair_level"]["pearson_r_all_features"] - EXPECTED_PAIR_R) <= 1e-12,
        abs(pair_summary["pair_level"]["spearman_rho"] - EXPECTED_PAIR_RHO) <= 1e-12,
        bool((demo["certified_gap_tumor_only"] <= 1e-8).all()),
        bool((demo["escort_mode"] == ESCORT_MODE).all()),
        bool((demo["r_emerg"] != demo["rho_perp"]).all()),
        bool((demo["n_single_pool"] == demo["n_tumor_vertices"]).all()),
        len(logo_df) == 180 and len(mp_df) == 7 and len(lin_df) == 7,
        len(sweep_df) == 32 and set(sweep_df["min_keep_frac"].astype(float)) == set(RETENTION_THRESHOLDS)
        and set(sweep_df["k"].astype(int)) == set(RETENTION_K_GRID),
        len(matched_dissoc) == 20 and set(matched_dissoc) == set(DISSOCIATION_STRESS_GENES)
        and bool((demo["dissociation_subspace_rank"].astype(int) == 20).all()),
        bool(np.allclose(demo["K_eff_norm_by_N"].astype(float),
                         demo["K_eff"].astype(float) / demo["n_tumor_vertices"].astype(float),
                         rtol=0.0, atol=1e-12)),
        len(pair_summary.get("per_lineage_correlations_m_p_ge_3", [])) == 3
        and pair_summary["lineage_clustered_bootstrap"]["B"] == 2000
        and set(pair_summary["lineage_means_correlations"]["wp4_vs_tech_endo_n_det"]) == {
            "all_7_lineages", "human_only_4_lineages", "xenograft_only_3_lineages"},
    ]
    print(json.dumps({
        "wp": "WP-V2-4", "status": "EXPLORATORY_DIAGNOSTICS_ONLY",
        "pairs": len(pair_df), "demo_rows": len(demo),
        "pair_level": pair_summary["pair_level"],
        "escort_mode": ESCORT_MODE,
        "cal_OK": int((demo["cal_status"] == "OK").sum()),
        "cal_insufficient": int((demo["cal_status"] == "INSUFFICIENT_SINGLE_POOL").sum()),
        "K_eff_median": float(demo["K_eff"].median()),
        "K_eff_norm_by_N_median": float(demo["K_eff_norm_by_N"].median()),
        "rho_perp_median": float(demo["rho_perp"].median()),
        "r_emerg_median": float(demo["r_emerg"].median()),
        "P_eff_kish": P_eff,
        "dissociation_subspace_rank": 20,
        "dissociation_subspace_genes_matched": matched_dissoc,
        "retention_threshold_sweep_rows": len(sweep_df),
        "runtime_sec": audit["runtime_sec"],
        "checks": f"{sum(checks)}/{len(checks)}",
    }, indent=2))
    if all(checks):
        wp_state.append_log(
            "WP-V2-4 | python3 scripts/celluquence_v2/py_bridge/run_wp_v2_4.py | exit=0 | "
            f"pairs=45 tumor_only_demo=45 escort_mode={ESCORT_MODE} cal_OK={int((demo['cal_status'] == 'OK').sum())} | "
            "engine=python_fallback"
        )
        return 0
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
