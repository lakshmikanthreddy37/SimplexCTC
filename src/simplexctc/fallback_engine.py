#!/usr/bin/env python3
"""Celluquence v2 (Tier 2) core mathematics — Python fallback engine.

Zero external crates are relevant because the Rust toolchain is absent; this module
implements the same mathematics with NumPy/SciPy and exposes the required CLI
subcommands. All randomness is seeded and reproducible.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from dataclasses import dataclass, asdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Iterable

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results" / "reproduced" / "pipeline"
PANEL_CSV = ROOT / "results" / "tables" / "SUPPLEMENTARY_TABLE_40_GENE_PANEL.csv"

STATUSES = {
    "programme": "BLOCKED_EXTERNAL_EVIDENCE_OR_ACTION",
    "scientific": "COMPUTATIONALLY_VALIDATED_BIOLOGY_NOT_DEMONSTRATED",
    "track_a": "METHODS_MANUSCRIPT_READY_FOR_EXTERNAL_REVIEW",
    "track_b": "CLOSED_DATA_UNAVAILABLE",
    "arm_b": "NOT_EXECUTABLE_DATA_UNAVAILABLE",
}

ESCORT_MARKERS = {
    "WBC": ["PTPRC", "LCP1", "CORO1A"],
    "neutrophil": ["FCGR3B", "CSF3R", "CXCR2"],
    "T_cell": ["CD3D", "CD3E", "CD2"],
    "platelet": ["PPBP", "PF4", "ITGA2B"],
    "CAF": ["COL1A1", "COL1A2", "FAP"],
    "endothelial": ["PECAM1", "VWF", "CDH5"],
}
DISSOCIATION_MODULE = ["HIF1A", "VEGFA", "SLC2A1", "CA9", "LDHA", "PGK1", "BNIP3", "NDRG1", "ENO1", "ALDOA"]
# Curated dissociation-stress subspace U_dissoc for the exploratory
# GSE111065 residual metric.  These genes are disjoint from the 40-gene
# biological panel/modules; rho_perp is orthogonal to this subspace only.
DISSOCIATION_STRESS_GENES = [
    "FOS", "JUN", "JUNB", "JUND", "FOSB", "EGR1", "ATF3", "DUSP1",
    "HSPA1A", "HSPA1B", "HSP90AA1", "HSP90AB1", "HSPB1", "ZFP36",
    "BTG2", "IER2", "NR4A1", "GADD45B", "DNAJB1", "SOCS3",
]


def utc_now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def load_panel() -> list[dict]:
    with PANEL_CSV.open(newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def panel_genes() -> list[str]:
    return [r["gene_symbol"] for r in load_panel()]


def normalize(v: np.ndarray) -> np.ndarray:
    v = np.asarray(v, dtype=np.float64)
    s = float(v.sum())
    if s <= 0 or not np.isfinite(s):
        raise ValueError("cannot normalize a zero/non-finite vector")
    return v / s


def zero_safe_dirichlet_smoothing(
    counts: np.ndarray,
    alpha0: float = 1.0,
    eta: float = 1e-3,
) -> np.ndarray:
    """Return G x N smoothed simplex vertices.

    pbar_g = (sum_i x_gi + eta) / (sum_i L_i + G eta)
    ptilde_gi = (x_gi + alpha0 pbar_g) / (L_i + alpha0)
    """
    X = np.asarray(counts, dtype=np.float64)
    if X.ndim != 2 or (X < 0).any():
        raise ValueError("counts must be a non-negative 2D array")
    n, g = X.shape
    L = X.sum(axis=1)
    if (L <= 0).any():
        raise ValueError("zero library size")
    pbar = (X.sum(axis=0) + eta) / (L.sum() + g * eta)
    P = (X + alpha0 * pbar[None, :]) / (L[:, None] + alpha0)
    # Numerical normalisation; columns should already sum to 1.
    P = P / P.sum(axis=1, keepdims=True)
    return P.T  # G x N


def project_poisson_kl(
    y: np.ndarray,
    A: np.ndarray,
    tol: float = 1e-8,
    max_iter: int = 5000,
) -> tuple[np.ndarray, float, float, int]:
    """Certified Poisson-KL simplex projection (multiplicative warm start + Newton).

    Minimises D(y/L || A theta) over theta in the probability simplex.
    Returns (theta, exteriority, certified_gap, iterations), with
    certified_gap = max_c (A^T (y/(A theta)))_c / L - 1 <= tol on exit
    (interior optimum has every multiplier equal to 1).
    """
    y = np.asarray(y, dtype=np.float64)
    A = np.asarray(A, dtype=np.float64)
    if y.ndim != 1 or A.ndim != 2 or A.shape[0] != y.shape[0]:
        raise ValueError("shape mismatch")
    L = float(y.sum())
    if L <= 0:
        raise ValueError("zero library size")
    if (y < 0).any() or (A < 0).any():
        raise ValueError("negative counts or vertex probabilities")
    col = A.sum(axis=0, keepdims=True)
    if (col <= 0).any():
        raise ValueError("zero vertex column")
    A = A / col
    C = A.shape[1]

    # Multiplicative (EM) warm start: monotone and globally convergent.
    theta = np.full(C, 1.0 / C, dtype=np.float64)
    work_tol = min(tol, 1e-10)
    for _ in range(min(80, max_iter)):
        Atheta = np.maximum(A @ theta, 1e-300)
        g = (A.T @ (y / Atheta)) / L
        if float(g.max() - 1.0) <= work_tol:
            break
        theta = theta * g
        theta /= theta.sum()
    theta = np.maximum(theta, 0.0)
    theta /= theta.sum()

    def _obj(t: np.ndarray) -> float:
        # KL up to an additive constant; minimised at the I-projection.
        At = np.maximum(A @ t, 1e-300)
        mask = y > 0
        return -float(np.sum(y[mask] * np.log(At[mask]))) / L

    n_newton = 0
    for n_newton in range(1, min(200, max_iter) + 1):
        Atheta = np.maximum(A @ theta, 1e-300)
        g = (A.T @ (y / Atheta)) / L
        gap = float(g.max() - 1.0)
        if gap <= work_tol:
            break
        # Active set: pin zero components with multiplier below 1 (KKT).
        free = ~((theta <= 1e-14) & (g < 1.0 - 1e-12))
        idx = np.flatnonzero(free)
        k = len(idx)
        if k == 0:
            break
        Af = A[:, idx]
        h_w = np.zeros_like(y)
        y_pos = y > 0
        h_w[y_pos] = y[y_pos] / (Atheta[y_pos] ** 2)
        H = (Af.T * h_w) @ Af / L
        H = H + 1e-12 * np.eye(k)
        ones = np.ones(k)
        K = np.zeros((k + 1, k + 1))
        K[:k, :k] = H
        K[:k, k] = ones
        K[k, :k] = ones
        rhs = np.concatenate([g[idx], [0.0]])
        try:
            sol = np.linalg.solve(K, rhs)
        except np.linalg.LinAlgError:
            sol = np.linalg.lstsq(K, rhs, rcond=None)[0]
        d = sol[:k]
        grad_f = -g[idx]
        if float(grad_f @ d) >= 0.0:
            # Not a descent direction; take a safeguarded multiplicative step.
            theta = theta * g
            theta /= theta.sum()
            theta = np.maximum(theta, 0.0)
            theta /= theta.sum()
            continue
        step = 1.0
        neg = d < 0
        if neg.any():
            step = min(step, 0.99 * float(np.min(-theta[idx][neg] / d[neg])))
        f0 = _obj(theta)
        theta_old = theta.copy()
        accepted = False
        for _ in range(60):
            cand = theta_old.copy()
            cand[idx] = theta_old[idx] + step * d
            if (cand[idx] < -1e-15).any():
                step *= 0.5
                continue
            cand = np.maximum(cand, 0.0)
            s = float(cand.sum())
            if s <= 0:
                step *= 0.5
                continue
            cand /= s
            if _obj(cand) <= f0 - 1e-18 or step < 1e-12:
                theta = cand
                accepted = True
                break
            step *= 0.5
        if not accepted:
            theta = theta_old * g
            theta /= theta.sum()
            theta = np.maximum(theta, 0.0)
            theta /= theta.sum()

    # Safeguarded active-set polish when boundary components slow Newton/EM.
    if gap > work_tol:
        theta, gap = _active_set_polish(y, A, theta, tol=work_tol)
        if gap > tol:
            theta, gap = _kkt_newton_refine(y, A, theta, target_tol=min(tol, 1e-10))
    Atheta = np.maximum(A @ theta, 1e-300)
    g = (A.T @ (y / Atheta)) / L
    gap = float(g.max() - 1.0)
    ext = exteriority(y, A, theta)
    return theta, ext, gap, n_newton


def _active_set_polish(
    y: np.ndarray,
    A: np.ndarray,
    theta0: np.ndarray,
    tol: float = 1e-10,
) -> tuple[np.ndarray, float]:
    """SLSQP warm start + exact equality-Newton active-set polish.

    A and y are validated/normalised by ``project_poisson_kl``. Returns the
    polished simplex weights and final first-order certified gap.
    """
    from scipy.optimize import minimize

    L = float(y.sum())
    G, C = A.shape
    pos = y > 0
    y_pos = y[pos]

    def obj(t: np.ndarray) -> float:
        At = np.maximum(A @ t, 1e-300)
        return -float(np.sum(y_pos * np.log(At[pos]))) / L

    def mult(t: np.ndarray) -> np.ndarray:
        At = np.maximum(A @ t, 1e-300)
        return (A.T @ (y / At)) / L

    # SLSQP identifies the active support reliably from a feasible start.
    g0 = mult(theta0)
    if float(g0.max() - 1.0) > tol:
        res = minimize(
            obj, theta0, jac=lambda t: -mult(t), method="SLSQP",
            bounds=[(0.0, 1.0)] * C,
            constraints=[{
                "type": "eq",
                "fun": lambda t: float(np.sum(t) - 1.0),
                "jac": lambda t: np.ones(C),
            }],
            options={"ftol": 1e-15, "maxiter": 400, "disp": False},
        )
        cand = np.clip(res.x, 0.0, None)
        s = float(cand.sum())
        if s > 0 and np.all(np.isfinite(cand)):
            theta0 = cand / s

    theta = np.maximum(np.asarray(theta0, dtype=np.float64), 0.0).copy()
    theta /= theta.sum()
    free = theta > 1e-12
    if not free.any():
        free[int(np.argmax(theta))] = True
    theta[~free] = 0.0
    theta[free] /= theta[free].sum()

    for _outer in range(100):
        for _inner in range(100):
            At = np.maximum(A @ theta, 1e-300)
            g = (A.T @ (y / At)) / L
            idx = np.flatnonzero(free)
            k = len(idx)
            if k == 0:
                break
            gap = float(g.max() - 1.0)
            free_res = float(np.max(np.abs(g[idx] - 1.0)))
            if gap <= tol * 0.5 and free_res <= tol:
                break
            Af = A[:, idx]
            hw = np.zeros(G, dtype=np.float64)
            hw[pos] = y_pos / (At[pos] ** 2)
            H = (Af.T * hw) @ Af / L
            tr = float(np.trace(H)) / max(k, 1)
            H = H + max(1e-14, 1e-12 * tr) * np.eye(k)
            ones = np.ones(k)
            K = np.zeros((k + 1, k + 1))
            K[:k, :k] = H
            K[:k, k] = ones
            K[k, :k] = ones
            rhs = np.concatenate([g[idx], [0.0]])
            try:
                sol = np.linalg.solve(K, rhs)
            except np.linalg.LinAlgError:
                sol = np.linalg.lstsq(K, rhs, rcond=None)[0]
            d = sol[:k]
            if not np.all(np.isfinite(d)):
                break
            neg = d < 0
            step = 1.0
            hit = None
            if neg.any():
                ratios = -theta[idx][neg] / d[neg]
                minr = float(np.min(ratios))
                if minr < step:
                    step = minr
                    hit = idx[neg][ratios <= minr + 1e-15]
            f0 = obj(theta)
            if hit is not None:
                cand = theta.copy()
                cand[idx] = theta[idx] + step * d
                cand = np.maximum(cand, 0.0)
                cand[~free] = 0.0
                s = float(cand[idx].sum())
                if s <= 0:
                    break
                cand[idx] /= s
                theta = cand
                add = np.zeros(C, dtype=bool)
                add[hit] = True
                add |= free & (theta <= 1e-15)
                free[add] = False
                theta[~free] = 0.0
                if not free.any():
                    break
                theta[free] /= theta[free].sum()
            else:
                accepted = False
                ts = 1.0
                for _ls in range(30):
                    cand = theta.copy()
                    cand[idx] = theta[idx] + ts * d
                    cand = np.maximum(cand, 0.0)
                    cand[~free] = 0.0
                    s = float(cand[idx].sum())
                    if s <= 0:
                        ts *= 0.5
                        continue
                    cand[idx] /= s
                    if obj(cand) <= f0 + 1e-4 * ts * float((-g[idx]) @ d) + 1e-18 * abs(f0):
                        theta = cand
                        accepted = True
                        break
                    ts *= 0.5
                if not accepted:
                    break
        g = mult(theta)
        active = ~free
        if active.any() and bool((g > 1.0 + tol * 0.1)[active].any()):
            rel = np.flatnonzero(active & (g > 1.0 + tol * 0.1))
            free[rel] = True
            eps = 1e-12
            theta = theta * (1.0 - eps * len(rel))
            theta[rel] = eps / len(rel)
            theta /= theta.sum()
            continue
        break
    g = mult(theta)
    return theta, float(g.max() - 1.0)


def _kkt_newton_refine(
    y: np.ndarray,
    A: np.ndarray,
    theta0: np.ndarray,
    target_tol: float = 1e-10,
    max_iter: int = 25,
) -> tuple[np.ndarray, float]:
    """Final equality-constrained Newton refinement to meet the KL KKT tolerance.

    This is only invoked when the safeguarded active-set polish leaves a tiny
    residual KKT gap above the requested tolerance.  It accepts steps that
    strictly reduce the KKT gap even when the primal objective changes only at
    floating-point round-off scale (~1e-15), while preserving positivity and the
    simplex constraints.
    """
    y = np.asarray(y, dtype=np.float64)
    A = np.asarray(A, dtype=np.float64)
    L = float(y.sum())
    pos = y > 0
    y_pos = y[pos]
    C = A.shape[1]

    def obj(t: np.ndarray) -> float:
        At = np.maximum(A @ t, 1e-300)
        return -float(np.sum(y_pos * np.log(At[pos]))) / L

    def mult(t: np.ndarray) -> np.ndarray:
        At = np.maximum(A @ t, 1e-300)
        return (A.T @ (y / At)) / L

    theta = np.maximum(np.asarray(theta0, dtype=np.float64), 0.0).copy()
    if theta.sum() <= 0:
        return theta0, float("inf")
    theta /= theta.sum()

    for _ in range(max_iter):
        g = mult(theta)
        gap = float(g.max() - 1.0)
        if gap <= target_tol:
            break
        support = theta > 1e-14
        if not support.any():
            break
        violating = (~support) & (g > 1.0 + target_tol)
        if violating.any():
            react = np.flatnonzero(violating)
            theta[react] = 1e-10
            theta /= theta.sum()
            support = theta > 0
        idx = np.flatnonzero(support)
        k = len(idx)
        At = np.maximum(A @ theta, 1e-300)
        hw = np.zeros(A.shape[0], dtype=np.float64)
        hw[pos] = y_pos / (At[pos] ** 2)
        Af = A[:, idx]
        H = (Af.T * hw) @ Af / L
        tr = float(np.trace(H)) / max(k, 1)
        H = H + max(1e-14, 1e-12 * tr) * np.eye(k)
        K = np.zeros((k + 1, k + 1))
        K[:k, :k] = H
        K[:k, k] = 1.0
        K[k, :k] = 1.0
        rhs = np.concatenate([g[idx], [0.0]])
        try:
            sol = np.linalg.solve(K, rhs)
        except np.linalg.LinAlgError:
            sol = np.linalg.lstsq(K, rhs, rcond=None)[0]
        d = sol[:k]
        if not np.all(np.isfinite(d)):
            break
        step = 1.0
        neg = d < 0
        if neg.any():
            step = min(step, 0.99 * float(np.min(-theta[idx][neg] / d[neg])))
        f0 = obj(theta)
        accepted = False
        for _ls in range(40):
            cand = theta.copy()
            cand[idx] = theta[idx] + step * d
            if (cand[idx] < -1e-15).any():
                step *= 0.5
                continue
            cand = np.maximum(cand, 0.0)
            s = float(cand.sum())
            if s <= 0:
                step *= 0.5
                continue
            cand /= s
            f1 = obj(cand)
            g1 = mult(cand)
            gap1 = float(g1.max() - 1.0)
            if gap1 < gap and f1 <= f0 + 1e-12 * max(1.0, abs(f0)):
                theta = cand
                accepted = True
                break
            step *= 0.5
        if not accepted:
            break
    final_gap = float(mult(theta).max() - 1.0)
    return theta, final_gap


def exteriority(y: np.ndarray, A: np.ndarray, theta: np.ndarray) -> float:
    y = np.asarray(y, dtype=np.float64)
    L = float(y.sum())
    Atheta = np.maximum(np.asarray(A, dtype=np.float64) @ theta, 1e-300)
    mask = y > 0
    return float(np.sum((y[mask] / L) * np.log((y[mask] / L) / Atheta[mask])))


def multivariate_hypergeom_downsample(
    vec: np.ndarray,
    target_total: int,
    rng: np.random.Generator,
) -> np.ndarray:
    """Exact integer-count downsampling with conservation (WP4 parity)."""
    v = np.asarray(vec)
    total = int(v.sum())
    if target_total >= total:
        return v.copy()
    if target_total <= 0:
        return np.zeros_like(v)
    nz = np.flatnonzero(v > 0)
    drawn = rng.multivariate_hypergeometric(v[nz].astype(np.int64), int(target_total))
    out = np.zeros_like(v, dtype=np.int64)
    out[nz] = drawn
    assert int(out.sum()) == int(target_total)
    assert (out <= v).all() and (out >= 0).all()
    return out


CLUSTER_BIO_GENES: dict[str, list[str]] = {
    "adhesion_desmosome": ["JUP", "DSP", "DSC2", "DSG2", "PKP1", "PKP2", "PKP3", "CD44", "ICAM1", "ITGB1"],
    "stemness": ["POU5F1", "NANOG", "SOX2", "KLF4", "MYC", "ALDH1A1", "PROM1", "BMI1", "SIN3A", "DPPA3"],
    "hypoxia": ["HIF1A", "VEGFA", "SLC2A1", "CA9", "LDHA", "PGK1", "BNIP3", "NDRG1", "ENO1", "ALDOA"],
    "epithelial": ["EPCAM", "CDH1", "KRT8", "KRT18", "KRT19", "KRT7", "CLDN3", "CLDN4", "CLDN7", "MUC1"],
}
ALL_40_GENES: list[str] = [g for sig in CLUSTER_BIO_GENES.values() for g in sig]


def score_40_gene_cluster_bio(
    counts: np.ndarray,
    gene_names: list[str],
    ercc_mask: np.ndarray | None = None,
) -> np.ndarray:
    """v2 parity implementation of WP4 S_cluster_bio = mean_g log2(CPM_endo_g/100 + 1)."""
    if counts.ndim != 2:
        raise ValueError("counts must be 2D")
    if len(gene_names) != counts.shape[1]:
        raise ValueError("gene_names length must match counts.shape[1]")
    gene_to_idx = {g: i for i, g in enumerate(gene_names)}
    missing = [g for g in ALL_40_GENES if g not in gene_to_idx]
    if missing:
        raise ValueError(f"Missing required 40-gene panel members: {missing}")
    if ercc_mask is None:
        endo_counts = counts
    else:
        endo_counts = counts[:, ~ercc_mask]
    L_endo = endo_counts.sum(axis=1).astype(np.float64)
    if (L_endo <= 0).any():
        raise ValueError("Zero endogenous library size encountered")
    idx_40 = [gene_to_idx[g] for g in ALL_40_GENES]
    c_40 = counts[:, idx_40].astype(np.float64)
    cp10k = (c_40 / L_endo[:, None]) * 1e4
    return np.log2(cp10k + 1.0).mean(axis=1)


def build_v2_matched_pairs(
    df,
    counts: np.ndarray,
    cell_id_order: list[str],
    seed: int = 20261218,
    allow_reuse: bool = False,
    depth_caliper_log10: float = 0.10,
    min_post_match_depth: int = 1000,
    min_keep_frac: float = 0.25,
    build_arm_c: bool = True,
):
    """v2 parity implementation of WP4 audited A-vs-B / B-vs-C matching."""
    import pandas as pd

    if counts.ndim != 2 or not np.issubdtype(counts.dtype, np.integer) or (counts < 0).any():
        raise ValueError("counts must be a 2D non-negative integer array")
    if len(cell_id_order) != counts.shape[0] or len(set(cell_id_order)) != len(cell_id_order):
        raise ValueError("Invalid cell_id_order")
    required = {"patient_id", "blood_draw_id", "cell_id", "y_cluster", "n_cells", "qc_pass", "tumour_origin_confirmed"}
    if required - set(df.columns):
        raise ValueError(f"Missing columns: {sorted(required - set(df.columns))}")
    if df["cell_id"].isna().any() or df["cell_id"].nunique() != len(df):
        raise ValueError("Duplicate or null cell_id in df")
    if df["patient_id"].isna().any() or df["blood_draw_id"].isna().any():
        raise ValueError("Null patient_id or blood_draw_id")
    if not set(df["y_cluster"].unique()).issubset({0, 1}) or (df["n_cells"] < 1).any():
        raise ValueError("Invalid y_cluster or n_cells")
    row_map = {str(cid): i for i, cid in enumerate(cell_id_order)}
    if set(df["cell_id"].astype(str)) - set(row_map.keys()):
        raise ValueError("df contains cell_ids absent from cell_id_order")

    rng = np.random.default_rng(seed)
    df_val = df.copy()
    df_val["raw_L_endo"] = [int(counts[row_map[str(c)]].sum()) for c in df_val["cell_id"]]
    eligible = df_val[
        (df_val["qc_pass"] == True)
        & (df_val["tumour_origin_confirmed"] == True)
        & (df_val["raw_L_endo"] >= min_post_match_depth)
    ].copy()
    audit = {
        "total_input": int(len(df_val)),
        "excluded_qc_origin_or_low_depth": int(len(df_val) - len(eligible)),
        "unmatched_ab_clusters": 0,
        "rejected_ab_caliper_or_excessive_thinning": 0,
        "matched_ab_pairs": 0,
        "matched_bc_pairs": 0,
        "pair_logs": [],
    }
    clusters = eligible[eligible["y_cluster"] == 1]
    singles = eligible[(eligible["y_cluster"] == 0) & (eligible["n_cells"] == 1)]
    used_ab: set[str] = set()
    ab_rows, ab_counts = [], []
    for _, crow in clusters.iterrows():
        pid, did, cid_nat, k = str(crow["patient_id"]), str(crow["blood_draw_id"]), str(crow["cell_id"]), int(crow["n_cells"])
        if k < 2:
            audit["unmatched_ab_clusters"] += 1
            continue
        pool = singles[(singles["patient_id"] == pid) & (singles["blood_draw_id"] == did)]
        if not allow_reuse:
            pool = pool[~pool["cell_id"].isin(used_ab)]
        if len(pool) < k:
            audit["unmatched_ab_clusters"] += 1
            continue
        chosen = pool.iloc[rng.choice(len(pool), size=k, replace=False)]
        src_ids = [str(c) for c in chosen["cell_id"].tolist()]
        c_nat_orig = counts[row_map[cid_nat]].astype(np.int64).copy()
        c_pse_orig = sum((counts[row_map[s]].astype(np.int64) for s in src_ids), np.zeros(counts.shape[1], dtype=np.int64))
        l_nat_0, l_pse_0 = int(c_nat_orig.sum()), int(c_pse_orig.sum())
        target_l = min(l_nat_0, l_pse_0)
        f_nat, f_pse = target_l / l_nat_0, target_l / l_pse_0
        if f_nat < min_keep_frac or f_pse < min_keep_frac or target_l < min_post_match_depth:
            audit["rejected_ab_caliper_or_excessive_thinning"] += 1
            audit["pair_logs"].append({
                "arm": "A_vs_B", "patient_id": pid, "blood_draw_id": did, "k": k,
                "orig_nat_depth": l_nat_0, "orig_pse_depth": l_pse_0,
                "final_nat_depth": 0, "final_pse_depth": 0,
                "downsample_frac_nat": f_nat, "downsample_frac_pse": f_pse,
                "source_cell_ids": ",".join(src_ids),
                "match_status": "FAIL", "fail_reason": "excessive_downsampling_or_low_target_depth",
            })
            continue
        c_nat_fin = multivariate_hypergeom_downsample(c_nat_orig, target_l, rng)
        c_pse_fin = multivariate_hypergeom_downsample(c_pse_orig, target_l, rng)
        l_nat_1, l_pse_1 = int(c_nat_fin.sum()), int(c_pse_fin.sum())
        log_diff = abs(math.log10(l_nat_1) - math.log10(l_pse_1))
        if log_diff > depth_caliper_log10 or l_nat_1 < min_post_match_depth or l_pse_1 < min_post_match_depth:
            audit["rejected_ab_caliper_or_excessive_thinning"] += 1
            audit["pair_logs"].append({
                "arm": "A_vs_B", "patient_id": pid, "blood_draw_id": did, "k": k,
                "orig_nat_depth": l_nat_0, "orig_pse_depth": l_pse_0,
                "final_nat_depth": l_nat_1, "final_pse_depth": l_pse_1,
                "downsample_frac_nat": l_nat_1 / l_nat_0, "downsample_frac_pse": l_pse_1 / l_pse_0,
                "source_cell_ids": ",".join(src_ids),
                "match_status": "FAIL", "fail_reason": "post_match_caliper_fail",
            })
            continue
        if not allow_reuse:
            used_ab.update(src_ids)
        audit["matched_ab_pairs"] += 1
        pair_id = f"{pid}__{did}__AB_{audit['matched_ab_pairs']}"
        audit["pair_logs"].append({
            "arm": "A_vs_B", "pair_id": pair_id, "patient_id": pid, "blood_draw_id": did, "k": k,
            "orig_nat_depth": l_nat_0, "orig_pse_depth": l_pse_0,
            "final_nat_depth": l_nat_1, "final_pse_depth": l_pse_1,
            "downsample_frac_nat": l_nat_1 / l_nat_0, "downsample_frac_pse": l_pse_1 / l_pse_0,
            "source_cell_ids": ",".join(src_ids),
            "match_status": "PASS", "fail_reason": "",
        })
        ab_rows.append({"pair_id": pair_id, "patient_id": pid, "blood_draw_id": did, "cell_id": cid_nat, "arm": "A_natural", "n_cells": k, "L_endo": l_nat_1, "source_cell_ids": cid_nat, "pseudo_seed": seed})
        ab_counts.append(c_nat_fin)
        ab_rows.append({"pair_id": pair_id, "patient_id": pid, "blood_draw_id": did, "cell_id": f"PSEUDO_{pair_id}", "arm": "B_pseudo", "n_cells": k, "L_endo": l_pse_1, "source_cell_ids": ",".join(src_ids), "pseudo_seed": seed})
        ab_counts.append(c_pse_fin)
    bc_rows, bc_counts = [], []
    if build_arm_c and ab_rows:
        nat_ab = pd.DataFrame(ab_rows)
        nat_ab = nat_ab[nat_ab["arm"] == "A_natural"]
        used_bc: set[str] = set()
        for _, nrow in nat_ab.iterrows():
            pid, did, k = str(nrow["patient_id"]), str(nrow["blood_draw_id"]), int(nrow["n_cells"])
            pool = singles[(singles["patient_id"] == pid) & (singles["blood_draw_id"] == did)]
            if not allow_reuse:
                pool = pool[~pool["cell_id"].isin(used_bc)]
            if len(pool) < 2 * k:
                continue
            pos = rng.choice(len(pool), size=2 * k, replace=False)
            ids_b = [str(c) for c in pool.iloc[pos[:k]]["cell_id"].tolist()]
            ids_c = [str(c) for c in pool.iloc[pos[k:]]["cell_id"].tolist()]
            cb_0 = sum((counts[row_map[s]].astype(np.int64) for s in ids_b), np.zeros(counts.shape[1], dtype=np.int64))
            cc_0 = sum((counts[row_map[s]].astype(np.int64) for s in ids_c), np.zeros(counts.shape[1], dtype=np.int64))
            lb_0, lc_0 = int(cb_0.sum()), int(cc_0.sum())
            tgt = min(lb_0, lc_0)
            if tgt / lb_0 < min_keep_frac or tgt / lc_0 < min_keep_frac or tgt < min_post_match_depth:
                continue
            cb_1 = multivariate_hypergeom_downsample(cb_0, tgt, rng)
            cc_1 = multivariate_hypergeom_downsample(cc_0, tgt, rng)
            if not allow_reuse:
                used_bc.update(ids_b + ids_c)
            audit["matched_bc_pairs"] += 1
            pid_bc = f"{pid}__{did}__BC_{audit['matched_bc_pairs']}"
            bc_rows.append({"pair_id": pid_bc, "patient_id": pid, "blood_draw_id": did, "cell_id": f"PSEUDO_B_{pid_bc}", "arm": "B_pseudo", "n_cells": k, "L_endo": int(cb_1.sum()), "source_cell_ids": ",".join(ids_b), "pseudo_seed": seed})
            bc_counts.append(cb_1)
            bc_rows.append({"pair_id": pid_bc, "patient_id": pid, "blood_draw_id": did, "cell_id": f"PSEUDO_C_{pid_bc}", "arm": "C_pseudo", "n_cells": k, "L_endo": int(cc_1.sum()), "source_cell_ids": ",".join(ids_c), "pseudo_seed": seed})
            bc_counts.append(cc_1)
    return (
        pd.DataFrame(ab_rows),
        np.vstack(ab_counts) if ab_counts else np.empty((0, counts.shape[1]), dtype=np.int64),
        pd.DataFrame(bc_rows),
        np.vstack(bc_counts) if bc_counts else np.empty((0, counts.shape[1]), dtype=np.int64),
        audit,
    )


def tumor_mixing_entropy(theta_tumor: np.ndarray) -> tuple[float, np.ndarray]:
    u = np.asarray(theta_tumor, dtype=np.float64)
    s = float(u.sum())
    if s <= 0:
        return 1.0, u
    w = u / s
    mask = w > 0
    K = float(np.exp(-np.sum(w[mask] * np.log(w[mask]))))
    return K, w


@dataclass
class TripartiteResult:
    epsilon_cryptic: float
    delta_e_escort: float
    K_eff: float
    K_eff_ci_low: float
    K_eff_ci_high: float
    rho_perp: float
    r_emerg: float
    exteriority_tumor_only: float
    exteriority_with_escort: float
    gap_tumor_only: float
    gap_with_escort: float
    iterations_tumor_only: int
    iterations_with_escort: int
    theta: list[float]
    residual: list[float]


def module_indicator_subspace(gene_names: list[str], modules: dict[str, list[str]]) -> np.ndarray:
    """Orthonormal basis (G x rank) for curated module-indicator gene subspace."""
    G = len(gene_names)
    idx = {str(g): i for i, g in enumerate(gene_names)}
    cols = []
    for mod in sorted(modules):
        v = np.zeros(G, dtype=np.float64)
        present = [idx[g] for g in modules[mod] if g in idx]
        if present:
            v[present] = 1.0
            v /= math.sqrt(len(present))
            cols.append(v)
    if not cols:
        return np.empty((G, 0), dtype=np.float64)
    M = np.column_stack(cols)
    Q, _ = np.linalg.qr(M)
    return Q


def gene_indicator_subspace(gene_names: list[str], genes: list[str]) -> np.ndarray:
    """Orthonormal gene-indicator basis (G x #matched genes) for a gene set.

    Each matched gene contributes one unit indicator column, so projecting a
    residual orthogonal to this basis is exactly removing the residual
    coordinates on those genes (not collapsing them to a module average).
    """
    G = len(gene_names)
    idx = {str(g): i for i, g in enumerate(gene_names)}
    matched = [str(g) for g in genes if str(g) in idx]
    if not matched:
        return np.empty((G, 0), dtype=np.float64)
    Q = np.zeros((G, len(matched)), dtype=np.float64)
    for j, g in enumerate(matched):
        Q[idx[g], j] = 1.0
    return Q


def orthogonal_rho_perp(residual: np.ndarray, subspace_basis: np.ndarray) -> float:
    """Fraction of residual squared norm orthogonal to curated subspace."""
    r = np.asarray(residual, dtype=np.float64)
    denom = float(r @ r)
    if denom <= 0 or subspace_basis.size == 0:
        return 1.0 if denom > 0 else 0.0
    proj = subspace_basis @ (subspace_basis.T @ r)
    orth = r - proj
    return float(max(0.0, min(1.0, (orth @ orth) / denom)))


def residual_emergence_metrics(
    residual: np.ndarray,
    gene_names: list[str],
    modules: dict[str, list[str]],
    library_size: float,
    dissociation_genes: list[str] | None = None,
    rho_basis: str = "u_dissoc",
) -> dict:
    """Separate rho_perp, L2 residual norm, and per-module residual projections.

    By default ``rho_perp`` is orthogonal to the disjoint curated
    dissociation-stress gene subspace ``U_dissoc`` (one indicator dimension
    per matched gene).  The four biological module projections are reported
    separately and are never projected out inside ``rho_perp``.  Passing
    ``rho_basis="modules"`` is a legacy synthetic-comparator option only.
    """
    r = np.asarray(residual, dtype=np.float64)
    idx = {str(g): i for i, g in enumerate(gene_names)}
    requested = list(DISSOCIATION_STRESS_GENES if dissociation_genes is None else dissociation_genes)
    if rho_basis == "modules":
        basis = module_indicator_subspace(gene_names, modules)
        basis_genes = sorted({
            g for mod in modules for g in modules[mod] if g in idx
        })
        basis_label = "legacy_module_indicator_subspace"
    elif rho_basis == "u_dissoc":
        basis = gene_indicator_subspace(gene_names, requested)
        basis_genes = [g for g in requested if g in idx]
        basis_label = "u_dissoc_gene_indicator_subspace"
    else:
        raise ValueError(f"unknown rho_basis: {rho_basis}")
    rho_perp = orthogonal_rho_perp(r, basis)
    norm2 = float(r @ r)
    l2 = math.sqrt(max(norm2, 0.0))
    out: dict = {
        "rho_perp": float(rho_perp),
        "r_emerg": float(l2 / math.sqrt(max(float(library_size), 1.0))),
        "r_emerg_l2_norm": float(l2),
        "r_emerg_l2_norm_sq": float(norm2),
        "dissociation_subspace_rank": int(basis.shape[1]),
        "dissociation_subspace_genes": sorted(basis_genes),
        "dissociation_subspace_basis": basis_label,
        "dissociation_subspace_projection_frac": float(1.0 - rho_perp),
    }
    for mod in sorted(modules):
        v = np.zeros(len(gene_names), dtype=np.float64)
        present = [idx[g] for g in modules[mod] if g in idx]
        if present:
            v[present] = 1.0
            v /= math.sqrt(len(present))
        proj = float(r @ v) if present else 0.0
        out[f"module_projection_{mod}"] = proj
        out[f"module_projection_frac_{mod}"] = (
            float((proj * proj) / norm2) if norm2 > 0 and present else 0.0
        )
    return out


def module_logo_sensitivity(
    residual: np.ndarray,
    gene_names: list[str],
    modules: dict[str, list[str]],
) -> list[dict]:
    """Leave-one-gene-out sensitivity of each curated module projection fraction."""
    r = np.asarray(residual, dtype=np.float64)
    idx = {str(g): i for i, g in enumerate(gene_names)}
    norm2 = float(r @ r)
    rows = []
    for mod in sorted(modules):
        present = [g for g in modules[mod] if g in idx]
        if not present:
            continue
        contribs = []
        for g in present:
            v = np.zeros(len(gene_names), dtype=np.float64)
            v[[idx[x] for x in present if x != g]] = 1.0
            n = float(v.sum())
            proj = float(r @ v) / math.sqrt(n) if n > 0 else 0.0
            contribs.append((g, float(proj * proj / norm2) if norm2 > 0 else 0.0))
        vals = [c[1] for c in contribs]
        top_gene, top_val = sorted(contribs, key=lambda x: -abs(x[1]))[0]
        full_v = np.zeros(len(gene_names), dtype=np.float64)
        full_v[[idx[x] for x in present]] = 1.0 / math.sqrt(len(present))
        full_proj = float(r @ full_v)
        rows.append({
            "module": mod,
            "n_genes_present": len(present),
            "module_projection": full_proj,
            "module_projection_frac": float(full_proj * full_proj / norm2) if norm2 > 0 else 0.0,
            "logo_min_projection_frac": float(min(vals)),
            "logo_max_projection_frac": float(max(vals)),
            "logo_range_projection_frac": float(max(vals) - min(vals)),
            "logo_sd_projection_frac": float(np.std(vals, ddof=1)) if len(vals) > 1 else 0.0,
            "logo_top_gene": top_gene,
            "logo_top_gene_frac_after_removal": float(top_val),
        })
    return rows


def tripartite_decomposition(
    y: np.ndarray,
    Ptilde: np.ndarray,
    E: np.ndarray,
    dissociation_direction: np.ndarray | None = None,
    B_ent: int = 200,
    seed: int = 20261219,
    tol: float = 1e-8,
    max_iter: int = 5000,
    gene_names: list[str] | None = None,
    modules: dict[str, list[str]] | None = None,
) -> TripartiteResult:
    """Tripartite barycentric decomposition with vertex bootstrap CI.

    When ``gene_names`` and ``modules`` are supplied, ``rho_perp`` is the
    fraction of the deviance residual squared norm orthogonal to the curated
    dissociation-stress gene subspace U_dissoc; the four biological module
    projections remain separate and are never projected out inside rho_perp.
    ``r_emerg`` is a separate scale-normalised L2 residual norm, never an
    alias of ``rho_perp``.
    """
    y = np.asarray(y, dtype=np.float64)
    P = np.asarray(Ptilde, dtype=np.float64)
    E = np.asarray(E, dtype=np.float64)
    if P.shape[0] != y.shape[0] or E.shape[0] != y.shape[0]:
        raise ValueError("gene dimension mismatch")
    N = P.shape[1]
    A1 = np.hstack([P, E]) if E.size else P
    theta1, ext1, gap1, it1 = project_poisson_kl(y, A1, tol=tol, max_iter=max_iter)
    theta0, ext0, gap0, it0 = project_poisson_kl(y, P, tol=tol, max_iter=max_iter)
    eps = float(theta1[N:].sum()) if E.size else 0.0
    K, w = tumor_mixing_entropy(theta1[:N])
    # Vertex bootstrap: resample tumor vertices with replacement.
    rng = np.random.default_rng(seed)
    Ks = []
    if N > 0 and B_ent > 0:
        for _ in range(B_ent):
            idx = rng.integers(0, N, size=N)
            A_b = np.hstack([P[:, idx], E]) if E.size else P[:, idx]
            th_b, _, _, _ = project_poisson_kl(y, A_b, tol=tol, max_iter=max_iter)
            K_b, _ = tumor_mixing_entropy(th_b[:N])
            Ks.append(K_b)
    if Ks:
        lo, hi = np.percentile(Ks, [2.5, 97.5])
    else:
        lo = hi = K
    L = float(y.sum())
    mu = np.maximum(L * (A1 @ theta1), 1e-300)
    residual = np.zeros_like(y)
    pos = y > 0
    residual[pos] = np.sign(y[pos] - mu[pos]) * np.sqrt(
        np.maximum(2.0 * (y[pos] * np.log(y[pos] / mu[pos]) - (y[pos] - mu[pos])), 0.0)
    )
    if gene_names is not None and modules is not None:
        rho = float(residual_emergence_metrics(residual, gene_names, modules, L)["rho_perp"])
    else:
        if dissociation_direction is None:
            d = np.zeros_like(y)
            d[: min(len(d), len(DISSOCIATION_MODULE))] = 1.0
        else:
            d = np.asarray(dissociation_direction, dtype=np.float64)
        denom = float(residual @ residual)
        dnorm = float(d @ d)
        rho = 0.0
        if denom > 0 and dnorm > 0:
            beta = float(residual @ d) / dnorm
            orth = residual - beta * d
            rho = float(orth @ orth) / denom
    r_emerg = float(math.sqrt(float(residual @ residual)) / math.sqrt(max(L, 1.0)))
    return TripartiteResult(
        epsilon_cryptic=eps,
        delta_e_escort=float(ext0 - ext1),
        K_eff=K,
        K_eff_ci_low=float(lo),
        K_eff_ci_high=float(hi),
        rho_perp=float(rho),
        r_emerg=float(r_emerg),
        exteriority_tumor_only=float(ext0),
        exteriority_with_escort=float(ext1),
        gap_tumor_only=float(gap0),
        gap_with_escort=float(gap1),
        iterations_tumor_only=int(it0),
        iterations_with_escort=int(it1),
        theta=theta1.tolist(),
        residual=residual.tolist(),
    )


@dataclass
class NullCalibration:
    mean_delta_e: float
    sd_delta_e: float
    se_delta_e: float
    z_cal: float
    z_cal_se: float
    n_valid: int
    n_requested: int
    retention_mean: float
    min_keep_frac: float
    deltas: list[float]


def leave_k_out_calibration(
    y: np.ndarray,
    X_pool: np.ndarray,
    k_ref: int,
    E: np.ndarray,
    B: int = 200,
    min_keep_frac: float = 0.25,
    alpha0: float = 1.0,
    eta: float = 1e-3,
    seed: int = 20261219,
    tol: float = 1e-8,
    max_iter: int = 5000,
) -> NullCalibration:
    """Vertex-count-matched, depth-matched leave-k-out null calibration."""
    y = np.asarray(y, dtype=np.float64)
    X = np.asarray(X_pool, dtype=np.float64)
    N = X.shape[0]
    if N < k_ref + 5:
        raise ValueError(f"fail closed: N={N} < k_ref+5={k_ref + 5}")
    rng = np.random.default_rng(seed)
    deltas: list[float] = []
    retentions: list[float] = []
    for _ in range(B):
        held = rng.choice(N, size=k_ref, replace=False)
        mask = np.ones(N, dtype=bool)
        mask[held] = False
        Xr = X[mask]
        y_raw = X[held].sum(axis=0)
        Ly = float(y.sum())
        Lr = float(y_raw.sum())
        if Ly <= 0 or Lr <= 0:
            continue
        target = int(min(Ly, Lr))
        frac = target / max(Ly, Lr)
        if frac < min_keep_frac:
            continue
        y_ds = multivariate_hypergeom_downsample(y, target, rng)
        yr_ds = multivariate_hypergeom_downsample(y_raw, target, rng)
        P = zero_safe_dirichlet_smoothing(Xr, alpha0=alpha0, eta=eta)
        A = np.hstack([P, E]) if E.size else P
        _, e_obs, _, _ = project_poisson_kl(y_ds, A, tol=tol, max_iter=max_iter)
        _, e_null, _, _ = project_poisson_kl(yr_ds, A, tol=tol, max_iter=max_iter)
        deltas.append(float(e_obs - e_null))
        retentions.append(float(frac))
    if len(deltas) < 2:
        raise ValueError("fail closed: fewer than 2 valid leave-k-out calibrations")
    arr = np.asarray(deltas, dtype=np.float64)
    mean = float(arr.mean())
    sd = float(arr.std(ddof=1))
    se = sd / math.sqrt(len(arr))
    z = float(mean / sd) if sd > 0 else float("inf")
    z_se = float(mean / se) if se > 0 else float("inf")
    return NullCalibration(
        mean_delta_e=mean,
        sd_delta_e=sd,
        se_delta_e=se,
        z_cal=z,
        z_cal_se=z_se,
        n_valid=len(deltas),
        n_requested=B,
        retention_mean=float(np.mean(retentions)),
        min_keep_frac=min_keep_frac,
        deltas=deltas,
    )


def dissoc_cgf(p: np.ndarray, delta: np.ndarray) -> dict:
    """Exact CGF floor and small-delta variance approximation."""
    p = normalize(p)
    d = np.asarray(delta, dtype=np.float64)
    d = np.clip(d, -50.0, 50.0)
    Z = float(np.sum(p * np.exp(d)))
    mean = float(np.sum(p * d))
    exact = float(np.log(Z) - mean)
    var = float(np.sum(p * (d - mean) ** 2))
    return {
        "cgf_exact": exact,
        "half_var_approx": 0.5 * var,
        "weighted_mean_delta": mean,
        "weighted_var_delta": var,
    }


def kish_effective_sample_size(m: Iterable[float]) -> float:
    arr = np.asarray(list(m), dtype=np.float64)
    if arr.sum() <= 0:
        return 0.0
    return float(arr.sum() ** 2 / np.sum(arr ** 2))


def estimate_min_patients(
    delta_eff: float,
    se_patient: float,
    alpha: float = 0.05,
    power: float = 0.80,
) -> int:
    """Two-sided alpha, two-sided power normal approximation; INF if infeasible."""
    if delta_eff <= 0 or se_patient <= 0:
        return 10**9
    z_alpha = 1.959963984540054
    z_power = 0.8416212335729143
    n = ((z_alpha + z_power) * se_patient / delta_eff) ** 2
    return int(max(2, math.ceil(n)))


def canonical_delta(p: np.ndarray, sigma_delta: float, seed: int = 12345) -> np.ndarray:
    """Deterministic centered gene-shift vector with p-weighted variance sigma_delta^2."""
    p = normalize(p)
    G = len(p)
    if sigma_delta <= 0:
        return np.zeros(G, dtype=np.float64)
    rng = np.random.default_rng(seed)
    z = rng.normal(size=G)
    z = z - float(np.sum(p * z))
    var = float(np.sum(p * z * z))
    if var <= 0:
        return np.zeros(G, dtype=np.float64)
    return z * (sigma_delta / math.sqrt(var))


def analytic_power(
    delta_eff: float,
    se_mean: float,
    alpha: float = 0.05,
) -> float:
    """Two-sided normal-approximation power at level alpha."""
    if se_mean <= 0:
        return 0.0
    z_alpha = 1.959963984540054 if alpha == 0.05 else float(
        -math.sqrt(2.0) * _erfinv(alpha - 1.0)
    )
    z_eff = delta_eff / se_mean
    cdf = lambda x: 0.5 * (1.0 + math.erf(x / math.sqrt(2.0)))
    return float(cdf(z_eff - z_alpha) + cdf(-z_eff - z_alpha))


def _erfinv(x: float) -> float:
    # Newton refinement on math.erf for the odd alpha fallback only.
    lo, hi = -6.0, 6.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if math.erf(mid) < x:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def classify_phase(
    delta_bio: float,
    sigma_delta: float,
    p: np.ndarray,
    P: int,
    L: float,
    k: int,
    beta: float,
    epsilon_unmod: float = 0.0,
    tau_bio: float = 0.05,
    sigma_delta_gene: np.ndarray | None = None,
) -> dict:
    """Analytical three-phase identifiability classifier.

    Model (documented in WP-V2-2 methods JSON):
    - p: p-weighted gene expression profile over the 40-gene panel.
    - delta_g: centered dissociation shift with p-weighted variance sigma_delta^2.
    - CGF bias floor: b = log E_p[e^delta] - E_p[delta] (systematic; does not
      shrink with patient count P or depth L).
    - Effective per-patient depth under sublinear recovery beta:
      L_eff = L * k^beta, retention = k^(beta - 1) relative to k*L.
    - Sampling SE per patient: s_L = sqrt((G-1)/L_eff).
    - Unmodelled escort inflates sampling variance by 1/(1 - epsilon_unmod);
      between-patient biological heterogeneity tau_bio adds in quadrature.
    - Per-patient SE: s_pat = sqrt(s_L^2/(1-eps) + tau_bio^2); mean SE = s_pat/sqrt(P).
    - Effective biological signal after bias: d_eff = delta_bio - b.

    Phases:
    - PHASE_I_BIAS_WALL: delta_bio <= b (bias floor dominates the biological signal).
    - PHASE_II_STAT_OR_ATTRITION: d_eff > 0 but P < p_min or retention < 0.50.
    - PHASE_III_IDENTIFIABLE: d_eff > 0, P >= p_min and retention >= 0.50.
    """
    p = normalize(p)
    G = len(p)
    if sigma_delta_gene is None:
        delta = canonical_delta(p, sigma_delta)
    else:
        delta = np.asarray(sigma_delta_gene, dtype=np.float64)
    cgf = dissoc_cgf(p, delta)
    bias = float(cgf["cgf_exact"])
    L_eff = float(L) * (float(k) ** float(beta))
    retention = float(k) ** (float(beta) - 1.0)
    se_sampling = math.sqrt(max(G - 1.0, 0.0) / max(L_eff, 1e-12))
    se_patient = math.sqrt(
        (se_sampling ** 2) / max(1.0 - float(epsilon_unmod), 1e-9)
        + float(tau_bio) ** 2
    )
    se_mean = se_patient / math.sqrt(max(int(P), 1))
    d_eff = float(delta_bio) - bias
    feasible = bool(d_eff > 0)
    p_min = estimate_min_patients(d_eff, se_patient) if feasible else 10**9
    power = analytic_power(d_eff, se_mean)
    if not feasible:
        phase = "PHASE_I_BIAS_WALL"
    elif int(P) < p_min or retention < 0.50:
        phase = "PHASE_II_STAT_OR_ATTRITION"
    else:
        phase = "PHASE_III_IDENTIFIABLE"
    return {
        "phase": phase,
        "bias_cgf": bias,
        "bias_half_var": float(cgf["half_var_approx"]),
        "d_eff": float(d_eff),
        "se_sampling": float(se_sampling),
        "se_patient": float(se_patient),
        "se_mean": float(se_mean),
        "p_min": int(p_min),
        "p_min_feasible": feasible,
        "power_analytic": float(power),
        "retention": float(retention),
        "L_eff": float(L_eff),
        "delta_bio": float(delta_bio),
        "sigma_delta": float(sigma_delta),
    }


# ----------------------------- unit tests -----------------------------

def _assert(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def run_unit_tests(outdir: Path, seed: int = 20261219) -> dict:
    rng = np.random.default_rng(seed)
    outdir.mkdir(parents=True, exist_ok=True)
    results = {}

    # U1 simplex sum and non-negativity.
    X = rng.integers(0, 50, size=(12, 30))
    P = zero_safe_dirichlet_smoothing(X, alpha0=1.0)
    results["U1_simplex_sum_one"] = {
        "pass": bool(np.allclose(P.sum(axis=0), 1.0, atol=1e-12) and (P >= 0).all()),
        "max_abs_col_sum_error": float(np.max(np.abs(P.sum(axis=0) - 1.0))),
        "min_value": float(P.min()),
    }

    # U2 certified KKT gap.
    gaps = []
    for _ in range(20):
        X = rng.integers(0, 100, size=(8, 25))
        P = zero_safe_dirichlet_smoothing(X)
        y = rng.integers(0, 200, size=25)
        _, _, gap, _ = project_poisson_kl(y, P)
        gaps.append(abs(gap))
    results["U2_kkt_gap"] = {
        "pass": bool(max(gaps) <= 1e-8),
        "max_abs_gap": float(max(gaps)),
        "n_projections": len(gaps),
    }

    # U3 Theorem 1 invariance: exact zero population exteriority, arbitrary k,
    # unequal m_j, and global sublinear scaling c(k)=k^0.5.
    p = normalize(rng.random(30) + 0.01)
    inv = {}
    for k in [2, 5, 10]:
        Ls = rng.integers(500, 5000, size=k)
        X = np.vstack([rng.multinomial(int(L), p) for L in Ls]).astype(np.float64)
        A = (X / X.sum(axis=1, keepdims=True)).T
        y = X.sum(axis=0)
        _, e0, gap0, _ = project_poisson_kl(y, A)
        c = math.sqrt(k)
        _, e1, gap1, _ = project_poisson_kl(y * c, A)
        inv[k] = {"ext_unscaled": e0, "ext_scaled": e1, "gap_unscaled": abs(gap0), "gap_scaled": abs(gap1)}
    results["U3_theorem1_invariance"] = {
        "pass": bool(all(v["ext_unscaled"] < 1e-10 and v["ext_scaled"] < 1e-10 for v in inv.values())),
        "by_k": inv,
    }

    # U4 uniform delta invariance.
    delta = np.full(30, 0.7)
    cgf = dissoc_cgf(p, delta)
    results["U4_uniform_delta"] = {
        "pass": bool(abs(cgf["cgf_exact"]) < 1e-12),
        "cgf_exact": cgf["cgf_exact"],
        "half_var": cgf["half_var_approx"],
    }

    # U5 Theorem 2 CGF dissociation identity.
    # Unbiased y=L*p projected onto tilted vertex q ∝ p exp(delta) has
    # exteriority KL(p||q) = log E_p[e^delta] - E_p[delta].
    u5 = {}
    for sigma in [0.05, 0.15, 0.30]:
        delta = rng.normal(0.0, sigma, size=30)
        delta -= np.sum(p * delta)
        q = normalize(p * np.exp(np.clip(delta, -50, 50)))
        y = 100000.0 * p
        _, emp, _, _ = project_poisson_kl(y, q[:, None])
        cgf = dissoc_cgf(p, delta)
        u5[str(sigma)] = {
            "empirical": emp,
            "cgf_exact": cgf["cgf_exact"],
            "half_var": cgf["half_var_approx"],
            "abs_error_exact": abs(emp - cgf["cgf_exact"]),
            "abs_error_half_var": abs(emp - cgf["half_var_approx"]),
        }
    results["U5_theorem2_cgf"] = {
        "pass": bool(all(v["abs_error_exact"] < 1e-6 for v in u5.values())
                    and u5["0.05"]["abs_error_half_var"] < 1e-4),
        "by_sigma": u5,
    }

    # U6 escort recovery.
    G = 30
    p_t = normalize(rng.random(G) + 0.01)
    E = np.column_stack([normalize(rng.random(G) + 0.01) for _ in range(4)])
    u6 = {}
    for eps in [0.0, 0.10, 0.25]:
        w = normalize(np.array([0.3, 0.2, 0.25, 0.25]))
        q = (1 - eps) * p_t + eps * (E @ w)
        y = 50000.0 * q
        res = tripartite_decomposition(y, p_t[:, None], E, B_ent=0)
        u6[str(eps)] = {
            "epsilon_hat": res.epsilon_cryptic,
            "abs_error": abs(res.epsilon_cryptic - eps),
            "delta_e_escort": res.delta_e_escort,
        }
    results["U6_escort_recovery"] = {
        "pass": bool(all(v["abs_error"] <= 0.03 for v in u6.values())
                    and all(u6[str(e)]["delta_e_escort"] >= 0 for e in [0.10, 0.25])),
        "by_epsilon": u6,
    }

    # U7 K_eff recovery.
    p1 = normalize(rng.random(G) + 0.01)
    p2 = normalize(rng.random(G) + 0.01)
    p3 = normalize(rng.random(G) + 0.01)
    A3 = np.column_stack([p1, p2, p3])
    y_single = 30000.0 * p1
    res_single = tripartite_decomposition(y_single, p1[:, None], np.empty((G, 0)), B_ent=0)
    y_mix = 30000.0 * (A3 @ np.array([1 / 3, 1 / 3, 1 / 3]))
    res_mix = tripartite_decomposition(y_mix, A3, np.empty((G, 0)), B_ent=0)
    results["U7_keff_recovery"] = {
        "pass": bool(abs(res_single.K_eff - 1.0) < 1e-6 and abs(res_mix.K_eff - 3.0) < 1e-3),
        "single_K": res_single.K_eff,
        "mix3_K": res_mix.K_eff,
    }

    # U8 vertex-matched leave-k-out null calibration.
    p = normalize(rng.random(30) + 0.01)
    N = 30
    k_ref = 3
    X_pool = np.vstack([rng.multinomial(4000, p) for _ in range(N)]).astype(np.float64)
    y = X_pool[:k_ref].sum(axis=0)
    E = np.column_stack([normalize(rng.random(30) + 0.01) for _ in range(3)])
    cal = leave_k_out_calibration(y, X_pool[k_ref:], k_ref, E, B=200, seed=seed)
    results["U8_null_calibration"] = {
        "pass": bool(abs(cal.z_cal) <= 3.5),
        "mean_delta_e": cal.mean_delta_e,
        "sd_delta_e": cal.sd_delta_e,
        "se_delta_e": cal.se_delta_e,
        "z_cal": cal.z_cal,
        "z_cal_se": cal.z_cal_se,
        "n_valid": cal.n_valid,
        "retention_mean": cal.retention_mean,
    }

    overall = all(v["pass"] for v in results.values())
    report = {
        "utc": utc_now(),
        "engine": "python_fallback",
        "seed": seed,
        "overall_status": "PASS" if overall else "FAIL",
        "tests": results,
        "n_pass": sum(1 for v in results.values() if v["pass"]),
        "n_total": len(results),
    }
    (outdir / "parity_and_unit_report.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    return report


def cli_unit_test(args: argparse.Namespace) -> int:
    rep = run_unit_tests(Path(args.outdir), seed=args.seed)
    print(json.dumps({"overall_status": rep["overall_status"], "n_pass": rep["n_pass"], "n_total": rep["n_total"]}))
    return 0 if rep["overall_status"] == "PASS" else 1


def cli_project(args: argparse.Namespace) -> int:
    z = np.load(args.input, allow_pickle=True)
    y = np.asarray(z["y"], dtype=np.float64)
    A = np.asarray(z["A"], dtype=np.float64)
    theta, ext, gap, it = project_poisson_kl(y, A, tol=args.tol, max_iter=args.max_iter)
    out = {"theta": theta.tolist(), "exteriority": ext, "certified_gap": gap, "iterations": it}
    Path(args.output).write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(json.dumps({k: out[k] for k in ["exteriority", "certified_gap", "iterations"]}))
    return 0


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description="Celluquence v2 Python fallback engine")
    sub = p.add_subparsers(dest="cmd", required=True)
    u = sub.add_parser("unit-test")
    u.add_argument("--outdir", default=str(OUT))
    u.add_argument("--seed", type=int, default=20261219)
    u.set_defaults(func=cli_unit_test)
    pr = sub.add_parser("project")
    pr.add_argument("--input", required=True)
    pr.add_argument("--output", required=True)
    pr.add_argument("--tol", type=float, default=1e-8)
    pr.add_argument("--max-iter", type=int, default=5000)
    pr.set_defaults(func=cli_project)
    for name in ["phase-diagram", "inference-bench", "comparator-bench"]:
        s = sub.add_parser(name)
        s.add_argument("--outdir", default=str(OUT))
        s.add_argument("--smoke", action="store_true")
        s.set_defaults(func=lambda a: (_ for _ in ()).throw(SystemExit(
            f"{name} is implemented by the dedicated WP runner; use scripts/celluquence_v2/py_bridge/run_wp_v2_2.py etc.")))
    return p


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    return int(args.func(args))


if __name__ == "__main__":
    raise SystemExit(main())
