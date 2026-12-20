#!/usr/bin/env python3
"""WP-V2-3: six-method comparator across five stress axes.

Simulation-only methods/calibrations (no biological validation claim):
  M1_unsmoothed_poisson_kl       raw vertex profiles + Poisson-KL projection
  M2_dirichlet_poisson_kl        Dirichlet-shrunk vertices + Poisson-KL (v2 proposed)
  M3_l2_simplex_projection       Dirichlet-shrunk vertices + Euclidean simplex projection
  M4_two_component_no_escort     Dirichlet-shrunk tumor vertices only (no escort basis)
  M5_pseudocount_poisson_kl      fixed +1 pseudocount vertex smoothing + Poisson-KL
  M6_null_calibrated_eps         M2 with leave-k-out vertex/depth-matched null epsilon calibration
"""
from __future__ import annotations

import csv
import hashlib
import json
import math
import shutil
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import fallback_engine as eng  # noqa: E402
import literature_comparator as litcmp  # noqa: E402
import wp_state  # noqa: E402

OUT = ROOT / "results" / "reproduced" / "pipeline"
CKPT = OUT / "checkpoints"
CKPT_FILE = CKPT / "wp_v2_3_comparator_checkpoint.jsonl"
COUNTS_NPZ = ROOT / "data/external_cohorts/GSE111065_raw/derived/GSE111065_counts_and_logcpm.npz"
PANEL_CSV = ROOT / "results" / "tables" / "SUPPLEMENTARY_TABLE_40_GENE_PANEL.csv"

B_REPS = 30
B_NULL = 60
K_REF = 4
N_VERTICES = 12
N_TRUE_TUMOR_VERTICES = 3
EPS_TRUE = 0.15
K_TRUE = 3.0
GENES = 40

METHODS = [
    "M1_unsmoothed_poisson_kl",
    "M2_dirichlet_poisson_kl",
    "M3_l2_simplex_projection",
    "M4_two_component_no_escort",
    "M5_pseudocount_poisson_kl",
    "M6_null_calibrated_eps",
]

METHOD_META = {
    "M1_unsmoothed_poisson_kl": {"smoothing": "none", "projection": "poisson_kl", "escort": True, "null_calibrated": False},
    "M2_dirichlet_poisson_kl": {"smoothing": "dirichlet_alpha1_eta1e-3", "projection": "poisson_kl", "escort": True, "null_calibrated": False},
    "M3_l2_simplex_projection": {"smoothing": "dirichlet_alpha1_eta1e-3", "projection": "l2_simplex_slsqp", "escort": True, "null_calibrated": False},
    "M4_two_component_no_escort": {"smoothing": "dirichlet_alpha1_eta1e-3", "projection": "poisson_kl", "escort": False, "null_calibrated": False},
    "M5_pseudocount_poisson_kl": {"smoothing": "uniform_pseudocount_1", "projection": "poisson_kl", "escort": True, "null_calibrated": False},
    "M6_null_calibrated_eps": {"smoothing": "dirichlet_alpha1_eta1e-3", "projection": "poisson_kl", "escort": True, "null_calibrated": True},
}


def utc_now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def load_panel_profile() -> np.ndarray:
    panel = [r["gene_symbol"] for r in csv.DictReader(PANEL_CSV.open(newline="", encoding="utf-8"))]
    z = np.load(COUNTS_NPZ, allow_pickle=True)
    genes = [str(g) for g in z["genes"].tolist()]
    idx_map = {g: i for i, g in enumerate(genes)}
    counts = np.asarray(z["counts"], dtype=np.float64)
    sub = counts[:, [idx_map[g] for g in panel]]
    cp10k = sub / counts.sum(axis=1)[:, None] * 1e4
    prof = cp10k.mean(axis=0)
    return prof / prof.sum()


BASE_PROFILE = load_panel_profile()
PANEL_ROWS = list(csv.DictReader(PANEL_CSV.open(newline="", encoding="utf-8")))
BLOCK_MAP = {"adhesion_desmosome": 0, "stemness": 1, "hypoxia": 2, "epithelial": 3}
GENE_BLOCK = np.array([BLOCK_MAP[r["category"]] for r in PANEL_ROWS], dtype=int)


def stable_seed(*parts) -> int:
    return int(hashlib.sha256("|".join(str(x) for x in parts).encode()).hexdigest()[:8], 16)


def scenario_key(s: dict) -> str:
    return json.dumps({k: s[k] for k in sorted(s) if k not in {"scenario_id", "stress_axis", "axis_level", "is_baseline"}}, sort_keys=True)


def build_scenario_list() -> list[dict]:
    baseline = {"depth_L_eff": 32000.0, "k": 4, "beta": 0.5, "sigma_dissoc": 0.15,
                "epsilon_unmod": 0.0, "dropout_fraction": 0.0}
    axes = {
        "A1_depth": ("depth_L_eff", [2000.0, 8000.0, 32000.0, 128000.0]),
        "A2_cluster_size_k": ("k", [2, 4, 8, 16]),
        "A3_dissociation_sigma": ("sigma_dissoc", [0.05, 0.15, 0.30, 0.50]),
        "A4_unmodelled_escort": ("epsilon_unmod", [0.0, 0.05, 0.15, 0.30]),
        "A5_gene_dropout": ("dropout_fraction", [0.0, 0.2, 0.4, 0.6]),
    }
    cats = []
    scenarios = []
    sid = 0
    seen = {}
    for axis, (param, levels) in axes.items():
        for level in levels:
            cfg = dict(baseline)
            cfg[param] = level
            if axis == "A2_cluster_size_k":
                # per-cell depth L0=16000 with sublinear recovery beta=0.5
                cfg["depth_L_eff"] = 16000.0 * (float(level) ** 0.5)
            key = scenario_key(cfg)
            if key not in seen:
                sid += 1
                seen[key] = sid
                sc = dict(cfg)
                sc["scenario_id"] = sid
                sc["baseline_cfg_key"] = key
                scenarios.append(sc)
            cats.append({
                "stress_axis": axis, "axis_level": level,
                "scenario_id": seen[key], "is_baseline": key == scenario_key(baseline),
            })
    return scenarios, cats


def profile_bases(p: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Separate tumor (adhesion/stemness) and escort (hypoxia/epithelial) bases.

    This block separation makes the synthetic escort compartment structurally
    identifiable rather than nearly collinear with the tumor vertex cone.
    """
    w_t = np.where(np.isin(GENE_BLOCK, [2, 3]), 0.02, 1.0)
    q_t = p * w_t
    q_t = q_t / q_t.sum()
    w_e = np.where(np.isin(GENE_BLOCK, [0, 1]), 0.02, 1.0)
    q_e = p * w_e
    q_e = q_e / q_e.sum()
    return q_t, q_e


def make_profiles(q_t: np.ndarray, q_e: np.ndarray, rng: np.random.Generator,
                  n_vertices: int, n_escort: int, n_unmod: int,
                  scale_vertex: float = 0.45, scale_escort: float = 0.8):
    G = len(q_t)

    def make(base, n, scale):
        logb = np.log(np.maximum(base, 1e-300))
        nz = base > 0
        cols = []
        for _ in range(n):
            z = rng.normal(0.0, scale, size=G)
            z[~nz] = 0.0
            v = np.exp(logb + z)
            v[~nz] = 0.0
            v /= v.sum()
            cols.append(v)
        return np.column_stack(cols)

    P = make(q_t, n_vertices, scale_vertex)
    E = make(q_e, n_escort, scale_escort)
    U = make(q_e, n_unmod, scale_escort * 1.1)
    return P, E, U


def project_l2_simplex(y: np.ndarray, A: np.ndarray) -> tuple[np.ndarray, bool, int]:
    y = np.asarray(y, dtype=np.float64)
    A = np.asarray(A, dtype=np.float64)
    A = A / A.sum(axis=0, keepdims=True)
    p = y / y.sum()
    C = A.shape[1]
    x0 = np.full(C, 1.0 / C)

    def obj(t):
        r = A @ t - p
        return 0.5 * float(r @ r)

    def jac(t):
        return A.T @ (A @ t - p)

    res = minimize(
        obj, x0, jac=jac, method="SLSQP", bounds=[(0.0, 1.0)] * C,
        constraints=[{"type": "eq", "fun": lambda t: float(np.sum(t) - 1.0), "jac": lambda t: np.ones(C)}],
        options={"ftol": 1e-12, "maxiter": 250, "disp": False},
    )
    theta = np.clip(res.x, 0.0, None)
    s = theta.sum()
    if s <= 0:
        theta = x0
    else:
        theta = theta / s
    ok = bool(res.success or np.all(np.isfinite(theta)))
    return theta, ok, int(res.nit)


def residual_rho_perp(y: np.ndarray, A: np.ndarray, theta: np.ndarray, direction: np.ndarray) -> float:
    y = np.asarray(y, dtype=np.float64)
    L = float(y.sum())
    mu = np.maximum(L * (A @ theta), 1e-300)
    pos = y > 0
    res = np.zeros_like(y)
    res[pos] = np.sign(y[pos] - mu[pos]) * np.sqrt(
        np.maximum(2.0 * (y[pos] * np.log(y[pos] / mu[pos]) - (y[pos] - mu[pos])), 0.0)
    )
    denom = float(res @ res)
    d = np.asarray(direction, dtype=np.float64)
    dn = float(d @ d)
    if denom <= 0 or dn <= 0:
        return 0.0
    beta = float(res @ d) / dn
    orth = res - beta * d
    return float(orth @ orth) / denom


def simulate_dataset(cfg: dict, p: np.ndarray, rng: np.random.Generator, P_fixed: np.ndarray, E_fixed: np.ndarray,
                     U_fixed: np.ndarray, delta_tilt: np.ndarray, L_eff: float):
    G = len(p)
    N = P_fixed.shape[1]
    # Pool of cluster-level vertex counts (one multinomial sample per vertex).
    L_pool = max(200.0, L_eff / 4.0)
    pool_probs = P_fixed.T
    X_pool = rng.multinomial(int(round(L_pool)), pool_probs).astype(np.int64)
    # True observed profile: 3 true tumor vertices (uniform), known escort basis
    theta_true = np.zeros(N)
    theta_true[:N_TRUE_TUMOR_VERTICES] = 1.0 / N_TRUE_TUMOR_VERTICES
    eps_unmod = float(cfg["epsilon_unmod"])
    p_tumor = P_fixed @ theta_true
    p_esc = E_fixed.mean(axis=1)
    p_unmod = U_fixed.mean(axis=1)
    q_bio = (1.0 - EPS_TRUE - eps_unmod) * p_tumor + EPS_TRUE * p_esc + eps_unmod * p_unmod
    q_bio /= q_bio.sum()
    q_obs = q_bio * np.exp(delta_tilt)
    q_obs /= q_obs.sum()
    y = rng.multinomial(int(round(L_eff)), q_obs).astype(np.int64)
    return X_pool, y, q_obs


def fit_methods(X_pool: np.ndarray, y: np.ndarray, E: np.ndarray, p: np.ndarray,
                delta_tilt: np.ndarray, L_eff: float, rng: np.random.Generator,
                b_null: int = B_NULL) -> tuple[dict, dict]:
    N = X_pool.shape[0]
    G = X_pool.shape[1]
    L = float(y.sum())
    out = {}
    meta = {}
    # Build smoothed vertex dictionaries.
    row_sums = X_pool.sum(axis=1, keepdims=True)
    P_raw = (X_pool / np.maximum(row_sums, 1)).T
    P_sm = eng.zero_safe_dirichlet_smoothing(X_pool, alpha0=1.0, eta=1e-3)
    P_pseudo = ((X_pool + 1.0) / (row_sums + G)).T
    E_norm = E / E.sum(axis=0, keepdims=True)
    direction = delta_tilt if float(delta_tilt @ delta_tilt) > 0 else np.ones(G)

    def finish(tag, y_vec, A, theta, ext, gap, elapsed, extra=None):
        Np = A.shape[1] - E_norm.shape[1] if extra is None else extra.pop("Np", A.shape[1])
        eps = float(theta[Np:].sum())
        K, _ = eng.tumor_mixing_entropy(theta[:Np])
        rec = {
            "epsilon_hat": eps, "K_hat": float(K),
            "rho_perp": residual_rho_perp(y_vec, A, theta, direction),
            "exteriority": float(ext), "poisson_kkt_gap": float(gap),
            "runtime_sec": float(elapsed),
            "failed": False,
        }
        if extra:
            rec.update(extra)
        out[tag] = rec

    # M1 unsmoothed Poisson-KL.
    t0 = time.perf_counter()
    try:
        A1 = np.hstack([P_raw, E_norm])
        th1, ex1, gap1, _ = eng.project_poisson_kl(y, A1)
        finish("M1_unsmoothed_poisson_kl", y, A1, th1, ex1, gap1, time.perf_counter() - t0, {"Np": N})
    except Exception as exc:
        out["M1_unsmoothed_poisson_kl"] = {"failed": True, "error": str(exc), "runtime_sec": time.perf_counter() - t0}

    # M2 Dirichlet-smoothed Poisson-KL.
    t0 = time.perf_counter()
    A_sm = np.hstack([P_sm, E_norm])
    try:
        th2, ex2, gap2, _ = eng.project_poisson_kl(y, A_sm)
        finish("M2_dirichlet_poisson_kl", y, A_sm, th2, ex2, gap2, time.perf_counter() - t0, {"Np": N})
    except Exception as exc:
        th2 = None
        out["M2_dirichlet_poisson_kl"] = {"failed": True, "error": str(exc), "runtime_sec": time.perf_counter() - t0}

    # M3 L2 simplex projection.
    t0 = time.perf_counter()
    try:
        th3, ok3, nit3 = project_l2_simplex(y, A_sm)
        ex3 = eng.exteriority(y, A_sm, th3)
        At = np.maximum(A_sm @ th3, 1e-300)
        g3 = (A_sm.T @ (y / At)) / L
        gap3 = float(g3.max() - 1.0)
        finish("M3_l2_simplex_projection", y, A_sm, th3, ex3, gap3, time.perf_counter() - t0, {"Np": N, "l2_nit": nit3, "l2_converged": ok3})
    except Exception as exc:
        out["M3_l2_simplex_projection"] = {"failed": True, "error": str(exc), "runtime_sec": time.perf_counter() - t0}

    # M4 two-component no escort.
    t0 = time.perf_counter()
    try:
        th4, ex4, gap4, _ = eng.project_poisson_kl(y, P_sm)
        eps4 = 0.0
        K4, _ = eng.tumor_mixing_entropy(th4)
        out["M4_two_component_no_escort"] = {
            "epsilon_hat": 0.0, "K_hat": float(K4),
            "rho_perp": residual_rho_perp(y, P_sm, th4, direction),
            "exteriority": float(ex4), "poisson_kkt_gap": float(gap4),
            "runtime_sec": float(time.perf_counter() - t0), "failed": False,
        }
    except Exception as exc:
        out["M4_two_component_no_escort"] = {"failed": True, "error": str(exc), "runtime_sec": time.perf_counter() - t0}

    # M5 pseudocount Poisson-KL.
    t0 = time.perf_counter()
    try:
        A5 = np.hstack([P_pseudo, E_norm])
        th5, ex5, gap5, _ = eng.project_poisson_kl(y, A5)
        finish("M5_pseudocount_poisson_kl", y, A5, th5, ex5, gap5, time.perf_counter() - t0, {"Np": N})
    except Exception as exc:
        out["M5_pseudocount_poisson_kl"] = {"failed": True, "error": str(exc), "runtime_sec": time.perf_counter() - t0}

    # M6 leave-k-out vertex/depth-matched null epsilon calibration.
    t0 = time.perf_counter()
    if th2 is None:
        out["M6_null_calibrated_eps"] = {"failed": True, "error": "M2 failed", "runtime_sec": 0.0}
        meta["null_eps_mean"] = None
        meta["null_eps_sd"] = None
    else:
        try:
            null_eps = []
            depth_int = int(y.sum())
            for _ in range(b_null):
                held = rng.choice(N, size=min(K_REF, max(1, N - 5)), replace=False)
                mask = np.ones(N, dtype=bool)
                mask[held] = False
                Xr = X_pool[mask]
                P_leave = eng.zero_safe_dirichlet_smoothing(Xr, alpha0=1.0, eta=1e-3)
                A_leave = np.hstack([P_leave, E_norm])
                # Pure-tumor, depth-matched null pseudo-cluster from the leave-k-out dictionary.
                w_null = rng.dirichlet(np.ones(P_leave.shape[1]))
                q_null = P_leave @ w_null
                q_null = q_null / q_null.sum()
                y_n = rng.multinomial(depth_int, q_null).astype(np.float64)
                thn, _, _, _ = eng.project_poisson_kl(y_n, A_leave)
                null_eps.append(float(thn[P_leave.shape[1]:].sum()))
            mean_ne = float(np.mean(null_eps))
            sd_ne = float(np.std(null_eps, ddof=1))
            eps_raw = float(th2[N:].sum())
            eps_cal = float(min(1.0, max(0.0, eps_raw - mean_ne)))
            K2, _ = eng.tumor_mixing_entropy(th2[:N])
            out["M6_null_calibrated_eps"] = {
                "epsilon_hat": eps_cal,
                "epsilon_hat_uncorrected_M2": eps_raw,
                "null_eps_mean": mean_ne,
                "null_eps_sd": sd_ne,
                "K_hat": float(K2),
                "rho_perp": residual_rho_perp(y, A_sm, th2, direction),
                "exteriority": float(ex2),
                "poisson_kkt_gap": float(gap2),
                "runtime_sec": float(time.perf_counter() - t0),
                "failed": False,
            }
            meta["null_eps_mean"] = mean_ne
            meta["null_eps_sd"] = sd_ne
        except Exception as exc:
            out["M6_null_calibrated_eps"] = {"failed": True, "error": str(exc), "runtime_sec": time.perf_counter() - t0}
            meta["null_eps_mean"] = None
            meta["null_eps_sd"] = None
    return out, meta


def run_scenario(sc: dict) -> list[dict]:
    rng = np.random.default_rng(stable_seed("WP-V2-3", scenario_key(sc)))
    p = BASE_PROFILE.copy()
    drop = float(sc["dropout_fraction"])
    if drop > 0:
        ndrop = int(round(drop * GENES))
        drop_idx = rng.permutation(GENES)[:ndrop]
        p[drop_idx] = 0.0
        p /= p.sum()
    q_t, q_e = profile_bases(p)
    P_fixed, E_fixed, U_fixed = make_profiles(
        q_t, q_e, rng, N_VERTICES, 4, 2, scale_vertex=0.45, scale_escort=0.8
    )
    delta_tilt = eng.canonical_delta(p, float(sc["sigma_dissoc"]), seed=stable_seed("tilt", scenario_key(sc)))
    L_eff = float(sc["depth_L_eff"])

    per_method = {m: [] for m in METHODS}
    null_meta = []
    for rep in range(B_REPS):
        X_pool, y, _ = simulate_dataset(sc, p, rng, P_fixed, E_fixed, U_fixed, delta_tilt, L_eff)
        fits, meta = fit_methods(X_pool, y, E_fixed, p, delta_tilt, L_eff, rng, b_null=B_NULL)
        null_meta.append(meta)
        for m in METHODS:
            per_method[m].append(fits.get(m, {"failed": True, "error": "missing"}))

    rows = []
    for m in METHODS:
        recs = per_method[m]
        eps = np.array([r.get("epsilon_hat", np.nan) if not r.get("failed") else np.nan for r in recs], dtype=float)
        K = np.array([r.get("K_hat", np.nan) if not r.get("failed") else np.nan for r in recs], dtype=float)
        rho = np.array([r.get("rho_perp", np.nan) if not r.get("failed") else np.nan for r in recs], dtype=float)
        ext = np.array([r.get("exteriority", np.nan) if not r.get("failed") else np.nan for r in recs], dtype=float)
        gaps = np.array([r.get("poisson_kkt_gap", np.nan) if not r.get("failed") else np.nan for r in recs], dtype=float)
        run = np.array([r.get("runtime_sec", np.nan) for r in recs], dtype=float)
        fail = float(np.mean([bool(r.get("failed")) for r in recs]))
        ok = ~np.isnan(eps) & ~np.isnan(K)
        n_ok = int(ok.sum())
        eps_bias = float(np.nanmean(eps) - EPS_TRUE) if n_ok else np.nan
        K_bias = float(np.nanmean(K) - K_TRUE) if n_ok else np.nan
        row = {
            "scenario_id": sc["scenario_id"],
            "method": m,
            "n_replicates": B_REPS,
            "n_valid": n_ok,
            "failure_rate": fail,
            "eps_true": EPS_TRUE,
            "eps_mean_hat": float(np.nanmean(eps)) if n_ok else np.nan,
            "eps_sd_hat": float(np.nanstd(eps, ddof=1)) if n_ok > 1 else np.nan,
            "eps_bias": eps_bias,
            "eps_rmse": float(np.sqrt(np.nanmean((eps - EPS_TRUE) ** 2))) if n_ok else np.nan,
            "K_true": K_TRUE,
            "K_mean_hat": float(np.nanmean(K)) if n_ok else np.nan,
            "K_sd_hat": float(np.nanstd(K, ddof=1)) if n_ok > 1 else np.nan,
            "K_bias": K_bias,
            "K_rmse": float(np.sqrt(np.nanmean((K - K_TRUE) ** 2))) if n_ok else np.nan,
            "K_rel_rmse": float(np.sqrt(np.nanmean((K - K_TRUE) ** 2)) / K_TRUE) if n_ok else np.nan,
            "rho_perp_mean": float(np.nanmean(rho)) if n_ok else np.nan,
            "rho_perp_sd": float(np.nanstd(rho, ddof=1)) if n_ok > 1 else np.nan,
            "exteriority_mean": float(np.nanmean(ext)) if n_ok else np.nan,
            "poisson_kkt_gap_max": float(np.nanmax(np.abs(gaps))) if np.isfinite(gaps).any() else np.nan,
            "runtime_mean_sec": float(np.nanmean(run)) if len(run) else np.nan,
            "null_eps_mean_mean": float(np.mean([x["null_eps_mean"] for x in null_meta if x.get("null_eps_mean") is not None])) if any(x.get("null_eps_mean") is not None for x in null_meta) and m == "M6_null_calibrated_eps" else np.nan,
            "null_eps_sd_mean": float(np.mean([x["null_eps_sd"] for x in null_meta if x.get("null_eps_sd") is not None])) if any(x.get("null_eps_sd") is not None for x in null_meta) and m == "M6_null_calibrated_eps" else np.nan,
        }
        row.update({f"cfg_{k}": sc[k] for k in ["depth_L_eff", "k", "beta", "sigma_dissoc", "epsilon_unmod", "dropout_fraction"]})
        row["method_smoothing"] = METHOD_META[m]["smoothing"]
        row["method_projection"] = METHOD_META[m]["projection"]
        row["method_uses_escort"] = METHOD_META[m]["escort"]
        row["method_null_calibrated"] = METHOD_META[m]["null_calibrated"]
        rows.append(row)
    return rows


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    CKPT.mkdir(parents=True, exist_ok=True)
    scenarios, cats = build_scenario_list()
    done = {}
    if CKPT_FILE.is_file():
        for line in CKPT_FILE.read_text(encoding="utf-8").splitlines():
            if line.strip():
                rec = json.loads(line)
                done[int(rec["scenario_id"])] = rec["rows"]
    new_runs = 0
    with CKPT_FILE.open("a", encoding="utf-8") as fh:
        for sc in scenarios:
            sid = int(sc["scenario_id"])
            if sid in done:
                continue
            rows = run_scenario(sc)
            done[sid] = rows
            fh.write(json.dumps({"scenario_id": sid, "rows": rows}, sort_keys=True) + "\n")
            fh.flush()
            new_runs += 1

    # Assemble scorecard rows for every axis x level x method (baseline repeats across axes).
    cat_df = pd.DataFrame(cats)
    score_rows = []
    for _, c in cat_df.iterrows():
        sid = int(c["scenario_id"])
        for r in done[sid]:
            out = dict(r)
            out["stress_axis"] = c["stress_axis"]
            out["axis_level"] = c["axis_level"]
            out["is_baseline"] = bool(c["is_baseline"])
            score_rows.append(out)
    score = pd.DataFrame(score_rows)
    front = ["scenario_id", "stress_axis", "axis_level", "is_baseline", "method"]
    rest = [c for c in score.columns if c not in front]
    score = score[front + rest]
    # sort by axis order, level, method
    axis_order = ["A1_depth", "A2_cluster_size_k", "A3_dissociation_sigma", "A4_unmodelled_escort", "A5_gene_dropout"]
    score["_ax"] = score["stress_axis"].map({a: i for i, a in enumerate(axis_order)})
    score["_lvl"] = score["axis_level"].astype(float)
    score = score.sort_values(["_ax", "_lvl", "method"]).drop(columns=["_ax", "_lvl"]).reset_index(drop=True)
    score.to_csv(OUT / "comparator_scorecard.csv", index=False)
    # Preserve the legacy 6-method x 5-axis solver ablation scorecard under its
    # explicit new name; comparator_scorecard.csv remains as a legacy alias.
    shutil.copyfile(OUT / "comparator_scorecard.csv", OUT / "solver_ablation_scorecard.csv")

    # FIX 3: literature comparator stress benchmark (>=300 replicates/condition)
    # and k* step-recovery simulation.
    lit_df, lit_summary = litcmp.run_literature_benchmark(workers=4)
    lit_df.to_csv(OUT / "literature_comparator_scorecard.csv", index=False)
    (OUT / "literature_comparator_summary.json").write_text(
        json.dumps(lit_summary, indent=2), encoding="utf-8"
    )
    kstar_df, kstar_summary = litcmp.run_kstar_recovery()
    kstar_df.to_csv(OUT / "kstar_recovery_benchmark.csv", index=False)
    (OUT / "kstar_recovery_summary.json").write_text(
        json.dumps({
            **kstar_summary,
            "median_kstar_estimate_note": "median_kstar_estimate codes NONE as 9 for a numeric median; median_estimate_label is the median among non-NONE estimates.",
        }, indent=2), encoding="utf-8"
    )

    # Method summary over unique scenarios (avoid baseline double counting).
    uniq = score.drop_duplicates(subset=["scenario_id", "method"]).copy()
    summary_rows = []
    for m in METHODS:
        sub = uniq[uniq["method"] == m]
        base = sub[sub["is_baseline"] == True]
        worst_eps = sub.loc[sub["eps_rmse"].idxmax()] if len(sub) else None
        worst_K = sub.loc[sub["K_rel_rmse"].idxmax()] if len(sub) else None
        summary_rows.append({
            "method": m,
            "n_unique_scenarios": int(len(sub)),
            "mean_eps_rmse": float(sub["eps_rmse"].mean()),
            "median_eps_rmse": float(sub["eps_rmse"].median()),
            "mean_abs_eps_bias": float(sub["eps_bias"].abs().mean()),
            "baseline_eps_rmse": float(base["eps_rmse"].iloc[0]) if len(base) else np.nan,
            "mean_K_rel_rmse": float(sub["K_rel_rmse"].mean()),
            "median_K_rel_rmse": float(sub["K_rel_rmse"].median()),
            "mean_abs_K_bias": float(sub["K_bias"].abs().mean()),
            "baseline_K_rel_rmse": float(base["K_rel_rmse"].iloc[0]) if len(base) else np.nan,
            "mean_failure_rate": float(sub["failure_rate"].mean()),
            "max_failure_rate": float(sub["failure_rate"].max()),
            "max_poisson_kkt_gap": float(np.nanmax(sub["poisson_kkt_gap_max"].values)) if np.isfinite(sub["poisson_kkt_gap_max"]).any() else np.nan,
            "total_runtime_sec": float(sub["runtime_mean_sec"].sum()),
            "worst_eps_axis": worst_eps["stress_axis"] if worst_eps is not None else "",
            "worst_eps_rmse": float(worst_eps["eps_rmse"]) if worst_eps is not None else np.nan,
            "worst_K_axis": worst_K["stress_axis"] if worst_K is not None else "",
            "worst_K_rel_rmse": float(worst_K["K_rel_rmse"]) if worst_K is not None else np.nan,
        })
    summ = pd.DataFrame(summary_rows)
    summ["eps_rank"] = summ["mean_eps_rmse"].rank(method="min").astype("Int64")
    summ["K_rank"] = summ["mean_K_rel_rmse"].rank(method="min").astype("Int64")
    summ.to_csv(OUT / "comparator_method_summary.csv", index=False)

    methods_json = {
        "utc": utc_now(),
        "wp": "WP-V2-3",
        "engine": "python_fallback",
        "status": "SIMULATION_COMPARATOR_ONLY",
        "disclaimer": "Synthetic simulation benchmark; no biological or clinical validation claim.",
        "ground_truth": {
            "n_genes": GENES, "n_pool_vertices": N_VERTICES,
            "n_true_tumor_vertices": N_TRUE_TUMOR_VERTICES,
            "epsilon_true": EPS_TRUE, "K_true": K_TRUE,
            "true_tumor_mixture": "uniform over first 3 reference vertices",
            "escort_basis_known": 4,
            "unmodelled_escort_basis": 2,
            "dissociation_tilt": "multiplicative exp(delta) with canonical centered delta of scale sigma_dissoc; applied to observed counts only",
            "profile_geometry": "tumor vertices near the adhesion/stemness block of the empirical 40-gene panel profile; escort reference profiles near hypoxia/epithelial blocks; block separation keeps escort structurally identifiable in simulation",
        },
        "methods": METHOD_META,
        "stress_axes": {
            "A1_depth": {"param": "depth_L_eff", "levels": [2000.0, 8000.0, 32000.0, 128000.0]},
            "A2_cluster_size_k": {"param": "k", "levels": [2, 4, 8, 16], "note": "L_eff=16000*k^0.5 (beta=0.5)"},
            "A3_dissociation_sigma": {"param": "sigma_dissoc", "levels": [0.05, 0.15, 0.30, 0.50]},
            "A4_unmodelled_escort": {"param": "epsilon_unmod", "levels": [0.0, 0.05, 0.15, 0.30]},
            "A5_gene_dropout": {"param": "dropout_fraction", "levels": [0.0, 0.2, 0.4, 0.6]},
        },
        "simulation": {
            "B_replicates": B_REPS, "B_null": B_NULL, "k_ref_leave_out": K_REF,
            "baseline": {"depth_L_eff": 32000.0, "k": 4, "beta": 0.5, "sigma_dissoc": 0.15,
                         "epsilon_unmod": 0.0, "dropout_fraction": 0.0},
            "unique_scenarios": len(scenarios),
            "scorecard_rows": int(len(score)),
            "checkpoint_new_runs": new_runs,
            "checkpoint_file": str(CKPT_FILE.relative_to(ROOT)),
            "calibration_note": "M6 subtracts the mean epsilon leakage from depth-matched pure-tumor null pseudo-clusters drawn from a leave-4-out vertex dictionary (Dirichlet mixture over the remaining 8 smoothed vertices, B_null=60), clips to [0,1]; K_hat for M6 is the shared M2 value.",
            "rho_perp_note": "rho_perp is reported as a diagnostic; no ground-truth rho_perp error is claimed under model misspecification.",
        },
        "limitations": [
            "All comparator data are synthetic and parameterized from the empirical 40-gene panel profile; no patient-level biological claim is made.",
            "Method M3 (SLSQP Euclidean projection) is used only as a comparator; it does not carry the Poisson-KL certification.",
            "The null calibration M6 is evaluated with a leave-4-out vertex/depth-matched null on the same 12-vertex pool; finite-pool effects remain visible in the scorecard.",
        ],
        "summary": summ.to_dict(orient="records"),
        "legacy_preserved": {
            "solver_ablation_scorecard.csv": "byte-identical copy of the legacy 120-row solver ablation comparator_scorecard.csv",
            "comparator_scorecard.csv": "legacy 120-row solver ablation scorecard (preserved unchanged in schema)",
        },
        "literature_comparator": {
            "scorecard_csv": "literature_comparator_scorecard.csv",
            "summary_json": "literature_comparator_summary.json",
            **lit_summary,
        },
        "kstar_recovery": {
            "benchmark_csv": "kstar_recovery_benchmark.csv",
            "summary_json": "kstar_recovery_summary.json",
            **kstar_summary,
        },
    }
    (OUT / "wp_v2_3_methods.json").write_text(json.dumps(methods_json, indent=2, default=str), encoding="utf-8")

    s5 = lit_df[(lit_df["suite"] == "S5_gene_specific_dissociation_sigma")
                & (lit_df["method"] == "C6_celluquence_v2_tripartite_simplex")].sort_values("sigma_delta")
    c6 = lit_df[lit_df["method"] == "C6_celluquence_v2_tripartite_simplex"]
    lit_roundtrip = pd.read_csv(OUT / "literature_comparator_scorecard.csv")
    lit_null = lit_df[lit_df["effect_level"] == litcmp.EFFECT_NULL]
    lit_alt = lit_df[lit_df["effect_level"] == litcmp.EFFECT_ALT]
    baseline_methods = [
        "C4_frozen_wp4_40gene_scalar",
        "C5_aitchison_ilr_balance",
        "C6_celluquence_v2_tripartite_simplex",
    ]
    neutral_mask = (
        ((lit_null["suite"] == "S2_nonpanel_3x_denominator_dilution")
         & (lit_null["condition"] == "dilution_1x"))
        | ((lit_null["suite"] == "S3_nonUMI_PCR_duplication")
           & (lit_null["condition"] == "umi_baseline"))
        | ((lit_null["suite"] == "S4_cryptic_escort_injection")
           & (lit_null["escort_fraction"].astype(float) == 0.0))
        | ((lit_null["suite"] == "S5_gene_specific_dissociation_sigma")
           & (lit_null["condition"] == "sigma_delta_0"))
    )
    neutral_baseline = lit_null[neutral_mask & lit_null["method"].isin(baseline_methods)]
    dil3 = lit_null[lit_null["condition"] == "dilution_3x"].set_index("method")
    neutral_ok = (
        len(neutral_baseline) == 15
        and bool((neutral_baseline["false_positive_rate"] <= 0.10).all())
    )
    s2_stress_ok = (
        float(dil3.loc["C5_aitchison_ilr_balance", "false_positive_rate"]) <= 0.10
        and float(dil3.loc["C4_frozen_wp4_40gene_scalar", "false_positive_rate"]) > 0.10
        and float(dil3.loc["C6_celluquence_v2_tripartite_simplex", "false_positive_rate"]) > 0.10
    )
    checks = [
        len(score) == 120,
        len(summ) == 6,
        set(score["method"]) == set(METHODS),
        set(score["stress_axis"]) == set(axis_order),
        bool((score["failure_rate"] <= 0.1).all()),
        bool(score.loc[score["method"] != "M3_l2_simplex_projection", "poisson_kkt_gap_max"].max() <= 1e-8),
        bool((score["n_replicates"] == B_REPS).all()),
        len(lit_df) == len(litcmp._conditions()) * 6,
        set(lit_df["method"]) == set(litcmp.METHODS),
        bool((lit_df["n_replicates"] >= 300).all()),
        bool((lit_df["n_valid"] == lit_df["n_replicates"]).all()),
        set(lit_df["effect_level"]) == {litcmp.EFFECT_NULL, litcmp.EFFECT_ALT},
        int(lit_roundtrip["effect_level"].isna().sum()) == 0,
        neutral_ok,
        s2_stress_ok,
        set(s5["sigma_delta"]) == {0.0, 0.2, 0.5},
        bool(s5["raw_Delta_E_cal_mean"].iloc[-1] > s5["raw_Delta_E_cal_mean"].iloc[0]),
        bool((lit_df.loc[lit_df["method"] == "C6_celluquence_v2_tripartite_simplex", "rho_perp_mean"]
              .fillna(0.0).between(0.0, 1.0)).all()),
        bool((c6["poisson_kkt_gap_max"] <= 1e-8).all()),
        len(kstar_df) == 6 and int(kstar_df["n_replicates"].min()) == 500,
        set(kstar_df["true_kstar"].astype(str)) == {"4", "NONE"},
        set(kstar_df["P"]) == {6, 12, 20},
        bool((kstar_df.loc[kstar_df["true_kstar"].astype(str) == "NONE", "false_kstar_alarm_rate"] <= 0.075).all()),
    ]
    null_by_suite_condition = {}
    for (suite, cond), grp in lit_null.groupby(["suite", "condition"], sort=True):
        null_by_suite_condition.setdefault(suite, {})[cond] = {
            m: float(grp.loc[grp["method"] == m, "false_positive_rate"].iloc[0])
            for m in litcmp.METHODS
        }
    alt_by_suite = {}
    for suite, grp in lit_alt.groupby("suite", sort=True):
        alt_by_suite[suite] = {
            m: float(grp.loc[grp["method"] == m, "true_positive_rate"].mean())
            for m in litcmp.METHODS
        }
    print(json.dumps({
        "wp": "WP-V2-3", "scorecard_rows": len(score), "unique_scenarios": len(scenarios),
        "new_runs": new_runs, "checks": f"{sum(checks)}/{len(checks)}",
        "method_summary": summ[["method", "mean_eps_rmse", "mean_K_rel_rmse", "eps_rank", "K_rank"]].to_dict(orient="records"),
        "literature_rows": len(lit_df),
        "literature_effect_labels": sorted(lit_df["effect_level"].unique().tolist()),
        "literature_null_fpr_by_suite_condition": null_by_suite_condition,
        "literature_alt_tpr_by_suite": alt_by_suite,
        "neutral_baseline_fpr_max": float(neutral_baseline["false_positive_rate"].max()),
        "s2_dilution_3x_null_fpr": {
            m: float(dil3.loc[m, "false_positive_rate"]) for m in litcmp.METHODS
        },
        "s5_c6_raw_delta_e_vs_rho_perp": s5[["sigma_delta", "raw_Delta_E_cal_mean", "rho_perp_mean"]].to_dict(orient="records"),
        "kstar_exact_recovery": kstar_df[["scenario", "P", "exact_recovery_rate", "false_kstar_alarm_rate"]].to_dict(orient="records"),
    }, indent=2, default=str))
    if all(checks):
        wp_state.append_log(
            "WP-V2-3 | python3 scripts/celluquence_v2/py_bridge/run_wp_v2_3.py | exit=0 | "
            f"scorecard={len(score)} scenarios={len(scenarios)} lit={len(lit_df)} kstar={len(kstar_df)} | engine=python_fallback"
        )
        return 0
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
