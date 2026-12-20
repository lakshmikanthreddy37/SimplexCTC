#!/usr/bin/env python3
"""WP-V2-2: checkpointed phase-diagram grid, design frontier p_min, small-P
inference calibration benchmark, and legacy phase Monte Carlo validation.

Tier 2.2 hardening:
- Full factorial analytical grid over 8 axes (36,450 rows).
- Retention = min(k ** (beta - 1), 1); N_single enters only the finite-hull
  sampling variance factor (1 + 1/N_single).
- Design frontier collapses P out: 6,075 unique non-P configurations, each
  reporting the minimum feasible p_min with analytic power >= 0.80 and
  empirical small-P Type I <= 0.075.
- The audited specification's quoted "14,580" unique non-P configurations is
  arithmetically inconsistent with its enumerated axes: 5*5*3*3*3*3*3 = 6,075
  (and 6,075*6 = 36,450 grid rows).  The discrepancy is documented in
  wp_v2_2_methods.json; rows/counts are never fabricated to match the quote.

All outputs go to results/celluquence_v2_model_hardening/ plus checkpoints/.
Deterministic, resumable, and explicitly documents its Monte Carlo error.
"""
from __future__ import annotations

import csv
import hashlib
import json
import math
import shutil
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import t as student_t

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import fallback_engine as eng  # noqa: E402
import sim_methods_benchmark as smb  # noqa: E402
import wp_state  # noqa: E402

OUT = ROOT / "results" / "reproduced" / "pipeline"
CKPT = OUT / "checkpoints"
CKPT_SIM = CKPT / "wp_v2_2_sim_checkpoint.jsonl"
COUNTS_NPZ = ROOT / "data/external_cohorts/GSE111065_raw/derived/GSE111065_counts_and_logcpm.npz"
PANEL_CSV = ROOT / "results" / "tables" / "SUPPLEMENTARY_TABLE_40_GENE_PANEL.csv"

G = 40
TAU_BIO = 0.05
SEED = 20261219
L_BASE = 100000.0
EMPIRICAL_TYPE1_ALPHA = 0.05
EMPIRICAL_TYPE1_CRIT = 0.075
POWER_TARGET = 0.80
GAMMA1_SCENARIO = {
    0.0: "gaussian",
    1.0: "bounded_skewed_beta",
    2.0: "shifted_exp_pos",
}
P_GRID = [6, 10, 15, 20, 30, 60]
DELTA_BIO_GRID = [0.0, 0.02, 0.05, 0.10, 0.20]
SIGMA_GRID = [0.0, 0.05, 0.15, 0.30, 0.50]
PI_GRID = [0.10, 0.30, 1.0]
K_GRID = [2, 4, 8]
BETA_GRID = [0.5, 0.75, 1.0]
N_SINGLE_GRID = [10, 20, 40]
GAMMA1_GRID = [0.0, 1.0, 2.0]
NON_P_AXES = [
    "delta_bio", "sigma_delta", "pi_delta", "k", "beta", "N_single", "gamma_1",
]
EXPECTED_GRID_ROWS = (
    len(DELTA_BIO_GRID) * len(SIGMA_GRID) * len(PI_GRID) * len(K_GRID)
    * len(BETA_GRID) * len(N_SINGLE_GRID) * len(GAMMA1_GRID) * len(P_GRID)
)
EXPECTED_FRONTIER_ROWS = EXPECTED_GRID_ROWS // len(P_GRID)


def utc_now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def load_panel_profile() -> tuple[np.ndarray, list[str]]:
    panel = [r["gene_symbol"] for r in csv.DictReader(PANEL_CSV.open(newline="", encoding="utf-8"))]
    z = np.load(COUNTS_NPZ, allow_pickle=True)
    genes = [str(g) for g in z["genes"].tolist()]
    idx_map = {g: i for i, g in enumerate(genes)}
    missing = [g for g in panel if g not in idx_map]
    if missing:
        raise RuntimeError(f"panel genes missing from GSE111065: {missing}")
    counts = np.asarray(z["counts"], dtype=np.float64)
    total = counts.sum(axis=1)
    sub = counts[:, [idx_map[g] for g in panel]]
    cp10k = sub / total[:, None] * 1e4
    prof = cp10k.mean(axis=0)
    prof = prof / prof.sum()
    return prof, panel


# ------------------- small-P inference methods benchmark -------------------

def ensure_methods_benchmark() -> tuple[pd.DataFrame, dict]:
    csv_path = OUT / "sim_inference_methods_benchmark.csv"
    summ_path = OUT / "sim_inference_methods_benchmark_summary.json"
    if csv_path.is_file() and summ_path.is_file():
        try:
            existing = json.loads(summ_path.read_text(encoding="utf-8"))
            if existing.get("contract_version") == smb.BENCHMARK_CONTRACT_VERSION:
                return pd.read_csv(csv_path), existing
        except Exception:
            pass
    df, summary = smb.run_benchmark(workers=4)
    df.to_csv(csv_path, index=False)
    summ_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return df, summary


def empirical_type1_lookup(bench: pd.DataFrame) -> dict[tuple[float, int], float]:
    """Map gamma_1 -> benchmark scenario and P -> empirical Type I error.

    Primary two-sided Student-t method at shift=0 is used.  P=60 is clamped to
    the largest benchmarked small-P value (P=30) and documented as such.
    """
    lookup: dict[tuple[float, int], float] = {}
    for gamma, scenario in GAMMA1_SCENARIO.items():
        sub = bench[
            (bench["scenario"] == scenario)
            & (bench["method"] == "student_t")
            & (bench["shift"] == 0.0)
        ]
        if len(sub) != len(smb.P_GRID):
            raise RuntimeError(f"missing benchmark rows for {scenario}")
        by_p = {int(r.P): float(r.reject_rate) for r in sub.itertuples()}
        for P in P_GRID:
            src_p = P if P in by_p else max(by_p)
            lookup[(gamma, int(P))] = by_p[src_p]
    return lookup


# ------------------------- FIX 3 phase model -------------------------

def _phase_core(
    p: np.ndarray,
    delta_bio: float,
    sigma_delta: float,
    pi_delta: float,
    k: int,
    beta: float,
    n_single: int,
) -> dict:
    """Analytical bias/retention/SE core shared by the grid and frontier.

    N_single enters only the finite-hull sampling variance as the documented
    ``1 + 1/N_single`` scaling.  It does not set retention or L_eff.
    """
    p = eng.normalize(p)
    G = len(p)
    delta = eng.canonical_delta(p, float(sigma_delta)) * math.sqrt(max(float(pi_delta), 0.0))
    cgf = eng.dissoc_cgf(p, delta)
    bias_cgf = float(cgf["cgf_exact"])
    B_half_var = float(0.5 * float(pi_delta) * float(sigma_delta) ** 2)
    L_eff = float(L_BASE) * (float(k) ** float(beta))
    retention = float(min(float(k) ** (float(beta) - 1.0), 1.0))
    finite_hull_variance_factor = float(1.0 + 1.0 / float(n_single))
    se_sampling = math.sqrt(
        max(G - 1.0, 0.0) / max(L_eff, 1e-12) * finite_hull_variance_factor
    )
    se_patient = math.sqrt(se_sampling ** 2 + TAU_BIO ** 2)
    d_eff = float(delta_bio) - bias_cgf
    return {
        "delta_bio": float(delta_bio),
        "sigma_delta": float(sigma_delta),
        "pi_delta": float(pi_delta),
        "k": int(k),
        "beta": float(beta),
        "N_single": int(n_single),
        "bias_cgf": bias_cgf,
        "bias_half_var": B_half_var,
        "B_half_var": B_half_var,
        "d_eff": float(d_eff),
        "L_eff": float(L_eff),
        "retention": float(retention),
        "finite_hull_variance_factor": float(finite_hull_variance_factor),
        "se_sampling": float(se_sampling),
        "se_patient": float(se_patient),
    }


def classify_phase_v22(
    p: np.ndarray,
    delta_bio: float,
    sigma_delta: float,
    pi_delta: float,
    k: int,
    beta: float,
    n_single: int,
    gamma_1: float,
    P: int,
    empirical_type1: float,
) -> dict:
    """Analytical phase classifier for the hardened Tier 2.2 design grid.

    Model (simulation/design calculation only):
    - The canonical dissociation shift is ``canonical_delta(p, sigma_delta) *
      sqrt(pi_delta)``; the exact CGF bias floor is
      ``b = log E_p[exp(delta)] - E_p[delta]``.
    - ``B_half_var = 0.5*pi_delta*sigma_delta^2`` is the requested small-shift
      half-variance summary.
    - Retention is ``min(k ** (beta - 1), 1.0)`` and effective per-patient
      depth is ``L_eff = L_BASE * k ** beta``.  ``N_single`` does not set
      retention; it appears only in the finite-hull sampling variance factor
      ``1 + 1/N_single``.
    - Per-patient SE = sqrt((G-1)/L_eff * (1 + 1/N_single) + tau_bio^2).
    - Empirical small-P Type I error at alpha=0.05 is integrated from
      sim_inference_methods_benchmark.csv by gamma_1 (skewness class) and P.
    - Phases:
      * PHASE_I_BIAS_WALL if d_eff <= 0.
      * PHASE_II_STAT_OR_ATTRITION if d_eff > 0 and (P < p_min or
        retention < 0.50 or empirical_type1 > 0.075).
      * PHASE_III_IDENTIFIABLE otherwise.
    """
    core = _phase_core(p, delta_bio, sigma_delta, pi_delta, k, beta, n_single)
    P = int(P)
    se_mean = core["se_patient"] / math.sqrt(max(P, 1))
    d_eff = core["d_eff"]
    feasible = bool(d_eff > 0.0)
    p_min = eng.estimate_min_patients(d_eff, core["se_patient"]) if feasible else 10**9
    power = eng.analytic_power(d_eff, se_mean)
    emp_gt = bool(empirical_type1 > EMPIRICAL_TYPE1_CRIT)
    if not feasible:
        phase = "PHASE_I_BIAS_WALL"
    elif P < p_min or core["retention"] < 0.50 or emp_gt:
        phase = "PHASE_II_STAT_OR_ATTRITION"
    else:
        phase = "PHASE_III_IDENTIFIABLE"
    return {
        **core,
        "gamma_1": float(gamma_1),
        "P": P,
        "empirical_type1_alpha05": float(empirical_type1),
        "empirical_type1_gt_0_075": emp_gt,
        "se_mean": float(se_mean),
        "p_min": int(p_min),
        "p_min_feasible": feasible,
        "power_analytic": float(power),
        "phase": phase,
    }


def phase_grid(p: np.ndarray, bench: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
    lookup = empirical_type1_lookup(bench)
    rows = []
    gid = 0
    for db in DELTA_BIO_GRID:
        for sg in SIGMA_GRID:
            for pi in PI_GRID:
                for k in K_GRID:
                    for beta in BETA_GRID:
                        for ns in N_SINGLE_GRID:
                            for gamma in GAMMA1_GRID:
                                for P in P_GRID:
                                    gid += 1
                                    emp = lookup[(gamma, int(P))]
                                    r = classify_phase_v22(
                                        p, db, sg, pi, k, beta, ns, gamma, P, emp,
                                    )
                                    rows.append({
                                        "grid_id": gid,
                                        "delta_bio": db,
                                        "sigma_delta": sg,
                                        "pi_delta": pi,
                                        "k": k,
                                        "beta": beta,
                                        "N_single": ns,
                                        "gamma_1": gamma,
                                        "P": P,
                                        "empirical_type1_scenario": GAMMA1_SCENARIO[gamma],
                                        **r,
                                    })
    df = pd.DataFrame(rows)
    assert len(df) == EXPECTED_GRID_ROWS
    summary = {
        "n_rows": int(len(df)),
        "full_factorial_rows": int(EXPECTED_GRID_ROWS),
        "n_unique_non_P_configurations": int(
            len(df[NON_P_AXES].drop_duplicates())
        ),
        "axes": {
            "delta_bio": DELTA_BIO_GRID,
            "sigma_delta": SIGMA_GRID,
            "pi_delta": PI_GRID,
            "k": K_GRID,
            "beta": BETA_GRID,
            "N_single": N_SINGLE_GRID,
            "gamma_1": GAMMA1_GRID,
            "P": P_GRID,
        },
        "phase_counts": {str(k_): int(v_) for k_, v_ in df["phase"].value_counts().items()},
        "p_min_feasible_rows": int(df["p_min_feasible"].sum()),
        "empirical_type1_gt_0_075_rows": int(df["empirical_type1_gt_0_075"].sum()),
        "phase_III_with_empirical_type1_gt_0_075_rows": int(
            ((df["phase"] == "PHASE_III_IDENTIFIABLE") & df["empirical_type1_gt_0_075"]).sum()
        ),
        "retention_definition": "min(k ** (beta - 1.0), 1.0)",
        "L_eff_definition": "L_BASE * k ** beta",
        "finite_hull_sampling_variance_definition": (
            "(G-1)/L_eff * (1 + 1/N_single); N_single appears only here"
        ),
    }
    return df, summary


def design_frontier(p: np.ndarray, bench: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
    lookup = empirical_type1_lookup(bench)
    rows = []
    fid = 0
    for db in DELTA_BIO_GRID:
        for sg in SIGMA_GRID:
            for pi in PI_GRID:
                for k in K_GRID:
                    for beta in BETA_GRID:
                        for ns in N_SINGLE_GRID:
                            for gamma in GAMMA1_GRID:
                                fid += 1
                                core = _phase_core(p, db, sg, pi, k, beta, ns)
                                d_eff = core["d_eff"]
                                feasible = bool(d_eff > 0.0)
                                p_min_power_only = (
                                    eng.estimate_min_patients(d_eff, core["se_patient"])
                                    if feasible else 10**9
                                )
                                powers = {
                                    int(P): eng.analytic_power(
                                        d_eff, core["se_patient"] / math.sqrt(int(P))
                                    )
                                    for P in P_GRID
                                }
                                emps = {int(P): float(lookup[(gamma, int(P))]) for P in P_GRID}
                                power_ok = {P: bool(powers[P] >= POWER_TARGET) for P in P_GRID}
                                emp_ok = {P: bool(emps[P] <= EMPIRICAL_TYPE1_CRIT) for P in P_GRID}
                                eligible = (
                                    [P for P in P_GRID if power_ok[P] and emp_ok[P]]
                                    if feasible else []
                                )
                                pmin = int(eligible[0]) if eligible else -1
                                first_power_p = next(
                                    (int(P) for P in P_GRID if power_ok[P]), -1
                                )
                                any_power_blocked_by_empirical = any(
                                    power_ok[P] and not emp_ok[P] for P in P_GRID
                                )
                                if not feasible:
                                    status = "INFEASIBLE_BIAS_WALL"
                                elif core["retention"] < 0.50:
                                    status = "ATTRITION_WALL_RETENTION_LT_0.50"
                                elif pmin < 0 and any_power_blocked_by_empirical:
                                    status = "STAT_WALL_EMPIRICAL_TYPE1_GT_0.075"
                                elif pmin < 0:
                                    status = "STAT_WALL_POWER_LT_0.80_AT_P60"
                                else:
                                    status = "FRONTIER_PMIN"
                                rows.append({
                                    "frontier_id": fid,
                                    "delta_bio": db,
                                    "sigma_delta": sg,
                                    "pi_delta": pi,
                                    "k": k,
                                    "beta": beta,
                                    "N_single": ns,
                                    "gamma_1": gamma,
                                    "empirical_type1_scenario": GAMMA1_SCENARIO[gamma],
                                    "B_half_var": core["B_half_var"],
                                    "bias_cgf": core["bias_cgf"],
                                    "d_eff": d_eff,
                                    "L_eff": core["L_eff"],
                                    "retention": core["retention"],
                                    "finite_hull_variance_factor": core["finite_hull_variance_factor"],
                                    "se_sampling": core["se_sampling"],
                                    "se_patient": core["se_patient"],
                                    "p_min": pmin,
                                    "p_min_feasible": bool(pmin > 0 and feasible),
                                    "design_feasible": status == "FRONTIER_PMIN",
                                    "p_min_analytic_normal_power_only": (
                                        int(p_min_power_only) if feasible else -1
                                    ),
                                    "first_grid_P_power_ge_0.80": first_power_p,
                                    "empirical_type1_guard_raised_p_min": bool(
                                        pmin > 0 and first_power_p > 0 and pmin > first_power_p
                                    ),
                                    "power_at_pmin": float(powers[pmin]) if pmin > 0 else 0.0,
                                    "empirical_type1_at_pmin": float(emps[pmin]) if pmin > 0 else float("nan"),
                                    "power_ge_0.80_at_pmin": bool(pmin > 0 and powers[pmin] >= POWER_TARGET),
                                    "empirical_type1_le_0.075_at_pmin": bool(
                                        pmin > 0 and emps[pmin] <= EMPIRICAL_TYPE1_CRIT
                                    ),
                                    "n_grid_P_power_ge_0.80": int(sum(power_ok.values())),
                                    "n_grid_P_empirical_le_0.075": int(sum(emp_ok.values())),
                                    "n_grid_P_both": int(len(eligible)),
                                    "power_at_P60": float(powers[60]),
                                    "empirical_type1_at_P60": float(emps[60]),
                                    "design_status": status,
                                })
    df = pd.DataFrame(rows)
    assert len(df) == EXPECTED_FRONTIER_ROWS
    assert not df.duplicated(subset=NON_P_AXES).any()
    summary = {
        "n_rows": int(len(df)),
        "expected_unique_non_P_configurations": int(EXPECTED_FRONTIER_ROWS),
        "n_unique_non_P_configurations": int(len(df[NON_P_AXES].drop_duplicates())),
        "P_collapsed_out": True,
        "non_P_axes": NON_P_AXES,
        "P_grid_scanned_for_minimum": P_GRID,
        "minimum_feasible_p_min_rule": (
            "smallest P in P_GRID with analytic power >= 0.80 and empirical "
            "small-P Type I error <= 0.075 from sim_inference_methods_benchmark.csv"
        ),
        "design_status_counts": {str(k_): int(v_) for k_, v_ in df["design_status"].value_counts().items()},
        "min_feasible_p_min": int(df.loc[df["p_min_feasible"], "p_min"].min())
        if df["p_min_feasible"].any() else None,
        "max_feasible_p_min": int(df.loc[df["p_min_feasible"], "p_min"].max())
        if df["p_min_feasible"].any() else None,
        "n_frontier_pmin": int((df["design_status"] == "FRONTIER_PMIN").sum()),
        "n_empirical_guard_raised_p_min": int(df["empirical_type1_guard_raised_p_min"].sum()),
    }
    return df, summary


# ------------------- legacy phase Monte Carlo validation -------------------

def stable_seed(*parts) -> int:
    key = "|".join(str(x) for x in parts)
    return int(hashlib.sha256(key.encode("utf-8")).hexdigest()[:8], 16)


def logsumexp_rows(logp_plus_delta: np.ndarray) -> np.ndarray:
    m = np.max(logp_plus_delta, axis=-1, keepdims=True)
    return (m + np.log(np.sum(np.exp(logp_plus_delta - m), axis=-1, keepdims=True)))[..., 0]


def simulate_scenario(
    p: np.ndarray,
    delta_bio: float,
    sigma_delta: float,
    eps: float,
    L: float,
    k: int,
    beta: float,
    P: int,
    B: int = 200,
) -> dict:
    rng = np.random.default_rng(stable_seed("WP-V2-2", delta_bio, sigma_delta, eps, L, k, beta, P, B, SEED))
    G = len(p)
    ph = eng.classify_phase(delta_bio, sigma_delta, p, P, L, k, beta,
                            epsilon_unmod=eps, tau_bio=TAU_BIO)
    se_patient = ph["se_patient"]
    b_floor = ph["bias_cgf"]
    delta = rng.normal(0.0, sigma_delta, size=(B, P, G))
    delta -= (delta @ p)[..., None]
    logp = np.log(p)
    b_i = logsumexp_rows(logp[None, None, :] + delta)
    noise = rng.normal(0.0, se_patient, size=(B, P))
    y = delta_bio + b_i + noise
    mean_est = y.mean(axis=-1)
    sd_hat = y.std(axis=-1, ddof=1)
    se_hat = sd_hat / math.sqrt(P)
    tcrit = float(student_t.ppf(0.975, df=P - 1))
    reject_unc = np.abs(mean_est) > tcrit * se_hat
    cov_unc = np.abs(mean_est - delta_bio) <= tcrit * se_hat
    mean_cal = mean_est - b_floor
    reject_cal = np.abs(mean_cal) > tcrit * se_hat
    cov_cal = np.abs(mean_cal - delta_bio) <= tcrit * se_hat

    def rate_se(x: np.ndarray) -> tuple[float, float]:
        r = float(np.mean(x))
        return r, math.sqrt(max(r * (1.0 - r), 0.0) / B)

    rej, rej_se = rate_se(reject_unc)
    cov, cov_se = rate_se(cov_unc)
    rej_c, rej_c_se = rate_se(reject_cal)
    cov_c, cov_c_se = rate_se(cov_cal)
    emp_sd = float(np.std(mean_est, ddof=1))
    emp_se = emp_sd / math.sqrt(B)
    bias = float(np.mean(mean_est) - delta_bio)
    return {
        "delta_bio": delta_bio,
        "sigma_delta": sigma_delta,
        "epsilon_unmod": eps,
        "L": L,
        "k": k,
        "beta": beta,
        "P": P,
        "B": B,
        "bias_floor_cgf": b_floor,
        "bias_floor_half_var": ph["bias_half_var"],
        "per_patient_bias_mean": float(np.mean(b_i)),
        "per_patient_bias_sd": float(np.std(b_i, ddof=1)),
        "se_patient_model": se_patient,
        "se_mean_model": ph["se_mean"],
        "empirical_bias": bias,
        "empirical_sd_mean_est": emp_sd,
        "mc_se_mean_est": emp_se,
        "rmse": float(math.sqrt(np.mean((mean_est - delta_bio) ** 2))),
        "reject_rate_uncorrected": rej,
        "reject_rate_uncorrected_mc_se": rej_se,
        "coverage_uncorrected": cov,
        "coverage_uncorrected_mc_se": cov_se,
        "reject_rate_oracle_floor_corrected": rej_c,
        "reject_rate_oracle_floor_corrected_mc_se": rej_c_se,
        "coverage_oracle_floor_corrected": cov_c,
        "coverage_oracle_floor_corrected_mc_se": cov_c_se,
        "false_positive_rate_at_null": rej if delta_bio == 0.0 else None,
        "phase": ph["phase"],
        "p_min": -1 if not ph["p_min_feasible"] else ph["p_min"],
    }


def sim_scenarios() -> list[dict]:
    scenarios = []
    sid = 0
    for P in [2, 4, 6, 10, 20, 40]:
        for db in [0.0, 0.05, 0.10, 0.20]:
            for sg in [0.05, 0.15, 0.30, 0.50]:
                for eps in [0.0, 0.10]:
                    for L in [2e4, 1e5]:
                        k, beta = 4, 0.5
                        sid += 1
                        scenarios.append({
                            "scenario_id": sid, "P": P, "delta_bio": db,
                            "sigma_delta": sg, "epsilon_unmod": eps,
                            "L": L, "k": k, "beta": beta,
                        })
    return scenarios


def scenario_key(s: dict) -> str:
    return f"db={s['delta_bio']}|sg={s['sigma_delta']}|eps={s['epsilon_unmod']}|L={s['L']}|k={s['k']}|beta={s['beta']}|P={s['P']}|B=200"


def run_small_p_sweep(p: np.ndarray) -> tuple[pd.DataFrame, dict]:
    CKPT.mkdir(parents=True, exist_ok=True)
    scenarios = sim_scenarios()
    done: dict[str, dict] = {}
    if CKPT_SIM.is_file():
        for line in CKPT_SIM.read_text(encoding="utf-8").splitlines():
            if line.strip():
                row = json.loads(line)
                done[scenario_key(row)] = row
    new_runs = 0
    with CKPT_SIM.open("a", encoding="utf-8") as fh:
        for s in scenarios:
            key = scenario_key(s)
            if key in done:
                continue
            row = simulate_scenario(
                p, s["delta_bio"], s["sigma_delta"], s["epsilon_unmod"],
                s["L"], s["k"], s["beta"], s["P"], B=200,
            )
            row["scenario_id"] = s["scenario_id"]
            done[key] = row
            fh.write(json.dumps(row, sort_keys=True) + "\n")
            fh.flush()
            new_runs += 1
    rows = [done[scenario_key(s)] | {"scenario_id": s["scenario_id"]} for s in scenarios]
    df = pd.DataFrame(rows).sort_values("scenario_id").reset_index(drop=True)
    summary = {
        "n_scenarios": int(len(df)),
        "B_per_scenario": 200,
        "newly_run": new_runs,
        "resumed_from_checkpoint": int(len(scenarios) - new_runs),
        "checkpoint_file": str(CKPT_SIM.relative_to(ROOT)),
        "mc_se_present_on_rates": True,
        "sim_model": "per-patient centered log-normal dissociation shift with exact CGF bias + normal-approximation sampling noise",
        "tau_bio": TAU_BIO,
    }
    return df, summary


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    CKPT.mkdir(parents=True, exist_ok=True)
    p, panel = load_panel_profile()

    bench, bench_summary = ensure_methods_benchmark()
    grid, grid_summary = phase_grid(p, bench)
    grid.to_csv(OUT / "phase_diagram_grid.csv", index=False)
    frontier, frontier_summary = design_frontier(p, bench)
    frontier.to_csv(OUT / "design_frontier_pmin.csv", index=False)

    sim, sim_summary = run_small_p_sweep(p)
    # Preserve the legacy small-P phase MC validation table under its new name.
    sim.to_csv(OUT / "sim_phase_mc_validation.csv", index=False)
    # Keep a byte-identical legacy alias for older readers.
    shutil.copyfile(OUT / "sim_phase_mc_validation.csv", OUT / "sim_inference_summary.csv")

    methods = {
        "utc": utc_now(),
        "wp": "WP-V2-2",
        "engine": "python_fallback",
        "gene_profile": {
            "n_genes": G,
            "source": "mean CP10K across GSE111065 samples for the 40-gene panel (profile weights only; no biological validation claim)",
            "panel_csv": str(PANEL_CSV.relative_to(ROOT)),
            "p_gene_min": float(p.min()), "p_gene_max": float(p.max()),
        },
        "model": {
            "tau_bio": TAU_BIO,
            "L_base": L_BASE,
            "axes": {
                "delta_bio": DELTA_BIO_GRID,
                "sigma_delta": SIGMA_GRID,
                "pi_delta": PI_GRID,
                "k": K_GRID,
                "beta": BETA_GRID,
                "N_single": N_SINGLE_GRID,
                "gamma_1": GAMMA1_GRID,
                "P": P_GRID,
            },
            "full_factorial": {
                "expected_grid_rows": int(EXPECTED_GRID_ROWS),
                "expected_unique_non_P_configurations": int(EXPECTED_FRONTIER_ROWS),
                "non_P_axes": NON_P_AXES,
                "arithmetic": (
                    "5 delta_bio x 5 sigma_delta x 3 pi_delta x 3 k x 3 beta x "
                    "3 N_single x 3 gamma_1 = 6,075 unique non-P configurations; "
                    "x 6 P values = 36,450 full-factorial grid rows"
                ),
                "spec_count_discrepancy_resolution": (
                    "The audit specification quoted 14,580 unique non-P "
                    "configurations, which is inconsistent with its own enumerated "
                    "axes (product = 6,075). We implement the enumerated axes "
                    "exactly, verify 6,075 unique non-P rows (36,450 grid rows), "
                    "and document the discrepancy here rather than fabricating "
                    "rows or duplicating configurations."
                ),
            },
            "retention": "retention = min(k ** (beta - 1.0), 1.0); N_single is not used as a retention proxy",
            "L_eff": "L_eff = L_base * k ** beta",
            "finite_hull_sampling_variance": (
                "se_sampling^2 = (G-1)/L_eff * (1 + 1/N_single); N_single enters only "
                "through this finite-hull 1/N_single scaling"
            ),
            "CGF_bias": "b(delta)=log sum_g p_g exp(delta_g) - sum_g p_g delta_g, delta=canonical_delta(p,sigma_delta)*sqrt(pi_delta)",
            "B_half_var": "0.5*pi_delta*sigma_delta^2 (exact required small-shift formula)",
            "se_sampling_per_patient": "sqrt((G-1)/L_eff * (1 + 1/N_single))",
            "se_patient": "sqrt(se_sampling^2 + tau_bio^2)",
            "se_mean": "se_patient/sqrt(P)",
            "empirical_type1_integration": {
                "source_csv": "sim_inference_methods_benchmark.csv",
                "alpha": EMPIRICAL_TYPE1_ALPHA,
                "method": "student_t (primary two-sided)",
                "shift": 0.0,
                "gamma1_scenario_map": {str(k_): v_ for k_, v_ in GAMMA1_SCENARIO.items()},
                "P60_rule": "P=60 is clamped to the largest benchmarked small-P value P=30 and documented; no unbenchmarked P=60 Type I error is fabricated",
                "threshold": EMPIRICAL_TYPE1_CRIT,
            },
            "p_min_definition": (
                "smallest P>=2 achieving 80% two-sided power at alpha=0.05 to detect "
                "d_eff=delta_bio-bias; -1 if infeasible"
            ),
            "design_frontier_p_min_definition": (
                "P is collapsed out; each unique non-P configuration appears once. "
                "p_min is the smallest P in P_GRID with analytic power >= 0.80 and "
                "empirical small-P Type I <= 0.075 from sim_inference_methods_benchmark.csv"
            ),
            "phases": {
                "PHASE_I_BIAS_WALL": "d_eff <= 0",
                "PHASE_II_STAT_OR_ATTRITION": "d_eff>0 and (P<p_min or retention<0.50 or empirical_type1>0.075)",
                "PHASE_III_IDENTIFIABLE": "d_eff>0 and P>=p_min and retention>=0.50 and empirical_type1<=0.075",
            },
            "design_frontier_statuses": {
                "FRONTIER_PMIN": "d_eff>0, retention>=0.50, and a grid P satisfies both power>=0.80 and empirical Type I<=0.075",
                "ATTRITION_WALL_RETENTION_LT_0.50": "d_eff>0 but retention<0.50",
                "STAT_WALL_EMPIRICAL_TYPE1_GT_0.075": "power>=0.80 is attainable but every such grid P fails the empirical Type I guard",
                "STAT_WALL_POWER_LT_0.80_AT_P60": "d_eff>0 and retention>=0.50 but even P=60 has analytic power<0.80",
                "INFEASIBLE_BIAS_WALL": "d_eff<=0",
            },
        },
        "grid_summary": grid_summary,
        "frontier_summary": frontier_summary,
        "sim_phase_mc_validation_summary": sim_summary,
        "legacy_alias": {
            "sim_phase_mc_validation.csv": "preserved legacy small-P phase MC validation (384 rows, B=200)",
            "sim_inference_summary.csv": "byte-identical legacy alias of sim_phase_mc_validation.csv",
        },
        "methods_benchmark_summary": bench_summary,
        "computational_reductions": [
            "Full factorial phase grid (5 delta_bio x 5 sigma_delta x 3 pi_delta x 3 k x 3 beta x 3 N_single x 3 gamma_1 x 6 P = 36,450 rows) is evaluated analytically using the exact CGF bias, retention=min(k**(beta-1),1), and finite-hull variance (1+1/N_single).",
            "Design frontier collapses P out: 6,075 unique non-P configurations (product of the seven non-P axes) each appear once and report the minimum grid P satisfying power>=0.80 and empirical Type I<=0.075. The specification's quoted 14,580 count is arithmetically inconsistent with the listed axes and is resolved/documented as 6,075 without fabricating rows.",
            "Small-P method calibration uses 7 methods x 7 scenarios x 5 P x 4 shifts = 980 rows with 2,000 replicates per condition and per-scenario checkpoints.",
            "Legacy phase Monte Carlo validation (384 scenarios, B=200) is preserved under sim_phase_mc_validation.csv.",
        ],
    }
    (OUT / "wp_v2_2_methods.json").write_text(json.dumps(methods, indent=2), encoding="utf-8")

    g0 = bench[(bench.scenario == "gaussian") & (bench["shift"] == 0.0) & (bench.method == "student_t")]
    shifted = {
        int(P): bench[(bench.scenario == "shifted_exp_pos") & (bench.P == P)
                      & (bench["shift"] == 0.0) & (bench.method == "student_t")].iloc[0]
        for P in [6, 10]
    }
    checks = [
        len(grid) == EXPECTED_GRID_ROWS == 36450
        and len(frontier) == EXPECTED_FRONTIER_ROWS == 6075
        and EXPECTED_GRID_ROWS // len(P_GRID) == 6075
        and "14,580" in methods["model"]["full_factorial"]["spec_count_discrepancy_resolution"]
        and "6,075" in methods["model"]["full_factorial"]["spec_count_discrepancy_resolution"],
        len(sim) == 384,
        len(bench) == 980,
        set(grid["P"]) == set(P_GRID),
        set(np.round(grid["delta_bio"].astype(float), 8)) == set(DELTA_BIO_GRID),
        set(np.round(grid["sigma_delta"].astype(float), 8)) == set(SIGMA_GRID),
        set(np.round(grid["pi_delta"].astype(float), 8)) == set(PI_GRID),
        set(grid["k"].astype(int)) == set(K_GRID),
        set(np.round(grid["beta"].astype(float), 8)) == set(BETA_GRID),
        set(grid["N_single"]) == set(N_SINGLE_GRID),
        set(grid["gamma_1"].astype(float)) == set(GAMMA1_GRID),
        "P" not in frontier.columns
        and not frontier.duplicated(subset=NON_P_AXES).any()
        and len(frontier[NON_P_AXES].drop_duplicates()) == len(frontier) == 6075,
        bool(np.allclose(grid["B_half_var"], 0.5 * grid["pi_delta"] * grid["sigma_delta"] ** 2, atol=1e-15, rtol=0)),
        bool(np.allclose(grid["retention"], np.minimum(grid["k"].astype(float) ** (grid["beta"].astype(float) - 1.0), 1.0), atol=0, rtol=0)),
        bool(np.allclose(grid["L_eff"], L_BASE * grid["k"].astype(float) ** grid["beta"].astype(float), atol=0, rtol=0)),
        bool(np.allclose(grid["finite_hull_variance_factor"], 1.0 + 1.0 / grid["N_single"].astype(float), atol=0, rtol=0)),
        bool(np.allclose(grid["se_sampling"] ** 2,
                         (G - 1.0) / grid["L_eff"] * (1.0 + 1.0 / grid["N_single"].astype(float)),
                         atol=1e-18, rtol=1e-15)),
        bool(((grid["phase"] == "PHASE_III_IDENTIFIABLE") & grid["empirical_type1_gt_0_075"]).sum() == 0),
        bool(((g0["reject_rate"] - 0.05).abs() <= 3.0 * g0["mc_se"]).all()),
        bool(((g0["ci_coverage_at_0"] - 0.95).abs() <= 3.0 * g0["mc_se"]).all()),
        bool(g0["mc_se"].max() <= 0.0055),
        all(
            shifted[P]["reject_rate"] > 0.085
            and shifted[P]["reject_left"] > 2.0 * shifted[P]["reject_right"]
            for P in (6, 10)
        ),
        bool((bench["reject_left"] + bench["reject_right"] - bench["reject_rate"]).abs().max() <= 1e-4),
        set(grid["phase"]).issubset({"PHASE_I_BIAS_WALL", "PHASE_II_STAT_OR_ATTRITION", "PHASE_III_IDENTIFIABLE"}),
        bool((grid["bias_cgf"] >= -1e-12).all()),
        int((grid["phase"] == "PHASE_I_BIAS_WALL").sum()) == 9720
        and int((grid["phase"] == "PHASE_II_STAT_OR_ATTRITION").sum()) == 13396
        and int((grid["phase"] == "PHASE_III_IDENTIFIABLE").sum()) == 13334,
        int(frontier["design_feasible"].sum()) == 3402
        and int((frontier["design_status"] == "INFEASIBLE_BIAS_WALL").sum()) == 1620
        and int((frontier["design_status"] == "ATTRITION_WALL_RETENTION_LT_0.50").sum()) == 495
        and int((frontier["design_status"] == "STAT_WALL_POWER_LT_0.80_AT_P60").sum()) == 558,
        bool(((frontier["p_min"] > 0)
              == frontier["p_min_feasible"].astype(bool)).all()),
        bool((frontier.loc[frontier["p_min"] > 0, "power_at_pmin"] >= POWER_TARGET - 1e-12).all()),
        bool((frontier.loc[frontier["p_min"] > 0, "empirical_type1_at_pmin"] <= EMPIRICAL_TYPE1_CRIT + 1e-12).all()),
    ]
    print(json.dumps({
        "wp": "WP-V2-2",
        "grid_rows": len(grid),
        "frontier_rows": len(frontier),
        "unique_non_P_configurations": len(frontier),
        "sim_rows": len(sim),
        "methods_benchmark_rows": len(bench),
        "grid_phase_counts": grid_summary["phase_counts"],
        "empirical_type1_gt_0_075_rows": grid_summary["empirical_type1_gt_0_075_rows"],
        "frontier_status": frontier_summary["design_status_counts"],
        "sim_new_runs": sim_summary["newly_run"],
        "checks": f"{sum(checks)}/{len(checks)}",
    }, indent=2))
    if all(checks):
        wp_state.append_log(
            "WP-V2-2 | python3 scripts/celluquence_v2/py_bridge/run_wp_v2_2.py | exit=0 | "
            f"grid={len(grid)} frontier={len(frontier)} sim={len(sim)} methods_bench={len(bench)} | engine=python_fallback"
        )
    return 0 if all(checks) else 1


if __name__ == "__main__":
    raise SystemExit(main())
