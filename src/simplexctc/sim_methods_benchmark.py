#!/usr/bin/env python3
"""Small-P inference-method benchmark for Celluquence v2 (FIX 2).

This module is simulation-only.  It compares seven one-sample location tests
on seven deliberately adversarial synthetic scenarios at small patient counts.
Nothing here is biological or clinical validation evidence.

Required contract
-----------------
* methods: student_t, johnson_hall_t, exact_sign, exact_sign_flip,
  studentized_boot_t, yuen_trimmed_t, ivw_unequal_mp
* scenarios: gaussian, shifted_exp_pos, shifted_exp_neg, bounded_skewed_beta,
  heavy_t3, contaminated_outlier, unequal_mp_heteroscedastic
* P in {6, 10, 15, 20, 30}; shift in {0.0, 0.5, 0.8, 1.2}; n_reps = 2000
* exact sign-flip enumeration for P <= 14, Monte Carlo (>= 2000 flips) above
* studentized bootstrap with n_boot = 999
* per-scenario checkpoint files (resumable)
"""
from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results" / "reproduced" / "pipeline"
CKPT = OUT / "checkpoints" / "wp_v2_2_methods_benchmark"

METHODS = [
    "student_t",
    "johnson_hall_t",
    "exact_sign",
    "exact_sign_flip",
    "studentized_boot_t",
    "yuen_trimmed_t",
    "ivw_unequal_mp",
]
SCENARIOS = [
    "gaussian",
    "shifted_exp_pos",
    "shifted_exp_neg",
    "bounded_skewed_beta",
    "heavy_t3",
    "contaminated_outlier",
    "unequal_mp_heteroscedastic",
]
P_GRID = [6, 10, 15, 20, 30]
SHIFTS = [0.0, 0.5, 0.8, 1.2]
N_REPS = 2000
ALPHA = 0.05
BOOT_B = 999
SIGNFLIP_B = 2000
SIGNFLIP_EXACT_MAX_P = 14
BETA_BOUND = 7.9715
BETA_A, BETA_B = 2.0, 5.0
CONTAMINATION_SD = 4.0
SEED = 20261219
BENCHMARK_CONTRACT_VERSION = "WP-V2-2-METHODS-v2.2-FIX4-SIGNFLIP-CI-NOT-DERIVED"

# Actual GSE111065 exploratory lineage counts (45 frozen pairs, 7 lineages).
# These are used only as simulation weights, never as biological validation.
M_P = {
    "Br11": 2,
    "Br16": 29,
    "Br39": 1,
    "Br57": 1,
    "Br61": 3,
    "Brx50": 1,
    "LM2": 8,
}
M_P_VECTOR = np.asarray([M_P[k] for k in sorted(M_P)], dtype=np.float64)
M_P_TOTAL = float(M_P_VECTOR.sum())
LINEAGES = sorted(M_P)


def stable_seed(*parts) -> int:
    key = "|".join(str(x) for x in parts)
    return int(hashlib.sha256(key.encode("utf-8")).hexdigest()[:8], 16)


def scenario_location(scenario: str) -> float:
    """Baseline location removed before testing (null mean = 0 after centring)."""
    if scenario in {"gaussian", "heavy_t3", "contaminated_outlier", "unequal_mp_heteroscedastic"}:
        return 0.0
    if scenario == "shifted_exp_pos":
        return 2.0
    if scenario == "shifted_exp_neg":
        return -2.0
    if scenario == "bounded_skewed_beta":
        # X = BETA_BOUND * (2 Beta(a,b) - 1), support exactly [-B, B].
        return float(BETA_BOUND * (2.0 * BETA_A / (BETA_A + BETA_B) - 1.0))
    raise ValueError(scenario)


def generate_scenario(
    scenario: str, P: int, shift: float, n_reps: int = N_REPS, seed: int = SEED,
) -> tuple[np.ndarray, np.ndarray | None]:
    """Return centred observations (n_reps x P) and optional lineage labels."""
    rng = np.random.default_rng(stable_seed("WP-V2-2-METHODS", scenario, P, shift, seed))
    loc = scenario_location(scenario)
    labels: np.ndarray | None = None
    if scenario == "gaussian":
        x = rng.normal(0.0, 1.0, size=(n_reps, P))
    elif scenario == "shifted_exp_pos":
        # X = 2 + (Exp(1) - 1); location 2 is removed before testing.
        x = rng.exponential(1.0, size=(n_reps, P)) - 1.0
    elif scenario == "shifted_exp_neg":
        # Mirror image: X = -2 - (Exp(1) - 1).
        x = 1.0 - rng.exponential(1.0, size=(n_reps, P))
    elif scenario == "bounded_skewed_beta":
        x = BETA_BOUND * (2.0 * rng.beta(BETA_A, BETA_B, size=(n_reps, P)) - 1.0) - loc
    elif scenario == "heavy_t3":
        x = rng.standard_t(3.0, size=(n_reps, P)) / math.sqrt(3.0)
    elif scenario == "contaminated_outlier":
        x = rng.normal(0.0, 1.0, size=(n_reps, P))
        bad = rng.integers(0, P, size=n_reps)
        x[np.arange(n_reps), bad] += CONTAMINATION_SD
    elif scenario == "unequal_mp_heteroscedastic":
        probs = M_P_VECTOR / M_P_TOTAL
        labels = rng.choice(len(M_P_VECTOR), size=(n_reps, P), p=probs)
        sd = 1.0 / np.sqrt(M_P_VECTOR[labels])
        x = rng.normal(0.0, sd)
    else:
        raise ValueError(scenario)
    x = x + float(shift)
    return x, labels


def _valid_result(
    est: np.ndarray, lo: np.ndarray, hi: np.ndarray, p: np.ndarray,
    ci_available: bool = True,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    valid = np.isfinite(est) & np.isfinite(p)
    if ci_available:
        valid = valid & np.isfinite(lo) & np.isfinite(hi)
    return est, lo, hi, p, valid


def _summarise(
    scenario: str, P: int, shift: float, method: str,
    est: np.ndarray, lo: np.ndarray, hi: np.ndarray, p: np.ndarray, valid: np.ndarray,
    ci_available: bool = True,
) -> dict:
    n_valid = int(valid.sum())
    if n_valid == 0:
        return {
            "scenario": scenario, "P": int(P), "shift": float(shift), "method": method,
            "n_valid_reps": 0, "reject_rate": float("nan"), "mc_se": float("nan"),
            "reject_left": float("nan"), "reject_right": float("nan"),
            "ci_coverage_at_0": float("nan"), "median_ci_width": float("nan"),
            "invalid_rate": 1.0, "ci_available": bool(ci_available),
            "ci_status": ("AVAILABLE" if ci_available else
                          "NOT_DERIVED_SIGN_FLIP_PERMUTATION_CI_UNAVAILABLE"),
        }
    est_v, lo_v, hi_v, p_v = est[valid], lo[valid], hi[valid], p[valid]
    reject = p_v < ALPHA
    left = reject & (est_v < 0.0)
    right = reject & (est_v >= 0.0)
    rate = float(reject.mean())
    if ci_available:
        coverage = float(((lo_v <= 0.0) & (hi_v >= 0.0)).mean())
        width = float(np.median(hi_v - lo_v))
    else:
        coverage = float("nan")
        width = float("nan")
    return {
        "scenario": scenario, "P": int(P), "shift": float(shift), "method": method,
        "n_valid_reps": n_valid,
        "reject_rate": rate,
        "mc_se": float(math.sqrt(max(rate * (1.0 - rate), 0.0) / n_valid)),
        "reject_left": float(left.mean()),
        "reject_right": float(right.mean()),
        "ci_coverage_at_0": coverage,
        "median_ci_width": width,
        "invalid_rate": float(1.0 - n_valid / len(p)),
        "ci_available": bool(ci_available),
        "ci_status": ("AVAILABLE" if ci_available else
                      "NOT_DERIVED_SIGN_FLIP_PERMUTATION_CI_UNAVAILABLE"),
    }


def _t_ci(mean: np.ndarray, se: np.ndarray, df: int) -> tuple[np.ndarray, np.ndarray]:
    crit = float(stats.t.ppf(1.0 - ALPHA / 2.0, df=df))
    return mean - crit * se, mean + crit * se


def _student_t(x: np.ndarray) -> dict:
    P = x.shape[1]
    mean = x.mean(axis=1)
    sd = x.std(axis=1, ddof=1)
    se = sd / math.sqrt(P)
    with np.errstate(divide="ignore", invalid="ignore"):
        tstat = mean / se
        p = 2.0 * stats.t.sf(np.abs(tstat), df=P - 1)
    lo, hi = _t_ci(mean, se, P - 1)
    return _pack(mean, lo, hi, p)


def _johnson_hall_t(x: np.ndarray) -> dict:
    P = x.shape[1]
    mean = x.mean(axis=1)
    sd = x.std(axis=1, ddof=1)
    se = sd / math.sqrt(P)
    with np.errstate(divide="ignore", invalid="ignore"):
        tstat = mean / se
        skew = stats.skew(x, axis=1, bias=False)
        corr = skew / (6.0 * math.sqrt(P)) * (1.0 + 2.0 * tstat * tstat)
        t_jh = tstat + corr
        p = 2.0 * stats.t.sf(np.abs(t_jh), df=P - 1)
        lo, hi = _t_ci(mean + corr * se, se, P - 1)
    return _pack(mean, lo, hi, p)


def _exact_sign(x: np.ndarray) -> dict:
    n = x.shape[1]
    pos = (x > 0.0).sum(axis=1)
    neg = (x < 0.0).sum(axis=1)
    k = np.minimum(pos, neg)
    p = np.minimum(1.0, 2.0 * stats.binom.cdf(k, n, 0.5))
    # Distribution-free order-statistic CI for the median (conservative >= 95%).
    r = 1
    for cand in range(1, n // 2 + 1):
        if 2.0 * stats.binom.cdf(cand - 1, n, 0.5) <= ALPHA:
            r = cand
        else:
            break
    s = np.sort(x, axis=1)
    lo = s[:, r - 1]
    hi = s[:, n - r]
    return _pack(x.mean(axis=1), lo, hi, p)


def _sign_flip_pvalues(x: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    n_reps, P = x.shape
    obs = x.sum(axis=1)
    p = np.empty(n_reps, dtype=np.float64)
    if P <= SIGNFLIP_EXACT_MAX_P:
        codes = np.arange(1 << P, dtype=np.uint32)
        signs = (((codes[:, None] >> np.arange(P, dtype=np.uint32)) & 1).astype(np.float64) * 2.0 - 1.0)
        flipped = x @ signs.T
        p[:] = (np.abs(flipped) >= np.abs(obs)[:, None] - 1e-12).mean(axis=1)
        return p
    # Monte Carlo sign flips; 2000 flips per replicate, chunked for memory.
    chunk = max(1, min(50, int(2_000_000 / (SIGNFLIP_B * P))))
    for start in range(0, n_reps, chunk):
        stop = min(n_reps, start + chunk)
        xc = x[start:stop]
        signs = rng.integers(0, 2, size=(stop - start, SIGNFLIP_B, P), dtype=np.int8)
        signs = signs.astype(np.float64) * 2.0 - 1.0
        flipped = np.einsum("rbp,rp->rb", signs, xc, optimize=True)
        p[start:stop] = (np.abs(flipped) >= np.abs(obs[start:stop])[:, None] - 1e-12).mean(axis=1)
    return p


def _exact_sign_flip(x: np.ndarray, seed: int) -> dict:
    """Exact/Monte-Carlo sign-flip test with deliberately undefined CI.

    The sign-flip p-value is well-defined, but this benchmark does not derive a
    sign-flip permutation confidence interval.  Copying Student-t endpoints
    would be a tautological CI, so ``ci_coverage_at_0`` and
    ``median_ci_width`` are honestly reported as NaN for this method.
    """
    P = x.shape[1]
    rng = np.random.default_rng(seed)
    p = _sign_flip_pvalues(x, rng)
    mean = x.mean(axis=1)
    nan = np.full_like(mean, np.nan, dtype=np.float64)
    return _pack(mean, nan, nan, p, ci_available=False)


def _studentized_boot_t(x: np.ndarray, seed: int) -> dict:
    n_reps, P = x.shape
    rng = np.random.default_rng(seed)
    mean = x.mean(axis=1)
    se = x.std(axis=1, ddof=1) / math.sqrt(P)
    with np.errstate(divide="ignore", invalid="ignore"):
        t_obs = mean / se
    p = np.full(n_reps, np.nan, dtype=np.float64)
    lo = np.full(n_reps, np.nan, dtype=np.float64)
    hi = np.full(n_reps, np.nan, dtype=np.float64)
    chunk = max(1, min(50, int(2_000_000 / (BOOT_B * P))))
    for start in range(0, n_reps, chunk):
        stop = min(n_reps, start + chunk)
        xc = x[start:stop]
        idx = rng.integers(0, P, size=(stop - start, BOOT_B, P))
        boot = np.take_along_axis(xc[:, None, :], idx, axis=2)
        bmean = boot.mean(axis=2)
        bsd = boot.std(axis=2, ddof=1)
        bse = bsd / math.sqrt(P)
        with np.errstate(divide="ignore", invalid="ignore"):
            tstar = (bmean - mean[start:stop, None]) / bse
        valid_b = np.isfinite(tstar)
        cnt = valid_b.sum(axis=1)
        with np.errstate(invalid="ignore"):
            left_tail = np.where(valid_b, tstar <= t_obs[start:stop, None], False).sum(axis=1) / np.maximum(cnt, 1)
            right_tail = np.where(valid_b, tstar >= t_obs[start:stop, None], False).sum(axis=1) / np.maximum(cnt, 1)
            p[start:stop] = np.minimum(1.0, 2.0 * np.minimum(left_tail, right_tail))
            q025 = np.nanpercentile(np.where(valid_b, tstar, np.nan), 2.5, axis=1)
            q975 = np.nanpercentile(np.where(valid_b, tstar, np.nan), 97.5, axis=1)
            lo[start:stop] = mean[start:stop] - q975 * se[start:stop]
            hi[start:stop] = mean[start:stop] - q025 * se[start:stop]
    return _pack(mean, lo, hi, p)


def _yuen_trimmed_t(x: np.ndarray, trim_prop: float = 0.20) -> dict:
    n_reps, P = x.shape
    g = int(math.floor(trim_prop * P))
    h = P - 2 * g
    s = np.sort(x, axis=1)
    tm = s[:, g:P - g].mean(axis=1)
    w = s.copy()
    if g > 0:
        w[:, :g] = s[:, g:g + 1]
        w[:, P - g:] = s[:, P - g - 1:P - g]
    sw2 = w.var(axis=1, ddof=1)
    se = np.sqrt(np.maximum((P - 1) * sw2 / (h * (h - 1)), 0.0))
    with np.errstate(divide="ignore", invalid="ignore"):
        tstat = tm / se
        p = 2.0 * stats.t.sf(np.abs(tstat), df=h - 1)
    lo, hi = _t_ci(tm, se, h - 1)
    return _pack(tm, lo, hi, p)


def _ivw_unequal_mp(x: np.ndarray, labels: np.ndarray | None) -> dict:
    n_reps, P = x.shape
    if labels is None:
        weights = np.ones_like(x, dtype=np.float64)
    else:
        weights = M_P_VECTOR[labels].astype(np.float64)
    sw = weights.sum(axis=1)
    mu = (weights * x).sum(axis=1) / sw
    resid2 = (x - mu[:, None]) ** 2
    # HC0 sandwich variance for the weighted mean under variance ~ 1/w,
    # with the usual P/(P-1) small-sample correction (reduces exactly to the
    # one-sample t variance when all weights are equal).
    hc0 = (weights ** 2 * resid2).sum(axis=1) / (sw ** 2)
    se = np.sqrt(np.maximum(hc0 * (float(P) / float(P - 1)), 0.0))
    n_eff = sw ** 2 / (weights ** 2).sum(axis=1)
    df = np.maximum(n_eff - 1.0, 1.0)
    with np.errstate(divide="ignore", invalid="ignore"):
        tstat = mu / se
        p = 2.0 * stats.t.sf(np.abs(tstat), df=df)
    crit = stats.t.ppf(1.0 - ALPHA / 2.0, df=df)
    lo = mu - crit * se
    hi = mu + crit * se
    return _pack(mu, lo, hi, p)


def _pack(est, lo, hi, p, ci_available: bool = True):
    est, lo, hi, p, valid = _valid_result(
        np.asarray(est, dtype=np.float64), np.asarray(lo, dtype=np.float64),
        np.asarray(hi, dtype=np.float64), np.asarray(p, dtype=np.float64),
        ci_available=ci_available,
    )
    return {"est": est, "lo": lo, "hi": hi, "p": p, "valid": valid,
            "ci_available": bool(ci_available)}


def evaluate_condition(scenario: str, P: int, shift: float) -> list[dict]:
    x, labels = generate_scenario(scenario, P, shift)
    rng_seed = stable_seed("WP-V2-2-METHODS", scenario, P, shift, "method-rng", SEED)
    raw = {
        "student_t": _student_t(x),
        "johnson_hall_t": _johnson_hall_t(x),
        "exact_sign": _exact_sign(x),
        "exact_sign_flip": _exact_sign_flip(x, rng_seed + 1),
        "studentized_boot_t": _studentized_boot_t(x, rng_seed + 2),
        "yuen_trimmed_t": _yuen_trimmed_t(x),
        "ivw_unequal_mp": _ivw_unequal_mp(x, labels),
    }
    return [
        _summarise(scenario, P, shift, method, **raw[method]) for method in METHODS
    ]


def _checkpoint_path(scenario: str) -> Path:
    return CKPT / f"{scenario}.jsonl"


def _load_checkpoint(scenario: str) -> dict[tuple[int, float, str], dict]:
    path = _checkpoint_path(scenario)
    done: dict[tuple[int, float, str], dict] = {}
    if path.is_file():
        for line in path.read_text(encoding="utf-8").splitlines():
            if line.strip():
                row = json.loads(line)
                if row.get("contract_version") != BENCHMARK_CONTRACT_VERSION:
                    continue
                done[(int(row["P"]), float(row["shift"]), str(row["method"]))] = row
    return done


def _rewrite_checkpoint(scenario: str, done: dict[tuple[int, float, str], dict]) -> None:
    path = _checkpoint_path(scenario)
    if not path.is_file():
        return
    stale = any(
        (not line.strip()) or json.loads(line).get("contract_version") != BENCHMARK_CONTRACT_VERSION
        for line in path.read_text(encoding="utf-8").splitlines()
        if line.strip()
    )
    if stale:
        path.write_text(
            "".join(json.dumps(row, sort_keys=True) + "\n" for row in done.values()),
            encoding="utf-8",
        )


def run_scenario(scenario: str) -> list[dict]:
    CKPT.mkdir(parents=True, exist_ok=True)
    path = _checkpoint_path(scenario)
    done = _load_checkpoint(scenario)
    _rewrite_checkpoint(scenario, done)
    with path.open("a", encoding="utf-8") as fh:
        for P in P_GRID:
            for shift in SHIFTS:
                keys = [(P, float(shift), m) for m in METHODS]
                if all(k in done for k in keys):
                    continue
                for row in evaluate_condition(scenario, P, shift):
                    row["contract_version"] = BENCHMARK_CONTRACT_VERSION
                    key = (int(row["P"]), float(row["shift"]), str(row["method"]))
                    done[key] = row
                    fh.write(json.dumps(row, sort_keys=True) + "\n")
                fh.flush()
    return [done[(P, float(s), m)] for P in P_GRID for s in SHIFTS for m in METHODS]


def run_benchmark(workers: int = 4) -> tuple[pd.DataFrame, dict]:
    """Run all scenarios, resuming per-scenario checkpoints, then combine."""
    CKPT.mkdir(parents=True, exist_ok=True)
    results: dict[str, list[dict]] = {}
    try:
        from concurrent.futures import ProcessPoolExecutor
        import multiprocessing as mp

        ctx = mp.get_context("fork")
        with ProcessPoolExecutor(max_workers=workers, mp_context=ctx) as ex:
            futs = {sc: ex.submit(run_scenario, sc) for sc in SCENARIOS}
            for sc, fut in futs.items():
                results[sc] = fut.result()
    except Exception:
        for sc in SCENARIOS:
            results[sc] = run_scenario(sc)
    rows = [row for sc in SCENARIOS for row in results[sc]]
    df = pd.DataFrame(rows)
    expected = len(SCENARIOS) * len(P_GRID) * len(SHIFTS) * len(METHODS)
    if len(df) != expected:
        raise RuntimeError(f"benchmark row mismatch: {len(df)} != {expected}")
    df = df.sort_values(["scenario", "P", "shift", "method"]).reset_index(drop=True)
    summary = {
        "n_rows": int(len(df)),
        "contract_version": BENCHMARK_CONTRACT_VERSION,
        "n_scenarios": len(SCENARIOS),
        "n_methods": len(METHODS),
        "P_grid": P_GRID,
        "shift_grid": SHIFTS,
        "n_reps": N_REPS,
        "alpha": ALPHA,
        "studentized_boot_n_boot": BOOT_B,
        "sign_flip_exact_max_P": SIGNFLIP_EXACT_MAX_P,
        "sign_flip_mc_flips": SIGNFLIP_B,
        "exact_sign_flip_ci_status": (
            "NOT_DERIVED: exact sign-flip p-values are used for testing; no sign-flip "
            "permutation confidence interval is fabricated or copied from Student-t. "
            "ci_coverage_at_0 and median_ci_width are NaN for exact_sign_flip rows."
        ),
        "checkpoint_dir": str(CKPT.relative_to(ROOT)),
        "scenario_location_removed_before_test": {
            sc: scenario_location(sc) for sc in SCENARIOS
        },
        "m_p_actual_gse111065": {k: int(v) for k, v in M_P.items()},
        "ci_coverage_at_0_definition": (
            "fraction of available 95% CIs for the centred mean that contain 0; "
            "NaN for exact_sign_flip because no sign-flip CI is derived"
        ),
        "reject_direction_definition": "left if rejected and estimated location < 0, right otherwise",
        "note": "simulation-only method calibration; no biological/clinical validation claim",
    }
    return df, summary
