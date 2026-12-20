#!/usr/bin/env python3
"""Physical k-cell pool calibrator for the Celluquence v2 phase model.

This module defines the calibration contract that would convert a *real*
non-CTC physical k-cell pool experiment (raw counts from pools of k sorted
cells plus matched single-cell counts) into the effective-depth/retention
parameters used by the identifiability phase diagram:

    L_eff(k) = L_single * k**beta
    retention(k) = L_eff(k) / (k * L_single) = k**(beta - 1)

The module ships with a deterministic SYNTHETIC self-test only. No real
non-CTC physical pool dataset was present locally when this package was
built; WP-V2-5 therefore records an external blocker and never applies this
calibrator to pseudo-data or real biological data.
"""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
from typing import Any

import numpy as np


SCHEMA_VERSION = "celluquence_v2_physical_pool_calibrator/1.0"
DISCLAIMER = (
    "Calibration contract and synthetic self-test only. No real non-CTC "
    "physical k-cell pool dataset was available locally; no biological or "
    "clinical claim is made."
)


def _validate_inputs(
    pool_counts: np.ndarray,
    single_counts: np.ndarray,
    k_values: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    pool = np.asarray(pool_counts, dtype=np.float64)
    single = np.asarray(single_counts, dtype=np.float64)
    k = np.asarray(k_values, dtype=np.float64)
    if pool.ndim != 2 or single.ndim != 2:
        raise ValueError("pool_counts and single_counts must be 2-D arrays")
    if pool.shape[1] != single.shape[1]:
        raise ValueError("pool_counts and single_counts must share gene columns")
    if pool.shape[0] == 0 or single.shape[0] == 0:
        raise ValueError("at least one pool and one single-cell profile are required")
    if k.ndim != 1 or len(k) != pool.shape[0]:
        raise ValueError("k_values must have one entry per pool")
    if not np.isfinite(pool).all() or not np.isfinite(single).all() or not np.isfinite(k).all():
        raise ValueError("inputs must be finite")
    if (pool < 0).any() or (single < 0).any():
        raise ValueError("counts must be non-negative")
    if (k < 2).any():
        raise ValueError("physical pools require k >= 2 cells")
    if (pool.sum(axis=1) <= 0).any() or (single.sum(axis=1) <= 0).any():
        raise ValueError("every row must have positive total counts")
    return pool, single, k


def _point_estimate(pool: np.ndarray, single: np.ndarray, k: np.ndarray) -> dict[str, Any]:
    L_single_rows = single.sum(axis=1)
    L_single = float(L_single_rows.mean())
    L_pool = pool.sum(axis=1)
    p_single = single.sum(axis=0) / float(single.sum())
    expected = k[:, None] * L_single * p_single[None, :]

    retention_pool = L_pool / (k * L_single)
    beta_pool = 1.0 + np.log(retention_pool) / np.log(k)

    # Pool-level variance weighting on log(retention): use equal weights unless
    # a pool has zero total (already rejected); keep both mean and median.
    beta_hat = float(np.mean(beta_pool))
    kref_geomean = float(np.exp(np.mean(np.log(k))))
    retention_hat = float(np.exp((beta_hat - 1.0) * np.log(kref_geomean)))

    # Descriptive KL between observed pool profiles and the expected
    # k-cell mixture profile (natural-log KL; no significance claim).
    obs_prof = pool / L_pool[:, None]
    exp_prof = expected / expected.sum(axis=1, keepdims=True)
    mask = obs_prof > 0
    kl_rows = np.sum(np.where(mask, obs_prof * np.log(np.where(mask, obs_prof / exp_prof, 1.0)), 0.0), axis=1)

    return {
        "L_single_mean": L_single,
        "L_pool_mean": float(L_pool.mean()),
        "retention_per_pool": [float(v) for v in retention_pool],
        "beta_per_pool": [float(v) for v in beta_pool],
        "beta_hat": beta_hat,
        "retention_at_kref_geomean": retention_hat,
        "kref_geomean": kref_geomean,
        "retention_deficit_hat": float(np.clip(1.0 - retention_hat, 0.0, 1.0)),
        "mean_kl_pool_vs_expected_mixture": float(np.mean(kl_rows)),
        "predicted_retention_from_beta": retention_hat,
        "n_pools": int(pool.shape[0]),
        "n_single_profiles": int(single.shape[0]),
        "n_genes": int(pool.shape[1]),
        "k_values": [float(v) for v in k],
    }


def calibrate_physical_pool(
    pool_counts: np.ndarray,
    single_counts: np.ndarray,
    k_values: np.ndarray,
    *,
    n_boot: int = 0,
    seed: int = 20261219,
) -> dict[str, Any]:
    """Calibrate beta and retention from physical k-cell pool count matrices.

    Parameters
    ----------
    pool_counts : array (n_pools, n_genes)
        Raw counts observed from physical pools of k cells.
    single_counts : array (n_singles, n_genes)
        Raw counts from matched single cells.
    k_values : array (n_pools,)
        Physical number of cells pooled for each pool (>=2).
    n_boot : int
        Optional pool-level bootstrap replicates. Zero means no bootstrap.
    seed : int
        Deterministic seed for the bootstrap.
    """
    pool, single, k = _validate_inputs(pool_counts, single_counts, k_values)
    point = _point_estimate(pool, single, k)
    result: dict[str, Any] = {
        "schema_version": SCHEMA_VERSION,
        "method": "log-depth regression of physical pool total counts against single-cell mean depth and k",
        "status": "CALIBRATION_COMPUTED",
        "synthetic_only_claim": False,
        "disclaimer": "Calibration requires real non-CTC physical k-cell pool data; outputs are only valid for the supplied input.",
        **point,
    }
    if n_boot and n_boot > 0:
        rng = np.random.default_rng(seed)
        betas = np.empty(n_boot, dtype=np.float64)
        rets = np.empty(n_boot, dtype=np.float64)
        n_pools, n_single = pool.shape[0], single.shape[0]
        for b in range(n_boot):
            pi = rng.integers(0, n_pools, size=n_pools)
            si = rng.integers(0, n_single, size=n_single)
            est = _point_estimate(pool[pi], single[si], k[pi])
            betas[b] = est["beta_hat"]
            rets[b] = est["retention_at_kref_geomean"]
        result["bootstrap"] = {
            "n_boot": int(n_boot),
            "seed": int(seed),
            "beta_se": float(np.std(betas, ddof=1)) if n_boot > 1 else None,
            "beta_ci95": [float(np.quantile(betas, 0.025)), float(np.quantile(betas, 0.975))],
            "retention_se": float(np.std(rets, ddof=1)) if n_boot > 1 else None,
            "retention_ci95": [float(np.quantile(rets, 0.025)), float(np.quantile(rets, 0.975))],
        }
    return result


def predict_depth(beta_hat: float, L_single: float, k: float) -> dict[str, float]:
    """Predict effective pool depth and retention for a given k."""
    if beta_hat < 0 or L_single <= 0 or k < 1:
        raise ValueError("beta_hat >= 0, L_single > 0, k >= 1 required")
    L_eff = float(L_single * (k ** beta_hat))
    retention = float(L_eff / (k * L_single))
    return {"k": float(k), "L_eff": L_eff, "retention": retention}


def _generate_synthetic_fixture(seed: int = 20261219) -> tuple[np.ndarray, np.ndarray, np.ndarray, float]:
    rng = np.random.default_rng(seed)
    G = 40
    p_gene = rng.dirichlet(np.ones(G) * 2.0)
    L_single = 12000.0
    true_beta = 0.5
    k_grid = [2.0, 4.0, 8.0]
    singles = rng.poisson(L_single * p_gene, size=(30, G)).astype(np.float64)
    singles = np.maximum(singles, 1.0)
    pools, ks = [], []
    for k in k_grid:
        L_pool = L_single * (k ** true_beta)
        for _ in range(4):
            pools.append(rng.poisson(L_pool * p_gene).astype(np.float64))
            ks.append(k)
    return np.vstack(pools), singles, np.asarray(ks), true_beta


def run_self_test() -> dict[str, Any]:
    """Deterministic synthetic self-test of the calibrator contract."""
    checks: list[dict[str, Any]] = []

    def add(name: str, ok: bool, detail: Any = None) -> None:
        checks.append({"name": name, "pass": bool(ok), "detail": detail})

    pools, singles, ks, true_beta = _generate_synthetic_fixture()
    est = calibrate_physical_pool(pools, singles, ks, n_boot=60, seed=12345)
    add("schema_and_status", est["schema_version"] == SCHEMA_VERSION and est["status"] == "CALIBRATION_COMPUTED")
    add("shape_counts", est["n_pools"] == 12 and est["n_single_profiles"] == 30 and est["n_genes"] == 40)
    add("beta_recovered_synthetic", abs(est["beta_hat"] - true_beta) < 0.20,
        {"beta_hat": est["beta_hat"], "true_beta": true_beta})
    add("retention_consistent_with_beta",
        abs(est["retention_at_kref_geomean"] - est["predicted_retention_from_beta"]) <= 1e-12)
    add("bootstrap_finite",
        np.isfinite(est["bootstrap"]["beta_se"]) and
        est["bootstrap"]["beta_ci95"][0] <= est["beta_hat"] <= est["bootstrap"]["beta_ci95"][1])
    add("retention_positive",
        all(v > 0 for v in est["retention_per_pool"]) and 0.0 <= est["retention_deficit_hat"] <= 1.0)
    pred2 = predict_depth(est["beta_hat"], est["L_single_mean"], 2.0)
    pred4 = predict_depth(est["beta_hat"], est["L_single_mean"], 4.0)
    add("monotone_depth_in_k", pred2["L_eff"] > 0 and pred4["L_eff"] > pred2["L_eff"])

    bad_rejected = 0
    for bad_args in [
        (-pools, singles, ks),
        (pools, singles, np.ones_like(ks)),
        (pools[:, :-1], singles, ks),
        (pools, singles[:, :-1], ks),
    ]:
        try:
            calibrate_physical_pool(*bad_args)
        except ValueError:
            bad_rejected += 1
    add("invalid_inputs_rejected", bad_rejected == 4, bad_rejected)

    passed = sum(1 for c in checks if c["pass"])
    return {
        "schema_version": SCHEMA_VERSION,
        "utc": "self-test-deterministic",
        "synthetic_self_test": True,
        "note": "Synthetic fixture only; not real physical-pool data and no biological/clinical claim.",
        "disclaimer": DISCLAIMER,
        "checks_passed": passed,
        "checks_total": len(checks),
        "overall_status": "PASS" if passed == len(checks) else "FAIL",
        "checks": checks,
        "synthetic_fixture": {"seed": 20261219, "true_beta": true_beta, "k_values": [2.0, 4.0, 8.0]},
        "estimate": est,
    }


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    sub = ap.add_subparsers(dest="cmd", required=True)
    st = sub.add_parser("self-test", help="run deterministic synthetic self-test")
    st.add_argument("--json-out", type=Path, default=None)
    args = ap.parse_args(argv)
    if args.cmd == "self-test":
        rep = run_self_test()
        txt = json.dumps(rep, indent=2)
        if args.json_out is not None:
            args.json_out.parent.mkdir(parents=True, exist_ok=True)
            args.json_out.write_text(txt, encoding="utf-8")
        print(json.dumps({"overall_status": rep["overall_status"],
                          "checks_passed": rep["checks_passed"],
                          "checks_total": rep["checks_total"],
                          "synthetic_self_test": True}, indent=2))
        return 0 if rep["overall_status"] == "PASS" else 1
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
