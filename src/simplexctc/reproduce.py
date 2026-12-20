#!/usr/bin/env python3
"""Deterministic artifact reproduction for the SimplexCTC v1.0 release.

This command re-derives the published numerical invariants from the included
CSV/JSON artifacts and runs the U1–U8 mathematical unit tests. It does not
download data and does not require the original development workspace.

Usage:
    python -m simplexctc.reproduce            # full artifact reproduction
    python -m simplexctc.reproduce --smoke    # faster subset

All results are computational/synthetic. No biological or clinical validation
is claimed.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

from . import checksums
from .paths import AUDITS_DIR, FIGURES_DIR, OUT_DIR, REPO_ROOT, TABLES_DIR

SEED = 20261219


def _read(name: str, **kwargs) -> pd.DataFrame:
    return pd.read_csv(TABLES_DIR / name, **kwargs)


def check_unit_tests() -> dict:
    from . import fallback_engine as eng  # noqa: PLC0415

    with tempfile.TemporaryDirectory(prefix="simplexctc_unit_") as tmp:
        report = eng.run_unit_tests(Path(tmp), seed=SEED)
    tests = report["tests"]
    checks = {}
    for i in range(1, 9):
        prefix = f"U{i}_"
        match = [key for key in tests if key.startswith(prefix)]
        checks[f"U{i}"] = bool(match and tests[match[0]]["pass"])
    return {
        "pass": bool(report["overall_status"] == "PASS" and all(checks.values())),
        "n_pass": int(report["n_pass"]),
        "n_total": int(report["n_total"]),
        "checks": checks,
    }


def check_phase_grid(smoke: bool = False) -> dict:
    grid = _read("phase_diagram_grid.csv")
    sub = grid.head(2000) if smoke else grid
    retention = np.minimum(
        sub["k"].to_numpy(float) ** (sub["beta"].to_numpy(float) - 1.0), 1.0
    )
    leff = 100000.0 * sub["k"].to_numpy(float) ** sub["beta"].to_numpy(float)
    fhv = 1.0 + 1.0 / sub["N_single"].to_numpy(float)
    se = np.sqrt((40.0 - 1.0) / leff * fhv)
    d_eff = sub["delta_bio"].to_numpy(float) - sub["bias_cgf"].to_numpy(float)
    b_half = 0.5 * sub["pi_delta"].to_numpy(float) * sub["sigma_delta"].to_numpy(float) ** 2
    phase = np.where(
        d_eff <= 0.0,
        "PHASE_I_BIAS_WALL",
        np.where(
            (sub["P"].to_numpy(int) < sub["p_min"].to_numpy(int))
            | (sub["retention"].to_numpy(float) < 0.50)
            | sub["empirical_type1_gt_0_075"].to_numpy(bool),
            "PHASE_II_STAT_OR_ATTRITION",
            "PHASE_III_IDENTIFIABLE",
        ),
    )
    counts = grid["phase"].value_counts().to_dict()
    return {
        "pass": bool(
            len(grid) == 36450
            and np.allclose(sub["retention"], retention, rtol=0.0, atol=1e-15)
            and np.allclose(sub["L_eff"], leff, rtol=1e-15, atol=0.0)
            and np.allclose(sub["finite_hull_variance_factor"], fhv, rtol=0.0, atol=1e-15)
            and np.allclose(sub["se_sampling"], se, rtol=0.0, atol=1e-15)
            and np.allclose(sub["d_eff"], d_eff, rtol=0.0, atol=1e-15)
            and np.allclose(sub["B_half_var"], b_half, rtol=0.0, atol=1e-15)
            and np.array_equal(phase, sub["phase"].to_numpy())
            and counts
            == {
                "PHASE_I_BIAS_WALL": 9720,
                "PHASE_II_STAT_OR_ATTRITION": 13396,
                "PHASE_III_IDENTIFIABLE": 13334,
            }
            and len(grid[["delta_bio", "sigma_delta", "pi_delta", "k", "beta", "N_single", "gamma_1"]].drop_duplicates()) == 6075
        ),
        "rows": int(len(grid)),
        "phase_counts": counts,
        "rows_checked": int(len(sub)),
        "unique_non_P": int(
            len(
                grid[
                    ["delta_bio", "sigma_delta", "pi_delta", "k", "beta", "N_single", "gamma_1"]
                ].drop_duplicates()
            )
        ),
    }


def check_frontier() -> dict:
    frontier = _read("design_frontier_pmin.csv")
    counts = frontier["design_status"].value_counts().to_dict()
    return {
        "pass": bool(
            len(frontier) == 6075
            and "P" not in frontier.columns
            and counts
            == {
                "FRONTIER_PMIN": 3402,
                "INFEASIBLE_BIAS_WALL": 1620,
                "STAT_WALL_POWER_LT_0.80_AT_P60": 558,
                "ATTRITION_WALL_RETENTION_LT_0.50": 495,
            }
        ),
        "rows": int(len(frontier)),
        "status_counts": counts,
    }


def check_small_p() -> dict:
    bench = _read("sim_inference_methods_benchmark.csv")
    exact = bench[bench["method"] == "exact_sign_flip"]
    return {
        "pass": bool(
            len(bench) == 980
            and bench["method"].nunique() == 7
            and bench["scenario"].nunique() == 7
            and set(bench["P"]) == {6, 10, 15, 20, 30}
            and bool((bench["n_valid_reps"] == 2000).all())
            and bool((bench["invalid_rate"] == 0.0).all())
            and len(exact) == 140
            and bool(exact[["ci_coverage_at_0", "median_ci_width"]].isna().all().all())
            and bool((exact["ci_available"] == False).all())  # noqa: E712
        ),
        "rows": int(len(bench)),
        "methods": int(bench["method"].nunique()),
        "scenarios": int(bench["scenario"].nunique()),
        "exact_sign_flip_ci_status": sorted(exact["ci_status"].unique().tolist()),
    }


def check_comparator() -> dict:
    lit = _read("literature_comparator_scorecard.csv", keep_default_na=False, na_values=[""])
    plain = _read("literature_comparator_scorecard.csv")
    null = lit[lit["effect_level"] == "NULL_EFFECT"]
    neutral_mask = (
        ((null["suite"] == "S2_nonpanel_3x_denominator_dilution") & (null["condition"] == "dilution_1x"))
        | ((null["suite"] == "S3_nonUMI_PCR_duplication") & (null["condition"] == "umi_baseline"))
        | ((null["suite"] == "S4_cryptic_escort_injection") & (np.isclose(null["escort_fraction"].astype(float), 0.0)))
        | ((null["suite"] == "S5_gene_specific_dissociation_sigma") & (null["condition"] == "sigma_delta_0"))
    )
    baseline = ["C4_frozen_wp4_40gene_scalar", "C5_aitchison_ilr_balance", "C6_celluquence_v2_tripartite_simplex"]
    neutral = null[neutral_mask & null["method"].isin(baseline)]
    s2 = null[(null["suite"] == "S2_nonpanel_3x_denominator_dilution") & (null["condition"] == "dilution_3x")].set_index("method")
    return {
        "pass": bool(
            len(lit) == 198
            and int(plain["effect_level"].isna().sum()) == 0
            and set(plain["effect_level"].unique()) == {"NULL_EFFECT", "ALT_EFFECT"}
            and int(lit.groupby(["suite", "condition", "effect_level"]).ngroups) == 33
            and bool((lit["n_replicates"] == 300).all())
            and len(neutral) == 15
            and float(neutral["false_positive_rate"].max()) <= 0.10
            and float(s2.loc["C5_aitchison_ilr_balance", "false_positive_rate"]) <= 0.10
            and float(s2.loc["C4_frozen_wp4_40gene_scalar", "false_positive_rate"]) > 0.10
            and float(s2.loc["C6_celluquence_v2_tripartite_simplex", "false_positive_rate"]) > 0.10
        ),
        "rows": int(len(lit)),
        "conditions": int(lit.groupby(["suite", "condition", "effect_level"]).ngroups),
        "neutral_max_fpr": float(neutral["false_positive_rate"].max()),
        "s2_3x_fpr": {k: float(v) for k, v in s2["false_positive_rate"].items()},
    }


def check_kstar() -> dict:
    kstar = _read("kstar_recovery_benchmark.csv")
    return {
        "pass": bool(
            len(kstar) == 6
            and bool((kstar["n_replicates"] == 500).all())
            and set(kstar["P"]) == {6, 12, 20}
            and set(kstar["scenario"]) == {"STEP_KSTAR_4", "PURE_NULL_KSTAR_NONE"}
        ),
        "rows": int(len(kstar)),
    }


def check_gse() -> dict:
    pairs = _read("diagnostics/gse111065_45pair_reconciliation.csv")
    return {
        "pass": bool(
            len(pairs) == 45
            and pairs["gsm_accession"].is_unique
            and int((pairs["origin_class"] == "Human_Source_Lineage").sum()) == 7
            and int((pairs["origin_class"] == "Xenograft_Model").sum()) == 38
            and int((pairs["final_disposition"] == "MATCHED_PSEUDO_DOWNSAMPLED").sum()) == 41
            and int((pairs["final_disposition"] == "MATCHED_NATURAL_DOWNSAMPLED").sum()) == 4
        ),
        "rows": int(len(pairs)),
        "human_pairs": 7,
        "xenograft_pairs": 38,
    }


def check_wp12_audit() -> dict:
    audit = json.loads((AUDITS_DIR / "wp12_validation_matrix_audit.json").read_text(encoding="utf-8"))
    return {
        "pass": bool(
            audit["matrix"]["rows"] == 248
            and audit["matrix"]["datasets"] == 31
            and audit["phi_mapping"]["phase_counts"] == {"PHASE_I_BIAS_WALL": 31}
            and audit["phi_mapping"]["e1_e7_pass_e8_fail_count"] == 0
        ),
        "gate_rows": audit["matrix"]["rows"],
        "datasets": audit["matrix"]["datasets"],
        "phase_counts": audit["phi_mapping"]["phase_counts"],
    }


def check_figures() -> dict:
    pngs = sorted(FIGURES_DIR.glob("*.png"))
    svgs = sorted(FIGURES_DIR.glob("*.svg"))
    return {
        "pass": bool(
            len(pngs) == 5
            and len(svgs) == 5
            and {p.stem for p in pngs} == {p.stem for p in svgs}
            and all(p.stat().st_size > 10_000 for p in pngs + svgs)
        ),
        "png": [p.name for p in pngs],
        "svg": [p.name for p in svgs],
    }


def check_checksums() -> dict:
    ok, errors = checksums.verify_manifest(REPO_ROOT)
    return {"pass": bool(ok), "errors": errors[:20], "n_errors": len(errors)}


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--smoke", action="store_true", help="check a subset of the phase grid")
    ap.add_argument("--out-dir", default=str(OUT_DIR), help="report output directory")
    args = ap.parse_args(argv)

    checks = {
        "unit_tests_U1_U8": check_unit_tests(),
        "phase_grid": check_phase_grid(smoke=args.smoke),
        "design_frontier": check_frontier(),
        "small_p_benchmark": check_small_p(),
        "comparator_scorecard": check_comparator(),
        "kstar_recovery": check_kstar(),
        "gse111065_exploratory": check_gse(),
        "cohort_audit_31": check_wp12_audit(),
        "figures": check_figures(),
        "sha256sums": check_checksums(),
    }
    passed = sum(1 for value in checks.values() if value["pass"])
    total = len(checks)
    report = {
        "release": "SimplexCTC v1.0.0",
        "seed": SEED,
        "mode": "smoke" if args.smoke else "full",
        "checks_passed": passed,
        "checks_total": total,
        "overall_status": "PASS" if passed == total else "FAIL",
        "checks": checks,
    }
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "reproduction_report.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(json.dumps({k: report[k] for k in ["release", "mode", "overall_status", "checks_passed", "checks_total"]}, indent=2))
    print(f"report: {out_dir / 'reproduction_report.json'}")
    return 0 if passed == total else 1


if __name__ == "__main__":
    raise SystemExit(main())
