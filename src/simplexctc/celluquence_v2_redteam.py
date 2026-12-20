#!/usr/bin/env python3
"""Independent red-team and closure audit for the hardened Celluquence v2.3
(Tier 2.3 locked) package.

This script does not import the WP runner scripts. It re-checks frozen asset
hashes, mathematical/numerical and anti-tautology contracts from exported
artifacts, the synthesis status phrases, external-blocker proofs, the
root-cause register, and builds the final baseline_hashes_post.sha256 and
SHA256SUMS.txt closure manifests.
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import re as regex
import struct
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results" / "reproduced" / "pipeline"
STATE = OUT / "state"
VER = STATE / "verifications"
WP4 = ROOT / "scripts/wp4/v2_1/wp4_v2_1_score_and_matching.py"
WP4_SHA = "6bd0e95655b3401f3367fefe75c9fdd6b643c3428bc3c9feaee45f5fb53d7418"
FROZEN_DIRS = [
    "results/celluquence_methods_manuscript_v1_20261218",
    "results/celluquence_methods_manuscript_v1_2_reviewer_response",
    "results/celluquence_methods_manuscript_v1_3_autonomous_audit",
    "results/celluquence_methods_manuscript_v1_4_final_audit_and_fixes",
    "results/celluquence_wp12_source_provenance_audit_finalisation",
]
SKIP_DIRS = {"__pycache__", ".git"}
SKIP_FILES = {".DS_Store"}
THREAD_VARS = ["RAYON_NUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"]
PHRASES = {
    "program": "BLOCKED_EXTERNAL_EVIDENCE_OR_ACTION",
    "scientific": "COMPUTATIONALLY_VALIDATED_BIOLOGY_NOT_DEMONSTRATED",
    "track_a": "METHODS_MANUSCRIPT_READY_FOR_EXTERNAL_REVIEW",
    "track_b": "CLOSED_DATA_UNAVAILABLE",
    "arm_b": "NOT_EXECUTABLE_DATA_UNAVAILABLE",
    "closure": "CLOSED_LOOP_TIER2_3_LOCKED_COMPLETE",
    "ev02_phrase": "Live response bodies were not archived",
}
ESCORT_MODE = "BLOCKED_NO_PURIFIED_EXTERNAL_ESCORT_REF_ON_DISK"


def utc_now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def rel(p: Path) -> str:
    return p.resolve().relative_to(ROOT).as_posix()


def iter_files(base: Path):
    for dirpath, dirnames, filenames in os.walk(base):
        dirnames[:] = sorted(d for d in dirnames if d not in SKIP_DIRS)
        for name in sorted(filenames):
            if name in SKIP_FILES or name.endswith(".pyc"):
                continue
            yield Path(dirpath) / name


def build_frozen_hashes() -> list[str]:
    lines = []
    for d in FROZEN_DIRS:
        for p in iter_files(ROOT / d):
            lines.append(f"{sha256_file(p)}  {rel(p)}")
    lines.append(f"{sha256_file(WP4)}  {rel(WP4)}")
    lines.sort(key=lambda x: x.split("  ", 1)[1])
    return lines


def png_dpi(path: Path):
    data = path.read_bytes()
    if data[:8] != b"\x89PNG\r\n\x1a\n":
        return None
    pos = 8
    while pos + 8 <= len(data):
        length = struct.unpack(">I", data[pos:pos + 4])[0]
        ctype = data[pos + 4:pos + 8]
        chunk = data[pos + 8:pos + 8 + length]
        if ctype == b"pHYs" and len(chunk) >= 9:
            xppu, yppu, unit = struct.unpack(">IIB", chunk[:9])
            return (xppu * 0.0254, yppu * 0.0254) if unit == 1 else None
        pos += 12 + length
    return None


def main() -> int:
    checks: list[dict] = []

    def add(name: str, ok: bool, detail=None) -> None:
        checks.append({"name": name, "pass": bool(ok), "detail": detail})

    # 1) Frozen asset integrity / zero-diff baseline.
    pre_path = OUT / "baseline_hashes_pre.sha256"
    post_lines = build_frozen_hashes()
    pre_lines = [ln for ln in pre_path.read_text(encoding="utf-8").splitlines() if ln.strip()]
    post_path = OUT / "baseline_hashes_post.sha256"
    post_path.write_text("\n".join(post_lines) + "\n", encoding="utf-8")
    add("frozen_wp4_sha256_exact", sha256_file(WP4) == WP4_SHA, sha256_file(WP4))
    add("baseline_pre_161_entries", len(pre_lines) == 161 and len(post_lines) == 161,
        {"pre": len(pre_lines), "post": len(post_lines)})
    add("baseline_post_zero_diff_vs_pre", post_lines == pre_lines,
        {"diff_count": len(set(pre_lines) ^ set(post_lines))})
    add("baseline_post_verify_against_disk",
        all(sha256_file(ROOT / ln.split("  ", 1)[1]) == ln.split("  ", 1)[0] for ln in post_lines))

    # 2) Required artifact presence.
    expected_files = [
        "scripts/celluquence_v2/py_bridge/fallback_engine.py",
        "scripts/celluquence_v2/py_bridge/wp4_parity_test.py",
        "scripts/celluquence_v2/py_bridge/sim_methods_benchmark.py",
        "scripts/celluquence_v2/py_bridge/literature_comparator.py",
        "scripts/celluquence_v2/py_bridge/run_wp_v2_2.py",
        "scripts/celluquence_v2/py_bridge/run_wp_v2_3.py",
        "scripts/celluquence_v2/py_bridge/run_wp_v2_4.py",
        "scripts/celluquence_v2/py_bridge/physical_pool_calibrator.py",
        "scripts/celluquence_v2/py_bridge/run_wp_v2_5.py",
        "scripts/celluquence_v2/py_bridge/run_wp_v2_6.py",
        "scripts/celluquence_v2/py_bridge/run_wp_v2_7.py",
        "scripts/celluquence_v2/py_bridge/run_wp_v2_8.py",
        "scripts/celluquence_v2/py_bridge/celluquence_v2_redteam.py",
        "scripts/celluquence_v2/py_bridge/verify_wp.py",
        "parity_and_unit_report.json", "wp4_parity_report.json",
        "phase_diagram_grid.csv", "design_frontier_pmin.csv",
        "sim_inference_summary.csv", "sim_phase_mc_validation.csv",
        "sim_inference_methods_benchmark.csv", "sim_inference_methods_benchmark_summary.json",
        "wp_v2_2_methods.json",
        "comparator_scorecard.csv", "solver_ablation_scorecard.csv", "comparator_method_summary.csv",
        "literature_comparator_scorecard.csv", "literature_comparator_summary.json",
        "kstar_recovery_benchmark.csv", "kstar_recovery_summary.json",
        "wp_v2_3_methods.json",
        "diagnostics/gse111065_45pair_reconciliation.csv",
        "diagnostics/gse111065_45pair_summary.json",
        "diagnostics/exploratory_tripartite_demo.csv",
        "diagnostics/exploratory_tripartite_demo_summary.json",
        "diagnostics/module_decomposition_and_logo.csv",
        "diagnostics/mp_and_kish_peff.csv",
        "diagnostics/complexity_lineage_level.csv",
        "diagnostics/retention_curve_by_k.csv",
        "diagnostics/retention_threshold_sweep.csv",
        "diagnostics/technical_mode_audit.json",
        "diagnostics/wp_v2_4_methods.json",
        "calibration/physical_pool_calibration_selftest.json",
        "calibration/wp_v2_5_blocker_proof.json",
        "audits/wp12_validation_matrix_audit.json", "audits/cohort_phi_mapping.csv",
        "audits/evidence_ev02_partials_audit.json", "audits/gene_panel_40_audit.json",
        "report/TIER2_FINAL_SYNTHESIS.md", "report/TIER2_CLOSURE_STATUS.json",
        "report/TIER2_REPRODUCIBILITY.md", "report/EXECUTIVE_HANDOFF_V2.md",
        "wp_v2_7_figures.json",
        "HARDENED_V2_2_DETAILED_REPORT.md",
        "HARDENED_V2_3_DETAILED_REPORT.md",
    ]
    missing = [
        f for f in expected_files
        if not ((ROOT / f) if f.startswith("scripts/") else (OUT / f)).is_file()
    ]
    add("required_artifacts_present", len(missing) == 0, missing[:10])

    # 3) Verifications and ledger.
    ver_status = {}
    for i in range(10):
        wp = f"WP-V2-{i}"
        p = VER / f"{wp}.json"
        if p.is_file():
            v = json.loads(p.read_text(encoding="utf-8"))
            ver_status[wp] = {
                "overall_status": v.get("overall_status"),
                "checks_passed": v.get("checks_passed"),
                "checks_total": v.get("checks_total"),
                "all_checks_pass": all(c.get("pass") for c in v.get("checks", [])),
            }
        else:
            ver_status[wp] = None
    add("verifications_0_to_8_pass",
        all(ver_status[f"WP-V2-{i}"] is not None
            and ver_status[f"WP-V2-{i}"]["overall_status"] == "PASS"
            and ver_status[f"WP-V2-{i}"]["all_checks_pass"]
            and ver_status[f"WP-V2-{i}"]["checks_passed"] == ver_status[f"WP-V2-{i}"]["checks_total"]
            for i in range(9)),
        {k: (None if v is None else v["overall_status"]) for k, v in ver_status.items()})
    ledger = json.loads((STATE / "task_ledger.json").read_text(encoding="utf-8"))
    ledger_map = {w["id"]: w["status"] for w in ledger["work_packages"]}
    add("ledger_expected_statuses",
        all(ledger_map.get(f"WP-V2-{i}") == ("BLOCKED_EXTERNAL" if i == 5 else "DONE")
            for i in range(9)),
        ledger_map)

    # 4) Engine fallback and parity/unit artefacts.
    e = json.loads((STATE / "engine_info.json").read_text(encoding="utf-8"))
    add("engine_python_fallback_logged",
        e.get("engine_used") == "python_fallback" and e.get("rustc_available") is False)
    unit = json.loads((OUT / "parity_and_unit_report.json").read_text(encoding="utf-8"))
    parity = json.loads((OUT / "wp4_parity_report.json").read_text(encoding="utf-8"))
    add("unit_tests_8_of_8_and_wp4_parity",
        unit.get("overall_status") == "PASS" and unit.get("n_pass") == 8
        and unit.get("n_total") == 8
        and parity.get("overall_status") == "PASS"
        and parity["checks"]["wp4_sha256_match"] is True
        and parity["checks"]["score_synthetic"]["exact_equal"] is True
        and parity["checks"]["score_gse111065"]["exact_equal"] is True
        and parity["checks"]["downsample"]["exact_equal"] is True
        and parity["checks"]["matching"]["frames_equal"] is True
        and parity["checks"]["matching"]["counts_equal"] is True
        and parity["checks"]["matching"]["audits_equal"] is True,
        {"unit": unit.get("n_pass"), "parity": parity.get("overall_status")})

    # 5) Hardened phase grid / design frontier / legacy simulation / method benchmark.
    grid = pd.read_csv(OUT / "phase_diagram_grid.csv")
    frontier = pd.read_csv(OUT / "design_frontier_pmin.csv")
    g_counts = grid["phase"].value_counts().to_dict()
    non_p = ["delta_bio", "sigma_delta", "pi_delta", "k", "beta", "N_single", "gamma_1"]
    axes_ok = (
        set(grid["P"].astype(int)) == {6, 10, 15, 20, 30, 60}
        and set(np.round(grid["delta_bio"].astype(float), 8)) == {0.0, 0.02, 0.05, 0.10, 0.20}
        and set(np.round(grid["sigma_delta"].astype(float), 8)) == {0.0, 0.05, 0.15, 0.30, 0.50}
        and set(np.round(grid["pi_delta"].astype(float), 8)) == {0.10, 0.30, 1.0}
        and set(grid["k"].astype(int)) == {2, 4, 8}
        and set(np.round(grid["beta"].astype(float), 8)) == {0.5, 0.75, 1.0}
        and set(grid["N_single"].astype(int)) == {10, 20, 40}
        and set(np.round(grid["gamma_1"].astype(float), 8)) == {0.0, 1.0, 2.0}
    )
    retention_calc = np.minimum(grid["k"].to_numpy(float) ** (grid["beta"].to_numpy(float) - 1.0), 1.0)
    leff_calc = 100000.0 * grid["k"].to_numpy(float) ** grid["beta"].to_numpy(float)
    fhv_calc = 1.0 + 1.0 / grid["N_single"].to_numpy(float)
    se_calc = np.sqrt((40.0 - 1.0) / leff_calc * fhv_calc)
    b_half_ok = bool(np.allclose(
        grid["B_half_var"].to_numpy(float),
        0.5 * grid["pi_delta"].to_numpy(float) * grid["sigma_delta"].to_numpy(float) ** 2,
        rtol=0.0, atol=1e-15,
    ))
    formula_ok = (
        bool(np.allclose(grid["retention"], retention_calc, rtol=0.0, atol=1e-15))
        and bool(np.allclose(grid["L_eff"], leff_calc, rtol=1e-15, atol=0.0))
        and bool(np.allclose(grid["finite_hull_variance_factor"], fhv_calc, rtol=0.0, atol=1e-15))
        and bool(np.allclose(grid["se_sampling"], se_calc, rtol=0.0, atol=1e-15))
        and bool(np.allclose(grid["d_eff"], grid["delta_bio"] - grid["bias_cgf"], rtol=0.0, atol=1e-15))
    )
    emp_flag_ok = bool((
        grid["empirical_type1_gt_0_075"].astype(bool)
        == (grid["empirical_type1_alpha05"].astype(float) > 0.075)
    ).all())
    phase_recomp = np.where(
        grid["d_eff"].to_numpy(float) <= 0.0, "PHASE_I_BIAS_WALL",
        np.where((grid["P"].to_numpy(int) < grid["p_min"].to_numpy(int))
                 | (grid["retention"].to_numpy(float) < 0.50)
                 | grid["empirical_type1_gt_0_075"].to_numpy(bool),
                 "PHASE_II_STAT_OR_ATTRITION", "PHASE_III_IDENTIFIABLE"))
    add("phase_grid_36450_full_factorial_axes_empirical_guard",
        len(grid) == 36450 and axes_ok and b_half_ok and formula_ok and emp_flag_ok
        and len(grid[non_p].drop_duplicates()) == 6075
        and bool((grid.groupby(non_p, dropna=False).size() == 6).all())
        and g_counts == {"PHASE_I_BIAS_WALL": 9720, "PHASE_II_STAT_OR_ATTRITION": 13396,
                         "PHASE_III_IDENTIFIABLE": 13334}
        and bool((phase_recomp == grid["phase"].to_numpy()).all())
        and int(((grid["phase"] == "PHASE_III_IDENTIFIABLE") & grid["empirical_type1_gt_0_075"].astype(bool)).sum()) == 0
        and int(grid["empirical_type1_gt_0_075"].astype(bool).sum()) == 8100
        and int(grid["p_min_feasible"].astype(bool).sum()) == 26730
        and bool((grid["p_min_feasible"].astype(bool) == (grid["d_eff"] > 0.0)).all())
        and bool((grid["bias_cgf"] >= -1e-12).all()),
        {"rows": len(grid), "unique_non_P": 6075, "phase_counts": g_counts,
         "empirical_gt_075": int(grid["empirical_type1_gt_0_075"].astype(bool).sum())})
    add("design_frontier_6075_P_collapsed_status_counts",
        len(frontier) == 6075 and "P" not in frontier.columns
        and len(frontier[non_p].drop_duplicates()) == 6075
        and set(map(tuple, frontier[non_p].itertuples(index=False, name=None)))
            == set(map(tuple, grid[non_p].drop_duplicates().itertuples(index=False, name=None)))
        and frontier["design_status"].value_counts().to_dict() == {
            "FRONTIER_PMIN": 3402,
            "INFEASIBLE_BIAS_WALL": 1620,
            "STAT_WALL_POWER_LT_0.80_AT_P60": 558,
            "ATTRITION_WALL_RETENTION_LT_0.50": 495,
        }
        and frontier.loc[frontier["p_min_feasible"].astype(bool), "p_min"].min() == 6
        and frontier.loc[frontier["p_min_feasible"].astype(bool), "p_min"].max() == 60
        and int(frontier["empirical_type1_guard_raised_p_min"].astype(bool).sum()) == 1107
        and float(frontier.loc[frontier["p_min_feasible"].astype(bool), "power_at_pmin"].min()) >= 0.80
        and float(frontier.loc[frontier["p_min_feasible"].astype(bool), "empirical_type1_at_pmin"].max()) <= 0.075
        and bool(np.allclose(
            frontier["retention"].to_numpy(float),
            np.minimum(frontier["k"].to_numpy(float) ** (frontier["beta"].to_numpy(float) - 1.0), 1.0),
            rtol=0.0, atol=1e-15)),
        frontier["design_status"].value_counts().to_dict())
    sim = pd.read_csv(OUT / "sim_inference_summary.csv")
    sim_named = pd.read_csv(OUT / "sim_phase_mc_validation.csv")
    bench = pd.read_csv(OUT / "sim_inference_methods_benchmark.csv")
    sim_identical = (
        (OUT / "sim_inference_summary.csv").read_bytes()
        == (OUT / "sim_phase_mc_validation.csv").read_bytes()
    )
    contract_v = "WP-V2-2-METHODS-v2.2-FIX4-SIGNFLIP-CI-NOT-DERIVED"
    add("legacy_sim_384_and_methods_benchmark_980",
        len(sim) == 384 and len(sim_named) == 384 and sim_identical
        and set(sim["B"]) == {200}
        and np.isfinite(sim[["empirical_bias", "rmse", "coverage_uncorrected"]].to_numpy()).all()
        and len(bench) == 980
        and set(bench["contract_version"]) == {contract_v}
        and set(bench["scenario"]) == {
            "gaussian", "shifted_exp_pos", "shifted_exp_neg", "bounded_skewed_beta",
            "heavy_t3", "contaminated_outlier", "unequal_mp_heteroscedastic",
        }
        and set(bench["method"]) == {
            "student_t", "exact_sign_flip", "exact_sign", "studentized_boot_t",
            "yuen_trimmed_t", "johnson_hall_t", "ivw_unequal_mp",
        }
        and set(bench["P"]) == {6, 10, 15, 20, 30}
        and set(np.round(bench["shift"].astype(float), 8)) == {0.0, 0.5, 0.8, 1.2}
        and bool((bench["n_valid_reps"] == 2000).all())
        and bool((bench["invalid_rate"] == 0.0).all()),
        {"sim_rows": len(sim), "bench_rows": len(bench), "contract": contract_v})
    ef = bench[bench["method"] == "exact_sign_flip"]
    other = bench[bench["method"] != "exact_sign_flip"]
    bdir = OUT / "checkpoints" / "wp_v2_2_methods_benchmark"
    bfiles = sorted(bdir.glob("*.jsonl")) if bdir.is_dir() else []
    ckpt_ok = len(bfiles) == 7
    for bf in bfiles:
        bl = [json.loads(x) for x in bf.read_text(encoding="utf-8").splitlines() if x.strip()]
        ckpt_ok = ckpt_ok and len(bl) == 140 and all(r.get("contract_version") == contract_v for r in bl)
    add("fix4_small_p_benchmark_contract_exact_sign_flip_ci_not_derived",
        len(ef) == 140 and bool(ef[["ci_coverage_at_0", "median_ci_width"]].isna().all().all())
        and bool((ef["ci_available"] == False).all())  # noqa: E712
        and set(ef["ci_status"]) == {"NOT_DERIVED_SIGN_FLIP_PERMUTATION_CI_UNAVAILABLE"}
        and bool(ef["reject_rate"].notna().all())
        and len(other) == 840 and bool(other[["ci_coverage_at_0", "median_ci_width"]].notna().all().all())
        and bool((other["ci_available"] == True).all())  # noqa: E712
        and set(other["ci_status"]) == {"AVAILABLE"}
        and ckpt_ok,
        {"exact_rows": len(ef), "other_rows": len(other), "checkpoint_files": len(bfiles)})
    g0 = bench[(bench["scenario"] == "gaussian") & (bench["shift"] == 0.0)
               & (bench["method"] == "student_t")]
    shifted = {
        int(P): bench[(bench["scenario"] == "shifted_exp_pos") & (bench["P"] == P)
                      & (bench["shift"] == 0.0) & (bench["method"] == "student_t")].iloc[0]
        for P in [6, 10]
    }
    add("small_p_methods_benchmark_calibration_asymmetry",
        len(g0) == 5
        and bool(((g0["reject_rate"] - 0.05).abs() <= 3.0 * g0["mc_se"]).all())
        and bool(((g0["ci_coverage_at_0"] - 0.95).abs() <= 3.0 * g0["mc_se"]).all())
        and bool(g0["mc_se"].max() <= 0.0055)
        and all(shifted[P]["reject_rate"] > 0.085
                and shifted[P]["reject_left"] > 2.0 * shifted[P]["reject_right"]
                for P in (6, 10))
        and bool((bench["reject_left"] + bench["reject_right"] - bench["reject_rate"]).abs().max() <= 1e-9),
        {"gaussian_max_mc_se": float(g0["mc_se"].max()),
         "shifted_exp_P6": float(shifted[6]["reject_rate"]),
         "shifted_exp_P10": float(shifted[10]["reject_rate"])})

    # 6) Legacy comparator preserved + hardened literature comparator and k* recovery.
    sc = pd.read_csv(OUT / "comparator_scorecard.csv")
    sc_copy = pd.read_csv(OUT / "solver_ablation_scorecard.csv")
    non_m3 = sc[sc["method"] != "M3_l2_simplex_projection"]
    add("comparator_legacy_120_preserved_and_kkt",
        len(sc) == 120 and sc.equals(sc_copy)
        and (OUT / "comparator_scorecard.csv").read_bytes() == (OUT / "solver_ablation_scorecard.csv").read_bytes()
        and sc["method"].nunique() == 6 and sc["stress_axis"].nunique() == 5
        and sc["scenario_id"].nunique() == 16
        and float(non_m3["poisson_kkt_gap_max"].max()) <= 1e-8
        and float(sc["failure_rate"].max()) <= 0.1,
        {"rows": len(sc), "max_non_m3_gap": float(non_m3["poisson_kkt_gap_max"].max())})
    lit = pd.read_csv(OUT / "literature_comparator_scorecard.csv",
                      keep_default_na=False, na_values=[""])
    lit_summary = json.loads((OUT / "literature_comparator_summary.json").read_text(encoding="utf-8"))
    c6 = lit[lit["method"] == "C6_celluquence_v2_tripartite_simplex"].copy()
    s5 = c6[c6["suite"] == "S5_gene_specific_dissociation_sigma"].sort_values("sigma_delta")
    s5_ok = (
        len(s5) == 3 and list(s5["sigma_delta"].astype(float)) == [0.0, 0.2, 0.5]
        and float(s5["raw_Delta_E_cal_mean"].iloc[-1]) > float(s5["raw_Delta_E_cal_mean"].iloc[0])
        and float(s5["Delta_E_cal_cell_matched_mean"].iloc[-1]) > float(s5["Delta_E_cal_cell_matched_mean"].iloc[0])
        and float(s5["rho_perp_mean"].iloc[-1]) < float(s5["rho_perp_mean"].iloc[0])
        and bool(s5["rho_perp_mean"].between(0.0, 1.0).all())
    )
    # CSV parse-trap: plain default pandas read must not turn effect labels into NaN.
    lit_plain = pd.read_csv(OUT / "literature_comparator_scorecard.csv")
    add("literature_csv_effect_level_plain_read_zero_na",
        int(lit_plain["effect_level"].isna().sum()) == 0
        and set(lit_plain["effect_level"].unique()) == {"NULL_EFFECT", "ALT_EFFECT"},
        {"na_count": int(lit_plain["effect_level"].isna().sum()),
         "labels": sorted(lit_plain["effect_level"].dropna().unique().tolist())})
    lit_methods = {
        "C1_naive_cell_level_wilcoxon_t", "C2_cp10k_unmatched_no_k",
        "C3_log_before_average_pseudo", "C4_frozen_wp4_40gene_scalar",
        "C5_aitchison_ilr_balance", "C6_celluquence_v2_tripartite_simplex",
    }
    baseline_methods = [
        "C4_frozen_wp4_40gene_scalar", "C5_aitchison_ilr_balance",
        "C6_celluquence_v2_tripartite_simplex",
    ]
    c6_null = c6[c6["effect_level"] == "NULL_EFFECT"]
    s1_null_ok = float(c6_null.loc[c6_null["suite"].str.startswith("S1"), "reject_rate"].mean()) <= 0.15
    s3_null_ok = float(c6_null.loc[
        (c6_null["suite"].str.startswith("S3"))
        & c6_null["pcr_duplication"].astype(str).str.lower().eq("true"),
        "reject_rate",
    ].mean()) <= 0.15
    s4_20_ok = float(c6_null.loc[
        (c6_null["suite"].str.startswith("S4"))
        & (np.isclose(c6_null["escort_fraction"].astype(float), 0.20)),
        "reject_rate",
    ].mean()) <= 0.15
    add("literature_comparator_198_rows_300reps_s5_separation",
        len(lit) == 198 and set(lit["method"]) == lit_methods
        and lit["suite"].nunique() == 5
        and int(lit.groupby(["suite", "condition", "effect_level"]).ngroups) == 33
        and bool((lit["n_replicates"] == 300).all())
        and bool((lit["n_valid"] == lit["n_replicates"]).all())
        and bool(c6["poisson_kkt_gap_max"].between(0.0, 1e-8).all())
        and bool(np.isfinite(lit[["reject_rate", "mean_estimate", "estimate_sd"]].to_numpy()).all())
        and s5_ok and s1_null_ok and s3_null_ok and s4_20_ok
        and lit_summary.get("n_rows") == 198 and lit_summary.get("n_conditions") == 33
        and lit_summary.get("n_replicates_per_row") == 300
        and lit_summary.get("contract_version") == "WP-V2-3-LITERATURE-COMPARATOR-v2.3"
        and set(lit["effect_level"].unique()) == {"NULL_EFFECT", "ALT_EFFECT"},
        {"rows": len(lit), "conditions": int(lit.groupby(["suite", "condition", "effect_level"]).ngroups),
         "s5_raw_delta_e": s5["raw_Delta_E_cal_mean"].tolist() if len(s5) else [],
         "s5_rho_perp": s5["rho_perp_mean"].tolist() if len(s5) else []})
    # Strictly neutral baselines: C4/C5/C6 must all be calibrated (FPR <= 0.10).
    null_all = lit[lit["effect_level"] == "NULL_EFFECT"].copy()
    neutral_mask = (
        ((null_all["suite"] == "S2_nonpanel_3x_denominator_dilution")
         & (null_all["condition"] == "dilution_1x"))
        | ((null_all["suite"] == "S3_nonUMI_PCR_duplication")
           & (null_all["condition"] == "umi_baseline"))
        | ((null_all["suite"] == "S4_cryptic_escort_injection")
           & (np.isclose(null_all["escort_fraction"].astype(float), 0.0)))
        | ((null_all["suite"] == "S5_gene_specific_dissociation_sigma")
           & (null_all["condition"] == "sigma_delta_0"))
    )
    neutral = null_all[neutral_mask & null_all["method"].isin(baseline_methods)]
    neutral_max = float(neutral["false_positive_rate"].max())
    neutral_ok = (
        len(neutral) == 15
        and set(neutral["method"]) == set(baseline_methods)
        and bool((neutral["false_positive_rate"] <= 0.10).all())
        and bool(neutral["false_positive_rate"].notna().all())
    )
    add("neutral_baseline_c4_c5_c6_fpr_le_0_10",
        neutral_ok,
        {"max_fpr": neutral_max,
         "rows": neutral[["suite", "condition", "escort_fraction", "method",
                          "false_positive_rate"]].to_dict(orient="records")})
    # S2 3x denominator stress: C5 must stay invariant/calibrated; C4 and C6 are
    # expected to show denominator/full-simplex sensitivity.
    s2_3x = null_all[
        (null_all["suite"] == "S2_nonpanel_3x_denominator_dilution")
        & (null_all["condition"] == "dilution_3x")
    ].set_index("method")["false_positive_rate"]
    s2_3x_ok = (
        float(s2_3x["C5_aitchison_ilr_balance"]) <= 0.10
        and float(s2_3x["C4_frozen_wp4_40gene_scalar"]) > 0.10
        and float(s2_3x["C6_celluquence_v2_tripartite_simplex"]) > 0.10
    )
    s3_pcr = null_all[
        (null_all["suite"] == "S3_nonUMI_PCR_duplication")
        & (null_all["condition"] == "pcr_duplication")
    ].set_index("method")["false_positive_rate"]
    s4_20_c4 = null_all[
        (null_all["suite"] == "S4_cryptic_escort_injection")
        & (np.isclose(null_all["escort_fraction"].astype(float), 0.20))
        & (null_all["method"] == "C4_frozen_wp4_40gene_scalar")
    ]["false_positive_rate"]
    add("s2_dilution_3x_c5_invariant_c4_c6_sensitive",
        s2_3x_ok and len(s4_20_c4) >= 1 and float(s4_20_c4.min()) > 0.10,
        {"s2_3x": {k: float(v) for k, v in s2_3x.items()},
         "s3_pcr": {k: float(v) for k, v in s3_pcr.items()},
         "s4_escort_20_c4_min": float(s4_20_c4.min()) if len(s4_20_c4) else None,
         "s4_escort_20_c4_max": float(s4_20_c4.max()) if len(s4_20_c4) else None})
    add("literature_alt_tpr_present_per_suite",
        set(lit[lit["effect_level"] == "ALT_EFFECT"]["suite"].unique()) == {
            "S1_random_40gene_sublinear_beta06",
            "S2_nonpanel_3x_denominator_dilution",
            "S3_nonUMI_PCR_duplication",
            "S4_cryptic_escort_injection",
        }
        and bool(lit.loc[lit["effect_level"] == "ALT_EFFECT", "true_positive_rate"]
                 .notna().all())
        and bool(lit.loc[lit["effect_level"] == "NULL_EFFECT", "false_positive_rate"]
                 .notna().all()))
    kstar = pd.read_csv(OUT / "kstar_recovery_benchmark.csv")
    kstar_summary = json.loads((OUT / "kstar_recovery_summary.json").read_text(encoding="utf-8"))
    step = kstar[kstar["scenario"] == "STEP_KSTAR_4"]
    pure = kstar[kstar["scenario"] == "PURE_NULL_KSTAR_NONE"]
    add("kstar_recovery_6rows_500reps",
        len(kstar) == 6 and bool((kstar["n_replicates"] == 500).all())
        and set(kstar["P"]) == {6, 12, 20}
        and set(kstar["scenario"]) == {"STEP_KSTAR_4", "PURE_NULL_KSTAR_NONE"}
        and set(kstar["true_kstar"].astype(str)) == {"4", "NONE"}
        and bool((pure["false_kstar_alarm_rate"] <= 0.075).all())
        and float(step.loc[step["P"] == 20, "exact_recovery_rate"].iloc[0]) >= 0.60
        and kstar_summary.get("n_rows") == 6 and kstar_summary.get("n_replicates") == 500,
        step[["P", "exact_recovery_rate"]].to_dict(orient="records"))

    # 7) GSE111065 exploratory reconciliation and Tumor-Only Simplex diagnostics.
    pairs = pd.read_csv(OUT / "diagnostics/gse111065_45pair_reconciliation.csv")
    r, _ = stats.pearsonr(pairs["delta_S_wp4_40gene"], pairs["delta_S_tech_n_det"])
    re, _ = stats.pearsonr(pairs["delta_S_wp4_40gene"], pairs["delta_S_tech_endo_n_det"])
    rho, _ = stats.spearmanr(pairs["delta_S_wp4_40gene"], pairs["delta_S_tech_n_det"])
    add("gse111065_45pair_reconciliation_exact",
        len(pairs) == 45 and pairs["gsm_accession"].is_unique
        and int((pairs["final_disposition"] == "MATCHED_PSEUDO_DOWNSAMPLED").sum()) == 41
        and int((pairs["final_disposition"] == "MATCHED_NATURAL_DOWNSAMPLED").sum()) == 4
        and int((pairs["origin_class"] == "Human_Source_Lineage").sum()) == 7
        and pairs.loc[pairs["origin_class"] == "Human_Source_Lineage", "donor_or_lineage"].nunique() == 4
        and int((pairs["origin_class"] == "Xenograft_Model").sum()) == 38
        and pairs.loc[pairs["origin_class"] == "Xenograft_Model", "donor_or_lineage"].nunique() == 3
        and abs(float(r) - 0.532907954310488) <= 1e-12
        and abs(float(rho) - 0.5889328063241106) <= 1e-12
        and abs(float(re) - 0.5322355581910626) <= 1e-12,
        {"r": float(r), "rho": float(rho), "re": float(re)})
    psum = json.loads((OUT / "diagnostics/gse111065_45pair_summary.json").read_text(encoding="utf-8"))
    per_list = psum.get("per_lineage_correlations_m_p_ge_3", [])
    per_map = {str(x["donor_or_lineage"]): x for x in per_list}
    per_ok = len(per_list) == 3 and set(per_map) == {"Br16", "Br61", "LM2"}
    for donor, g in pairs.groupby("donor_or_lineage"):
        if len(g) < 3:
            continue
        pr = float(stats.pearsonr(g["delta_S_wp4_40gene"], g["delta_S_tech_endo_n_det"])[0])
        sr = float(stats.spearmanr(g["delta_S_wp4_40gene"], g["delta_S_tech_endo_n_det"])[0])
        rec = per_map.get(str(donor), {})
        per_ok = (per_ok and rec.get("m_p") == len(g)
                  and abs(float(rec.get("pearson_r_wp4_vs_tech_endo", 99)) - pr) <= 1e-12
                  and abs(float(rec.get("spearman_rho_wp4_vs_tech_endo", 99)) - sr) <= 1e-12)
    excl_map = {str(x["donor_or_lineage"]): int(x["m_p"])
                for x in psum.get("per_lineage_correlations_excluded_m_p_lt_3", [])}
    per_ok = per_ok and excl_map == {
        d: int(len(g)) for d, g in pairs.groupby("donor_or_lineage") if len(g) < 3}
    lm = pairs.groupby(["donor_or_lineage", "origin_class"], as_index=False).agg(
        m_p=("gsm_accession", "size"),
        wp4=("delta_S_wp4_40gene", "mean"),
        endo=("delta_S_tech_endo_n_det", "mean"),
        allf=("delta_S_tech_n_det", "mean"),
    )
    groups = {
        "all_7_lineages": lm,
        "human_only_4_lineages": lm[lm["origin_class"] == "Human_Source_Lineage"],
        "xenograft_only_3_lineages": lm[lm["origin_class"] == "Xenograft_Model"],
    }
    exp_n = {"all_7_lineages": 7, "human_only_4_lineages": 4, "xenograft_only_3_lineages": 3}
    lmc = psum.get("lineage_means_correlations", {})
    boots = psum.get("lineage_clustered_bootstrap", {})
    boot_ok = boots.get("B") == 2000
    for bkey, ycol, boot_key in [
        ("wp4_vs_tech_endo_n_det", "endo", "lineage_means_wp4_vs_tech_endo_n_det"),
        ("wp4_vs_tech_n_det_all_features", "allf", "lineage_means_wp4_vs_tech_n_det_all_features"),
    ]:
        block = lmc.get(bkey, {})
        bblock = boots.get(boot_key, {})
        boot_ok = boot_ok and bblock.get("B") == 2000
        per_ok = per_ok and set(block) == set(groups)
        for gname, gdf in groups.items():
            rec = block.get(gname, {})
            pr = float(stats.pearsonr(gdf["wp4"], gdf[ycol])[0])
            sr = float(stats.spearmanr(gdf["wp4"], gdf[ycol])[0])
            per_ok = (per_ok and rec.get("n_lineages") == exp_n[gname]
                      and abs(float(rec.get("pearson_r", 99)) - pr) <= 1e-12
                      and abs(float(rec.get("spearman_rho", 99)) - sr) <= 1e-12
                      and rec.get("n_bootstrap_requested") == 2000
                      and 0 < int(rec.get("n_bootstrap_valid_pearson", 0)) <= 2000
                      and 0 < int(rec.get("n_bootstrap_valid_spearman", 0)) <= 2000
                      and float(rec.get("pearson_boot_ci_low")) <= float(rec.get("pearson_boot_ci_high"))
                      and -1.0 <= float(rec.get("pearson_boot_ci_low")) <= 1.0
                      and -1.0 <= float(rec.get("pearson_boot_ci_high")) <= 1.0)
    add("fix2_per_lineage_and_lineage_clustered_bootstrap_B2000",
        per_ok and boot_ok and len(lm) == 7,
        {"per_lineage": sorted(per_map), "B": boots.get("B"),
         "groups": {k: v.get("n_bootstrap_valid_pearson") for k, v in boots.get(
             "lineage_means_wp4_vs_tech_endo_n_det", {}).get("groups", {}).items()}})
    sweep = pd.read_csv(OUT / "diagnostics/retention_threshold_sweep.csv")
    sw_ok = (len(sweep) == 32
             and set(np.round(sweep["min_keep_frac"].astype(float), 8)) == {0.10, 0.25, 0.50, 0.75}
             and set(sweep["k"].astype(int)) == {2, 3, 4, 6}
             and set(sweep["origin_class"]) == {"Human_Source_Lineage", "Xenograft_Model"})
    for row in sweep.itertuples(index=False):
        sub = pairs[(pairs["k"].astype(int) == int(row.k))
                    & (pairs["origin_class"] == row.origin_class)]
        n = int(len(sub))
        kept = int((sub["keep_frac"].astype(float) >= float(row.min_keep_frac)).sum()) if n else 0
        ok_row = (int(row.n_pairs_total) == n and int(row.n_kept) == kept
                  and int(row.n_dropped) == n - kept)
        if n:
            ok_row = (ok_row
                      and abs(float(row.kept_fraction) - kept / n) <= 1e-12
                      and abs(float(row.median_keep_frac_observed)
                              - float(sub["keep_frac"].median())) <= 1e-12)
        else:
            ok_row = ok_row and all(math.isnan(float(getattr(row, c))) for c in [
                "kept_fraction", "dropped_fraction", "median_keep_frac_observed",
                "min_keep_frac_observed", "max_keep_frac_observed"])
        sw_ok = sw_ok and ok_row
    add("fix2_retention_threshold_sweep_32_rows", sw_ok, {"rows": len(sweep)})
    demo = pd.read_csv(OUT / "diagnostics/exploratory_tripartite_demo.csv")
    tech = json.loads((OUT / "diagnostics/technical_mode_audit.json").read_text(encoding="utf-8"))
    demo_summary = json.loads((OUT / "diagnostics/exploratory_tripartite_demo_summary.json").read_text(encoding="utf-8"))
    meth4 = json.loads((OUT / "diagnostics/wp_v2_4_methods.json").read_text(encoding="utf-8"))
    no_escort_cols = ("epsilon_cryptic" not in demo.columns
                      and "n_escort_reference_profiles" not in demo.columns)
    add("tumor_only_demo_45_no_single_ctc_escort",
        len(demo) == 45 and demo["gsm_accession"].is_unique
        and bool((demo["escort_mode"] == ESCORT_MODE).all())
        and bool(demo["tumor_only_simplex_mode"].astype(bool).all())
        and bool((demo["n_single_pool"] == demo["n_tumor_vertices"]).all())
        and bool((demo["certified_gap_tumor_only"].astype(float) <= 1e-8).all())
        and no_escort_cols
        and tech.get("escort_mode") == ESCORT_MODE
        and tech.get("tumor_only_simplex_mode") is True
        and tech.get("single_ctc_used_as_escort_proxy") is False
        and tech.get("escort_reference_profiles_selected") == 0
        and tech.get("escort_basis_shape") == [33121, 0]
        and demo_summary.get("tumor_only_simplex_mode") is True
        and demo_summary.get("basis_construction", {}).get("mode") == "TUMOR_ONLY_SIMPLEX_A0_EQ_PTILDE"
        and demo_summary.get("basis_construction", {}).get("escort_reference_profiles") == 0
        and meth4.get("status") == "EXPLORATORY_DIAGNOSTICS_ONLY",
        {"escort_mode": tech.get("escort_mode"), "basis_shape": tech.get("escort_basis_shape")})
    # Fix 1 anti-tautology: rho_perp orthogonal only to curated 20-gene U_dissoc;
    # four biological module projections are separate diagnostics never projected
    # out inside rho_perp and do not partition 1 - rho_perp; K_eff_norm_by_N logged.
    expected_u = {
        "FOS", "JUN", "JUNB", "JUND", "FOSB", "EGR1", "ATF3", "DUSP1",
        "HSPA1A", "HSPA1B", "HSP90AA1", "HSP90AB1", "HSPB1", "ZFP36",
        "BTG2", "IER2", "NR4A1", "GADD45B", "DNAJB1", "SOCS3"}
    panel = pd.read_csv(ROOT / "results/celluquence_methods_manuscript_v1_2_reviewer_response/SUPPLEMENTARY_TABLE_40_GENE_PANEL.csv")
    panel_set = set(panel["gene_symbol"].astype(str))
    dist = demo_summary["distribution_summary"]
    matched = dist.get("dissociation_subspace_genes_matched", [])
    mods = ["adhesion_desmosome", "stemness", "hypoxia", "epithelial"]
    frac_cols = [f"module_projection_frac_{m}" for m in mods]
    proj_cols = [f"module_projection_{m}" for m in mods]
    alias_cols = [f"mod_{short}_frac" for short in ["adhesion", "stemness", "hypoxia", "epithelial"]]
    frac_sum = demo[frac_cols].sum(axis=1)
    proj_ok = bool(all(np.allclose(
        demo[fc].astype(float),
        demo[pc].astype(float) ** 2 / np.maximum(demo["r_emerg_l2_norm"].astype(float) ** 2, 1e-300),
        rtol=0.0, atol=1e-9,
    ) for fc, pc in zip(frac_cols, proj_cols)))
    alias_ok = all(
        bool(np.allclose(demo[ac].astype(float), demo[fc].astype(float), rtol=0.0, atol=1e-12))
        for ac, fc in zip(alias_cols, frac_cols))
    r_emerg_ok = bool(np.allclose(
        demo["r_emerg"].astype(float),
        demo["r_emerg_l2_norm"].astype(float) / np.sqrt(demo["L_endogenous"].astype(float)),
        rtol=0.0, atol=1e-12))
    u_match_ok = (
        len(matched) == 20 and set(matched) == expected_u and set(matched).isdisjoint(panel_set)
        and bool((demo["dissociation_subspace_rank"].astype(int) == 20).all())
        and dist.get("dissociation_subspace_rank") == 20
        and tech.get("dissociation_stress_subspace", {}).get("rank") == 20
        and set(tech.get("dissociation_stress_subspace", {}).get("matched_genes_exact", [])) == expected_u
        and tech.get("dissociation_stress_subspace", {}).get("all_20_matched_in_GSE111065_endogenous") is True
        and tech.get("dissociation_stress_subspace", {}).get("disjoint_from_40_gene_panel") is True
        and meth4.get("dissociation_stress_subspace", {}).get("rank") == 20
        and set(meth4.get("dissociation_stress_subspace", {}).get("matched_genes_exact", [])) == expected_u)
    add("fix1_rho_perp_u_dissoc20_and_separate_modules",
        u_match_ok
        and all(c in demo.columns for c in frac_cols + proj_cols + alias_cols
                + ["dissociation_subspace_projection_frac", "rho_perp", "r_emerg", "r_emerg_l2_norm"])
        and bool(demo["rho_perp"].astype(float).between(0.0, 1.0).all())
        and bool(np.allclose(demo["rho_perp"].astype(float)
                             + demo["dissociation_subspace_projection_frac"].astype(float),
                             1.0, rtol=0.0, atol=1e-9))
        and bool((demo["r_emerg"].astype(float) != demo["rho_perp"].astype(float)).all())
        and proj_ok and alias_ok and r_emerg_ok
        and bool(np.isfinite(demo[frac_cols + alias_cols].to_numpy(float)).all())
        and float(np.max(np.abs(frac_sum + demo["rho_perp"].astype(float) - 1.0))) > 1e-6
        and "orthogonal to the curated disjoint 20-gene dissociation-stress indicator subspace u_dissoc"
            in tech.get("rho_perp_definition", "").lower()
        and "never a cluster-vs-single contrast" in tech.get("rho_perp_definition", "").lower()
        and "never projected out inside rho_perp" in tech.get("module_projection_definition", "").lower()
        and "do not sum to 1 - rho_perp" in tech.get("module_projection_definition", "").lower()
        and "never equal to rho_perp" in tech.get("r_emerg_definition", "").lower()
        and tech.get("dissociation_stress_subspace", {}).get("module_projections_separate") is True
        and tech.get("dissociation_stress_subspace", {}).get(
            "biological_modules_never_projected_out_in_rho_perp") is True,
        {"matched": len(matched), "rank": int(demo["dissociation_subspace_rank"].iloc[0]),
         "max_abs_module_sum_plus_rho_minus_1": float(np.max(np.abs(
             frac_sum + demo["rho_perp"].astype(float) - 1.0)))})
    lin_pre = pd.read_csv(OUT / "diagnostics/complexity_lineage_level.csv")
    kc = tech.get("k_eff_pool_size_collinearity", {})
    kc2 = meth4.get("k_eff_pool_size_collinearity", {})
    demo_norm = demo.groupby("donor_or_lineage")["K_eff_norm_by_N"].median().to_dict()
    lin_norm = lin_pre.set_index("donor_or_lineage")["median_K_eff_norm_by_N"].to_dict()
    spearman_kn = float(stats.spearmanr(demo["K_eff"], demo["n_tumor_vertices"])[0])
    add("fix1_K_eff_norm_by_N_identity_and_collinearity",
        "K_eff_norm_by_N" in demo.columns
        and "median_K_eff_norm_by_N" in lin_pre.columns
        and bool(np.allclose(demo["K_eff_norm_by_N"].astype(float),
                             demo["K_eff"].astype(float) / demo["n_tumor_vertices"].astype(float),
                             rtol=0.0, atol=1e-12))
        and abs(float(dist["K_eff_norm_by_N_median"])
                - float(demo["K_eff_norm_by_N"].median())) <= 1e-15
        and all(abs(float(lin_norm[d]) - float(demo_norm[d])) <= 1e-15 for d in lin_norm)
        and kc.get("normalized_column") == "K_eff_norm_by_N = K_eff / n_tumor_vertices"
        and "collinear" in kc.get("collinearity_statement", "").lower()
        and "does not identify a biological cluster count" in kc.get("collinearity_statement", "").lower()
        and abs(float(kc.get("spearman_raw_K_eff_vs_n_tumor_vertices", -9)) - spearman_kn) <= 1e-12
        and kc2.get("identifiability_limit") == kc.get("identifiability_limit")
        and "collinear" in kc.get("identifiability_limit", "").lower(),
        {"K_eff_norm_by_N_median": float(demo["K_eff_norm_by_N"].median()),
         "spearman_K_eff_vs_N": spearman_kn})
    mp = pd.read_csv(OUT / "diagnostics/mp_and_kish_peff.csv")
    lin = pd.read_csv(OUT / "diagnostics/complexity_lineage_level.csv")
    ret = pd.read_csv(OUT / "diagnostics/retention_curve_by_k.csv")
    logo = pd.read_csv(OUT / "diagnostics/module_decomposition_and_logo.csv")
    exp_m = {"Br11": 2, "Br16": 29, "Br39": 1, "Br57": 1, "Br61": 3, "Brx50": 1, "LM2": 8}
    got_m = {str(r_.donor_or_lineage): int(r_.m_p) for r_ in mp.itertuples()}
    peff_expected = 45.0 ** 2 / float(sum(v * v for v in exp_m.values()))
    cal_statuses = set(demo["cal_status"].astype(str))
    add("diagnostics_mp_kish_lineage_retention_complete",
        len(mp) == 7 and got_m == exp_m
        and set(mp["P_total_pairs"]) == {45}
        and set(mp["sum_m_p_sq"]) == {921}
        and bool(np.allclose(mp["P_eff_kish"].astype(float), peff_expected, rtol=0.0, atol=1e-12))
        and abs(float(tech["kish_peff"]["P_eff_kish"]) - peff_expected) <= 1e-12
        and len(lin) == 7 and set(lin["donor_or_lineage"].astype(str)) == set(exp_m)
        and len(ret) == 49 and set(ret["k"]) == set(range(2, 9))
        and len(logo) == 180 and set(logo["module"]) == {
            "adhesion_desmosome", "stemness", "hypoxia", "epithelial"}
        and cal_statuses.issubset({"OK", "INSUFFICIENT_SINGLE_POOL", "INSUFFICIENT_VALID_REPLICATES"})
        and int((demo["cal_status"] == "INSUFFICIENT_SINGLE_POOL").sum())
            == int((demo["n_single_pool"] < demo["k"] + 5).sum())
        and int((demo["cal_status"] == "OK").sum()) >= 35
        and demo_summary.get("distribution_summary", {}).get("n_cal_OK")
            == int((demo["cal_status"] == "OK").sum())
        and float(demo["certified_gap_tumor_only"].max()) <= 1e-8,
        {"n_cal_OK": int((demo["cal_status"] == "OK").sum()),
         "n_cal_insufficient_single_pool": int((demo["cal_status"] == "INSUFFICIENT_SINGLE_POOL").sum()),
         "P_eff_kish": peff_expected, "m_p": got_m})

    # 8) WP-V2-5 / WP-V2-6 blockers and frozen WP12 provenance preserved.
    st5 = json.loads((OUT / "calibration/physical_pool_calibration_selftest.json").read_text(encoding="utf-8"))
    proof5 = json.loads((OUT / "calibration/wp_v2_5_blocker_proof.json").read_text(encoding="utf-8"))
    add("physical_pool_blocker_proven_and_selftest_synthetic",
        st5.get("overall_status") == "PASS" and st5.get("checks_passed") == 8
        and st5.get("synthetic_self_test") is True
        and proof5.get("status") == "BLOCKED_EXTERNAL_EVIDENCE_OR_ACTION"
        and proof5.get("local_absence_proven") is True
        and proof5.get("eligible_local_dataset_count") == 0
        and proof5.get("blocker_id") == "B-01")
    breg = (STATE / "blocker_register.md").read_text(encoding="utf-8")
    add("blocker_register_b01_b02_b03",
        "| B-01 |" in breg and "PROVEN_EXTERNAL_REQUIRED" in breg
        and "| B-02 |" in breg and "PRESERVED" in breg
        and "| B-03 |" in breg and "PRESERVED" in breg)
    mat = json.loads((OUT / "audits/wp12_validation_matrix_audit.json").read_text(encoding="utf-8"))
    ev = json.loads((OUT / "audits/evidence_ev02_partials_audit.json").read_text(encoding="utf-8"))
    pan = json.loads((OUT / "audits/gene_panel_40_audit.json").read_text(encoding="utf-8"))
    add("wp12_matrix_248_31_all_phase_I",
        mat["matrix"]["rows"] == 248 and mat["matrix"]["datasets"] == 31
        and mat["matrix"]["manifest_consistency_mismatches"] == 0
        and mat["phi_mapping"]["phase_counts"] == {"PHASE_I_BIAS_WALL": 31})
    # Independently recompute exact gate-status vector duplicate scope from frozen matrix.
    src_mat = pd.read_csv(ROOT / "results/celluquence_wp12_independent_cohort_discovery_20261218/WP12_VALIDATION_GATE_MATRIX.csv")
    piv = src_mat.pivot(index="dataset_id", columns="gate_id", values="status").sort_index()
    gates = [f"E{i}" for i in range(1, 9)]
    piv = piv[gates]
    bin_vec = piv.eq("PASS").astype(int).astype(str).agg("".join, axis=1)
    tern_vec = piv.replace({"PASS": 2, "FAIL": 1, "BLOCKED": 0}).astype(int).astype(str).agg("".join, axis=1)

    def _scope(vec):
        vc = vec.value_counts()
        return {
            "n": int(len(vec)), "unique": int(vc.size),
            "dup_vectors": int((vc > 1).sum()),
            "pairs": int(sum(int(c) * (int(c) - 1) // 2 for c in vc)),
        }

    b_exp = _scope(bin_vec)
    t_exp = _scope(tern_vec)
    dup = mat["matrix"]["pairwise_exact_integer_vector_duplicate_scope"]
    bj = dup["binary_PASS1_else0"]
    tj = dup["ternary_BLOCKED0_FAIL1_PASS2"]
    e1e7_recomp = int(sum(
        all(row[g] == "PASS" for g in gates[:7]) and row[gates[7]] != "PASS"
        for _, row in piv.iterrows()
    ))
    add("wp12_duplicate_scope_and_e1e7_e8_audit",
        b_exp == {"n": 31, "unique": 8, "dup_vectors": 5, "pairs": 114}
        and t_exp == {"n": 31, "unique": 10, "dup_vectors": 5, "pairs": 105}
        and bj["n_cohorts"] == 31 and bj["n_unique_vectors"] == 8
        and bj["n_vectors_with_duplicates"] == 5 and bj["identical_unordered_pairs"] == 114
        and bj["total_unordered_pairs"] == 465
        and tj["n_cohorts"] == 31 and tj["n_unique_vectors"] == 10
        and tj["n_vectors_with_duplicates"] == 5 and tj["identical_unordered_pairs"] == 105
        and tj["total_unordered_pairs"] == 465
        and mat["phi_mapping"]["e1_e7_pass_e8_fail_count"] == e1e7_recomp == 0
        and mat["phi_mapping"]["e1_e7_pass_e8_fail_datasets"] == []
        and mat["phi_mapping"]["structural_E4_fail_count"] == 31
        and mat["phi_mapping"]["E8_fail_count"] == 31,
        {"binary": b_exp, "ternary": t_exp, "e1_e7_pass_e8_fail": e1e7_recomp})
    rawd = mat["matrix"].get("raw_count_matrix_exact_integer_column_deduplication", {})
    gate_ties = mat["matrix"].get("gate_status_vector_ties_are_not_raw_count_matrix_duplicates")
    cw_path = ROOT / rawd.get("duplicate_crosswalk_csv", "")
    cw = pd.read_csv(cw_path) if cw_path.is_file() else pd.DataFrame()
    audit_csv = ROOT / rawd.get("wp11_raw_data_audit_csv", "")
    audit_df = pd.read_csv(audit_csv) if audit_csv.is_file() else pd.DataFrame()
    raw_ok = (
        rawd.get("documented_pair") == ["GSE86978", "GSE51827"]
        and rawd.get("duplicate_crosswalk_rows") == 20
        and len(cw) == 20
        and cw["exact_integer_vector_identity"].astype(str).str.lower().eq("true").all()
        and cw["description_matches_exact_match"].astype(str).str.lower().eq("true").all()
        and rawd.get("all_rows_exact_integer_vector_identity_true") is True
        and rawd.get("all_rows_description_matches_exact_match_true") is True
        and rawd.get("gse86978_duplicate_columns") == 20
        and rawd.get("gse51827_matched_columns") == 20
        and rawd.get("duplicate_crosswalk_sha256") == sha256_file(cw_path)
        and rawd.get("wp11_raw_data_audit_entries") == len(audit_df) == 6
        and rawd.get("wp11_audited_accessions_count") == 10
        and rawd.get("wp11_audited_accessions_overlap_wp12_count") == 5
        and rawd.get("wp12_manifest_accessions_count") == 31
        and rawd.get("pairwise_raw_matrix_dedup_audited_all_31_wp12_accessions") is False
        and gate_ties is True
        and "distinct from the 8-gate status-vector ties" in rawd.get("scope_statement", "")
        and "not audited" in rawd.get("honest_scope_note", "").lower()
        and rawd.get("wp11_raw_data_audit_sha256") == sha256_file(audit_csv)
    )
    add("fix4_wp12_raw_matrix_dedup_vs_gate_vector_scope", raw_ok,
        {"pair": rawd.get("documented_pair"), "crosswalk_rows": len(cw),
         "wp11_audit_entries": len(audit_df),
         "audited_all_31": rawd.get("pairwise_raw_matrix_dedup_audited_all_31_wp12_accessions")})
    add("ev02_http500_partials10_and_post_d10_state",
        ev["register"]["partial_count"] == 10
        and ev["ev02"]["http_status"] == "500"
        and ev["ev02"]["local_file_byte_check"] is True
        and ev["wp12_post_d10_state"]["register_rows"] == 10
        and ev["wp12_post_d10_state"]["manifest_entries"] == 17
        and ev["wp12_post_d10_state"]["finalisation_total_checks"] == 720
        and ev["wp12_post_d10_state"]["finalisation_checks_passed"] == 720
        and ev["wp12_post_d10_state"]["phrase_live_response_bodies_not_archived_present"] is True)
    add("panel40_annotation_not_recorded",
        pan["panel"]["rows"] == 40 and pan["panel"]["unique_gene_symbols"] == 40
        and pan["annotation_release"]["status"] == "NOT_RECORDED"
        and pan["sources"]["frozen_wp4"]["sha256"] == WP4_SHA)

    # 9) Figures, synthesis/handoff, root-cause register and closure manifests.
    fig_files = sorted(p for p in (OUT / "figures").iterdir() if p.is_file())
    pngs = [p for p in fig_files if p.suffix == ".png"]
    svgs = [p for p in fig_files if p.suffix == ".svg"]
    dpis = [png_dpi(p) for p in pngs]
    fig_manifest = json.loads((OUT / "wp_v2_7_figures.json").read_text(encoding="utf-8"))
    preserved_expected = {
        "figures/fig1_identifiability_phase_diagram.png":
            "f231f3d1fc23db627956a92880ebf929cf435be659da3f786dc82f5d6eece5a3",
        "figures/fig1_identifiability_phase_diagram.svg":
            "382a43c2babbd02a199b8bd011d110a3bd14e1e32487defe72a0c8ff08cc2363",
        "figures/fig2_design_frontier.png":
            "964329565e45bae7f80f524a9f6e9a668c4d85d3cc151bc7bcef613e5f07d912",
        "figures/fig2_design_frontier.svg":
            "9754253f2fb3e8b1e1abb9450bc9745da31a500e3fc7922d6715056ea13c262b",
        "figures/fig3_small_p_inference.png":
            "50e4aa3aa443b5bc927cc1866f53df7a5ba90dccc36de27d134c08c4a7f9e8f2",
        "figures/fig3_small_p_inference.svg":
            "5bb47c7e449919132c652e160451c5164f1c313745681639ec84abfd3acbc873",
        "figures/fig5_exploratory_diagnostics.png":
            "3c518906182939aa013e7c4278bde4c7adb5be003f49ff1d14d5188873c2ef30",
        "figures/fig5_exploratory_diagnostics.svg":
            "0a8d0d846f70786ba25ec3aeac943511f402fda442cea19778d80a955d69eb96",
    }
    fig_files_map = {f["path"]: f["sha256"] for f in fig_manifest.get("files", [])}
    regenerated_only = fig_manifest.get("regenerated_only", [])
    note = fig_manifest.get("fig4_rho_basis_note", "")
    add("five_figure_pairs_svg_and_300dpi_png",
        len(fig_files) == 10 and len(pngs) == 5 and len(svgs) == 5
        and {p.stem for p in pngs} == {p.stem for p in svgs}
        and fig_manifest.get("contract_version") == "WP-V2-7-FIGURES-v2.3"
        and fig_manifest.get("checks") == "6/6"
        and len(fig_manifest.get("files", [])) == 10
        and all(sha256_file(OUT / f["path"]) == f["sha256"] for f in fig_manifest["files"])
        and regenerated_only == [
            "figures/fig4_comparator_scorecard.png",
            "figures/fig4_comparator_scorecard.svg",
        ]
        and set(fig_manifest.get("preserved_unchanged", [])) == set(preserved_expected)
        and all(fig_files_map.get(k) == v for k, v in preserved_expected.items())
        and "rho_basis='modules'" in note and "U_dissoc" in note
        and all(d is not None and abs(d[0] - 300) <= 0.5 and abs(d[1] - 300) <= 0.5 for d in dpis),
        {"contract": fig_manifest.get("contract_version"),
         "regenerated_only": regenerated_only,
         "preserved_count": len(fig_manifest.get("preserved_unchanged", []))})
    rep_files = sorted(p.name for p in (OUT / "report").iterdir() if p.is_file())
    add("report_four_files_and_handoff", rep_files == [
        "EXECUTIVE_HANDOFF_V2.md", "TIER2_CLOSURE_STATUS.json",
        "TIER2_FINAL_SYNTHESIS.md", "TIER2_REPRODUCIBILITY.md"])
    report_txt = (OUT / "report/TIER2_FINAL_SYNTHESIS.md").read_text(encoding="utf-8")
    handoff_txt = (OUT / "report/EXECUTIVE_HANDOFF_V2.md").read_text(encoding="utf-8")
    closure = json.loads((OUT / "report/TIER2_CLOSURE_STATUS.json").read_text(encoding="utf-8"))
    post_manifest_lines = [
        ln for ln in (OUT / "baseline_hashes_post.sha256").read_text(encoding="utf-8").splitlines()
        if ln.strip()
    ]
    wp4_manifest_sha = None
    for ln in post_manifest_lines:
        digest, rp = ln.split("  ", 1)
        if rp == rel(WP4):
            wp4_manifest_sha = digest
            break
    wp4_sha_ok = (
        wp4_manifest_sha is not None
        and len(wp4_manifest_sha) == 64
        and wp4_manifest_sha == WP4_SHA
        and wp4_manifest_sha == sha256_file(WP4)
    )
    add("wp4_sha256_manifest_matches_frozen_and_64hex", wp4_sha_ok, wp4_manifest_sha)
    phrases_ok = (
        PHRASES["program"] in report_txt and PHRASES["scientific"] in report_txt
        and PHRASES["track_a"] in report_txt and PHRASES["track_b"] in report_txt
        and PHRASES["arm_b"] in report_txt and PHRASES["ev02_phrase"] in report_txt
        and PHRASES["closure"] in report_txt and PHRASES["closure"] in handoff_txt
        and "720/720" in report_txt and "D-01" in report_txt and "D-10" in report_txt
        and "10 partial" in report_txt and "NOT_RECORDED" in report_txt
        and "BLOCKED_NO_PURIFIED_EXTERNAL_ESCORT_REF_ON_DISK" in report_txt
        and "BLOCKED_NO_PURIFIED_EXTERNAL_ESCORT_REF_ON_DISK" in handoff_txt
        and "<script" not in handoff_txt.lower()
        and closure.get("programme_status") == PHRASES["program"]
        and closure.get("scientific_status") == PHRASES["scientific"]
        and closure.get("track_a_status") == PHRASES["track_a"]
        and closure.get("track_b_status") == PHRASES["track_b"]
        and closure.get("arm_b_status") == PHRASES["arm_b"]
        and closure.get("closure_token") == PHRASES["closure"]
        and closure.get("all_six_conditions_pass") is True
        and len(closure.get("global_exit_contract", [])) == 6
        and all(c.get("pass") is True for c in closure.get("global_exit_contract", []))
        and "36,450" in report_txt and "6,075" in report_txt and "14,580" in report_txt
        and "U_dissoc" in report_txt and "20/20" in report_txt and "B=2000" in report_txt
        and "GSE86978" in report_txt and "GSE51827" in report_txt
        and "not audited across all 31" in report_txt
        and "36450" in handoff_txt and "6075" in handoff_txt
        and closure.get("key_results", {}).get("phase_grid_rows") == 36450
        and closure.get("key_results", {}).get("design_frontier_rows") == 6075
        and closure.get("key_results", {}).get("phase_grid_unique_non_P_configurations") == 6075
        and closure.get("key_results", {}).get("design_frontier_P_collapsed_out") is True
        and closure.get("key_results", {}).get("exploratory_demo_dissociation_subspace_rank") == 20
        and closure.get("key_results", {}).get("lineage_clustered_bootstrap_B") == 2000
        and closure.get("key_results", {}).get("retention_threshold_sweep_rows") == 32
        and closure.get("key_results", {}).get("wp12_raw_matrix_dedup_pair") == ["GSE86978", "GSE51827"]
        and closure.get("key_results", {}).get("wp12_raw_matrix_dedup_audited_all_31") is False
        and closure.get("key_results", {}).get("methods_benchmark_rows") == 980
        and closure.get("key_results", {}).get("literature_comparator_rows") == 198
        and closure.get("key_results", {}).get("literature_comparator_contract_version")
            == "WP-V2-3-LITERATURE-COMPARATOR-v2.3"
        and closure.get("key_results", {}).get("literature_effect_labels")
            == ["ALT_EFFECT", "NULL_EFFECT"]
        and closure.get("key_results", {}).get("literature_neutral_baseline_max_fpr_c4_c5_c6")
            <= 0.10
        and closure.get("key_results", {}).get("frozen_wp4_sha256") == wp4_manifest_sha
        and closure.get("frozen_wp4_sha256") == wp4_manifest_sha
        and closure.get("key_results", {}).get("figures_contract_version")
            == "WP-V2-7-FIGURES-v2.3"
        and closure.get("key_results", {}).get("fig4_regenerated_only") == [
            "figures/fig4_comparator_scorecard.png",
            "figures/fig4_comparator_scorecard.svg",
        ]
        and closure.get("key_results", {}).get("kstar_recovery_rows") == 6
        and closure.get("key_results", {}).get("root_cause_register_entries") == 13
        and "NULL_EFFECT" in report_txt and "ALT_EFFECT" in report_txt
        and "rho_basis=\"modules\"" in report_txt
        and "fig5" in report_txt and "fig4" in report_txt
    )
    add("pinned_status_phrases_and_no_overclaim", phrases_ok)
    add("wp12_phrase_and_state_in_report",
        "Live response bodies were not archived" in report_txt
        and "EV-02 HTTP `500`" in report_txt
        and "17-entry" in report_txt and "10 register rows" in report_txt)
    rc_path = STATE / "root_cause_register.jsonl"
    rc_lines = [ln for ln in rc_path.read_text(encoding="utf-8").splitlines() if ln.strip()]
    rc_objs = []
    try:
        rc_objs = [json.loads(ln) for ln in rc_lines]
    except Exception:
        rc_objs = []
    add("root_cause_register_13_rows_repaired",
        len(rc_lines) == 13 and len(rc_objs) == len(rc_lines)
        and [o.get("defect_id") for o in rc_objs]
            == [f"RC-V2-{i:02d}" for i in range(1, 14)]
        and all(o.get("defect") and o.get("root_cause") and o.get("repair") and o.get("files")
                and o.get("status") == "REPAIRED_AND_VERIFIED" for o in rc_objs),
        {"entries": len(rc_lines), "bytes": rc_path.stat().st_size})

    # 10) SHA256SUMS covering scripts + mission results except mutable state/ and itself.
    sums_path = OUT / "SHA256SUMS.txt"
    entries = []
    for base in [ROOT / "scripts" / "celluquence_v2", OUT]:
        for p in sorted(p for p in base.rglob("*") if p.is_file()):
            rp = rel(p)
            if "__pycache__" in p.parts or p.suffix == ".pyc":
                continue
            if rp in {
                "results/celluquence_v2_model_hardening/state/",
                "results/celluquence_v2_model_hardening/SHA256SUMS.txt",
                "results/celluquence_v2_model_hardening/wp_v2_9_redteam_report.json",
            } or rp.startswith("results/celluquence_v2_model_hardening/state/"):
                continue
            entries.append(f"{sha256_file(p)}  {rp}")
    entries.sort(key=lambda x: x.split("  ", 1)[1])
    sums_path.write_text("\n".join(entries) + "\n", encoding="utf-8")
    sums_ok = True
    for ln in entries:
        h, rp = ln.split("  ", 1)
        if sha256_file(ROOT / rp) != h:
            sums_ok = False
    add("sha256sums_written_and_verifies", len(entries) >= 50 and sums_ok, {"entries": len(entries)})
    detailed_path = OUT / "HARDENED_V2_3_DETAILED_REPORT.md"
    detailed_txt = detailed_path.read_text(encoding="utf-8") if detailed_path.is_file() else ""
    report_paths = [REP_f for REP_f in sorted((OUT / "report").iterdir()) if REP_f.is_file()]
    report_texts = {p.name: p.read_text(encoding="utf-8") for p in report_paths}
    report_texts["HARDENED_V2_3_DETAILED_REPORT.md"] = detailed_txt
    all_report_texts = "\n".join(report_texts.values())
    stale_ok = (
        "Four Tier 2.2 repairs" not in all_report_texts
        and "Tensor/COPY" not in all_report_texts
    )
    retention_rows_ok = all(
        row in detailed_txt
        for row in [
            "| 0.10 | 45 | 45 | 0 |",
            "| 0.25 | 45 | 45 | 0 |",
            "| 0.50 | 45 | 22 | 23 |",
            "| 0.75 | 45 | 2 | 43 |",
        ]
    )
    sha_occ = {}
    sha_occ_ok = True
    for name, txt in report_texts.items():
        found = regex.findall(r"\b[0-9a-f]{48,}\b", txt)
        sha_occ[name] = found
        if not found or any(x != wp4_manifest_sha or len(x) != 64 for x in found):
            sha_occ_ok = False
    typo = "6bd0e95655b3401f3367efe75c9fdd6b643c3428bc3c9feaee45f5fb53d7418"
    nits_ok = (
        detailed_path.is_file()
        and "13 entries" in detailed_txt
        and "RC-V2-11" in detailed_txt and "RC-V2-12" in detailed_txt
        and "RC-V2-13" in detailed_txt
        and f"SHA256SUMS.txt` ({len(entries)} entries)" in detailed_txt
        and stale_ok
        and retention_rows_ok
        and 'rho_basis="modules"' in detailed_txt
        and "U_dissoc" in detailed_txt
        and "NULL_EFFECT" in detailed_txt and "ALT_EFFECT" in detailed_txt
        and "S2_nonpanel_3x_denominator_dilution" in detailed_txt
        and typo not in all_report_texts
        and sha_occ_ok
        and wp4_manifest_sha in detailed_txt
        and wp4_manifest_sha in report_texts.get("TIER2_FINAL_SYNTHESIS.md", "")
    )
    add("report_nits_retention_table_and_exact_wp4_sha_occurrences",
        nits_ok,
        {"sha_occurrences": {k: sorted(set(v)) for k, v in sha_occ.items()},
         "retention_rows_ok": retention_rows_ok,
         "stale_ok": stale_ok,
         "sha256sums_entries_in_report": len(entries)})

    add("environment_thread_vars_4",
        all(os.environ.get(v) == "4" for v in THREAD_VARS),
        {v: os.environ.get(v) for v in THREAD_VARS})

    # Final check: reports must state this exact red-team check total X/X.
    expected_total = len(checks) + 1
    display = f"{expected_total}/{expected_total}"
    add("reports_print_exact_redteam_check_total",
        display in detailed_txt
        and display in report_texts.get("TIER2_FINAL_SYNTHESIS.md", "")
        and display in report_texts.get("EXECUTIVE_HANDOFF_V2.md", "")
        and display in report_texts.get("TIER2_REPRODUCIBILITY.md", "")
        and closure.get("key_results", {}).get("redteam_checks_display") == display
        and closure.get("key_results", {}).get("redteam_checks_total") == expected_total,
        {"expected_total": expected_total,
         "report_closure_display": closure.get("key_results", {}).get("redteam_checks_display")})

    passed = sum(1 for c in checks if c["pass"])
    total = len(checks)
    ok = passed == total
    report = {
        "utc": utc_now(),
        "wp": "WP-V2-9",
        "engine": "python_fallback",
        "status": "REDTEAM_PASS" if ok else "REDTEAM_FAIL",
        "checks_passed": passed,
        "checks_total": total,
        "overall_status": "PASS" if ok else "FAIL",
        "checks": checks,
        "verification_status_snapshot": ver_status,
        "ledger_status_snapshot": ledger_map,
        "closure_token": PHRASES["closure"] if ok else None,
        "baseline": {
            "pre_entries": len(pre_lines),
            "post_entries": len(post_lines),
            "zero_diff": post_lines == pre_lines,
            "pre_sha256": sha256_file(pre_path),
            "post_sha256": sha256_file(post_path),
        },
        "sha256sums": {"path": "SHA256SUMS.txt", "entries": len(entries),
                       "sha256": sha256_file(sums_path),
                       "excluded": ["state/", "SHA256SUMS.txt", "wp_v2_9_redteam_report.json"]},
        "frozen_wp4_sha256": sha256_file(WP4),
    }
    report_path = OUT / "wp_v2_9_redteam_report.json"
    report_path.write_text(json.dumps(report, indent=2), encoding="utf-8")

    print(json.dumps({
        "wp": "WP-V2-9", "status": report["status"],
        "checks": f"{passed}/{total}",
        "failed": [c["name"] for c in checks if not c["pass"]],
        "baseline_zero_diff": post_lines == pre_lines,
        "sha256sums_entries": len(entries),
        "closure_token": report["closure_token"],
    }, indent=2))
    if ok:
        with (STATE / "execution.log").open("a", encoding="utf-8") as f:
            f.write(f"{utc_now()} | WP-V2-9 | python3 scripts/celluquence_v2/py_bridge/celluquence_v2_redteam.py | "
                    f"exit=0 | checks={passed}/{total} | baseline_zero_diff=true | "
                    f"{PHRASES['closure']} | engine=python_fallback\n")
        print(PHRASES["closure"])
        return 0
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
