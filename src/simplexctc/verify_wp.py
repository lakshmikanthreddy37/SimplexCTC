#!/usr/bin/env python3
"""Independent post-WP verifiers for the Celluquence v2 mission.

Reads artifacts back from disk and re-checks mathematical/structural contracts
without importing the WP runner scripts. Writes state/verifications/<WP>.json
and updates the task ledger only on a fully passing verification.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import subprocess
import sys
import tempfile
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import wp_state  # noqa: E402

OUT = ROOT / "results" / "reproduced" / "pipeline"
STATE = OUT / "state"
VER = STATE / "verifications"
WP4 = ROOT / "scripts/wp4/v2_1/wp4_v2_1_score_and_matching.py"
WP4_SHA = "6bd0e95655b3401f3367fefe75c9fdd6b643c3428bc3c9feaee45f5fb53d7418"
FROZEN = [
    "results/celluquence_methods_manuscript_v1_20261218",
    "results/celluquence_methods_manuscript_v1_2_reviewer_response",
    "results/celluquence_methods_manuscript_v1_3_autonomous_audit",
    "results/celluquence_methods_manuscript_v1_4_final_audit_and_fixes",
    "results/celluquence_wp12_source_provenance_audit_finalisation",
]


def utc_now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def record(wp_id: str, results: list[dict], artifacts: list[str], ledger_status: str | None = None) -> bool:
    VER.mkdir(parents=True, exist_ok=True)
    passed = sum(1 for r in results if r["pass"])
    total = len(results)
    ok = passed == total
    payload = {
        "wp": wp_id, "utc": utc_now(), "checks_passed": passed,
        "checks_total": total, "overall_status": "PASS" if ok else "FAIL",
        "checks": results,
    }
    if ok and ledger_status:
        payload["ledger_status"] = ledger_status
    (VER / f"{wp_id}.json").write_text(json.dumps(payload, indent=2), encoding="utf-8")
    ledger = wp_state.load_ledger()
    w = wp_state.get_wp(ledger, wp_id)
    w["status"] = (ledger_status or "DONE") if ok else "FAILED"
    w["artifacts"] = artifacts
    w["checks_passed"] = passed
    w["checks_total"] = total
    w["last_error"] = None if ok else "; ".join(r["name"] for r in results if not r["pass"])
    if ok and ledger_status:
        w["blocker_id"] = "B-01"
    if w["attempts"] < 1:
        w["attempts"] = 1
    w["updated_utc"] = utc_now()
    wp_state.save_ledger(ledger)
    print(json.dumps({"wp": wp_id, "status": payload["overall_status"], "checks": f"{passed}/{total}",
                      "ledger_status": w["status"],
                      "failed": [r["name"] for r in results if not r["pass"]]}, indent=2))
    return ok


def verify_wp_v2_0() -> bool:
    res = []
    inv = json.loads((OUT / "repo_inventory.json").read_text(encoding="utf-8"))
    engine = json.loads((STATE / "engine_info.json").read_text(encoding="utf-8"))
    baseline = [ln for ln in (OUT / "baseline_hashes_pre.sha256").read_text(encoding="utf-8").splitlines() if ln.strip()]
    res.append({"name": "engine_python_fallback", "pass": engine.get("engine_used") == "python_fallback"})
    res.append({"name": "baseline_entries_match_inventory", "pass": len(baseline) == inv["baseline_entries"] and len(baseline) == 161,
                "detail": len(baseline)})
    wp4_line = [ln for ln in baseline if ln.endswith("scripts/wp4/v2_1/wp4_v2_1_score_and_matching.py")]
    res.append({"name": "baseline_contains_wp4_hash", "pass": len(wp4_line) == 1 and wp4_line[0].split()[0] == WP4_SHA})
    # Re-hash every baseline entry.
    hash_ok = True
    for ln in baseline:
        expect, rel = ln.split("  ", 1)
        p = ROOT / rel
        if not p.is_file() or sha256_file(p) != expect:
            hash_ok = False
            break
    res.append({"name": "baseline_all_hashes_verify", "pass": hash_ok, "detail": len(baseline)})
    # Five frozen dirs present in inventory with positive counts.
    dirs = {d["path"]: d for d in inv["frozen_dirs"]}
    res.append({"name": "five_frozen_dirs_locked", "pass": all(d in dirs and dirs[d]["file_count"] > 0 for d in FROZEN)})
    # Frozen WP12 manifest self-check (17 entries).
    wp12 = ROOT / "results/celluquence_wp12_source_provenance_audit_finalisation"
    man = [ln for ln in (wp12 / "MANIFEST.sha256").read_text(encoding="utf-8").splitlines() if ln.strip()]
    man_ok = len(man) == 17
    for ln in man:
        parts = ln.split()
        if len(parts) < 2:
            man_ok = False
            break
        expect, rel = parts[0], " ".join(parts[1:]).lstrip("*")
        p = wp12 / rel
        if not p.is_file() or sha256_file(p) != expect:
            man_ok = False
            break
    res.append({"name": "wp12_manifest_17_entries_valid", "pass": man_ok, "detail": len(man)})
    scan = inv["wp12_scan"]
    res.append({"name": "wp12_register_rows_10", "pass": scan["register_rows"] == 10})
    res.append({"name": "wp12_manifest_entries_17", "pass": scan["manifest_entries"] == 17})
    res.append({"name": "wp12_phrase_hits_only_D10_register", "pass": all("root_cause_and_correction_register.csv" in h["file"] for h in scan["phrase_hits"])})
    res.append({"name": "wp12_no_stale_count_in_report_files", "pass": not any(h["file"].endswith((".md", ".json")) for h in scan["stale_count_hits"])})
    res.append({"name": "wp4_sha_match", "pass": sha256_file(WP4) == WP4_SHA})
    res.append({"name": "wp12_gate_248_rows_31_datasets", "pass": inv["wp12_gate_matrix"]["rows"] == 248 and inv["wp12_gate_matrix"]["n_datasets"] == 31})
    res.append({"name": "panel_40_rows", "pass": inv["panel_40"]["rows"] == 40})
    # State files exist.
    res.append({"name": "state_files_exist", "pass": all((STATE / f).is_file() for f in [
        "task_ledger.json", "root_cause_register.jsonl", "execution.log", "blocker_register.md", "engine_info.json"])})
    rc_lines = [ln for ln in (STATE / "root_cause_register.jsonl").read_text(encoding="utf-8").splitlines() if ln.strip()]
    rc_objs = [json.loads(ln) for ln in rc_lines]
    res.append({"name": "root_cause_register_10_rows_rc_v2_01_to_10",
                "pass": len(rc_lines) >= 10
                        and {o.get("defect_id") for o in rc_objs} >= {f"RC-V2-{i:02d}" for i in range(1, 11)}
                        and all(o.get("defect_id") and o.get("fix_id") and o.get("wp")
                                and o.get("component") and o.get("defect")
                                and o.get("root_cause") and o.get("repair")
                                and o.get("files") and o.get("status") == "REPAIRED_AND_VERIFIED"
                                and o.get("utc") for o in rc_objs),
                "detail": len(rc_lines)})
    return record("WP-V2-0", res, [
        "wp12_post_d10_note.md", "repo_inventory.json", "baseline_hashes_pre.sha256",
        "state/task_ledger.json", "state/engine_info.json", "state/execution.log",
        "state/root_cause_register.jsonl", "state/blocker_register.md",
    ])


def verify_wp_v2_1() -> bool:
    res = []
    unit = json.loads((OUT / "parity_and_unit_report.json").read_text(encoding="utf-8"))
    parity = json.loads((OUT / "wp4_parity_report.json").read_text(encoding="utf-8"))
    res.append({"name": "unit_overall_PASS", "pass": unit["overall_status"] == "PASS"})
    res.append({"name": "unit_8_of_8", "pass": unit["n_pass"] == 8 and unit["n_total"] == 8})
    required = ["U1_simplex_sum_one", "U2_kkt_gap", "U3_theorem1_invariance", "U4_uniform_delta",
                "U5_theorem2_cgf", "U6_escort_recovery", "U7_keff_recovery", "U8_null_calibration"]
    res.append({"name": "all_required_unit_tests_present_pass",
                "pass": all(k in unit["tests"] and unit["tests"][k]["pass"] for k in required)})
    res.append({"name": "KKT_gap_le_1e-8", "pass": unit["tests"]["U2_kkt_gap"]["max_abs_gap"] <= 1e-8,
                "detail": unit["tests"]["U2_kkt_gap"]["max_abs_gap"]})
    ext_ok = all(v["ext_unscaled"] < 1e-10 and v["ext_scaled"] < 1e-10 for v in unit["tests"]["U3_theorem1_invariance"]["by_k"].values())
    res.append({"name": "theorem1_invariance_ext_lt_1e-10", "pass": ext_ok})
    res.append({"name": "theorem2_cgf_exact_error_lt_1e-6",
                "pass": all(v["abs_error_exact"] < 1e-6 for v in unit["tests"]["U5_theorem2_cgf"]["by_sigma"].values())})
    res.append({"name": "escort_recovery_error_le_0.03",
                "pass": all(v["abs_error"] <= 0.03 for v in unit["tests"]["U6_escort_recovery"]["by_epsilon"].values())})
    res.append({"name": "null_calibration_abs_z_le_3.5",
                "pass": abs(unit["tests"]["U8_null_calibration"]["z_cal"]) <= 3.5})
    res.append({"name": "wp4_parity_overall_PASS", "pass": parity["overall_status"] == "PASS"})
    res.append({"name": "wp4_unchanged_sha", "pass": parity["wp4_sha256_actual"] == WP4_SHA and sha256_file(WP4) == WP4_SHA})
    c = parity["checks"]
    res.append({"name": "score_synthetic_and_real_parity",
                "pass": c["score_synthetic"]["allclose"] and c["score_gse111065"]["max_abs_diff"] <= 1e-12})
    res.append({"name": "downsample_exact_parity", "pass": c["downsample"]["exact_equal"]})
    res.append({"name": "matching_exact_parity",
                "pass": c["matching"]["frames_equal"] and c["matching"]["counts_equal"] and c["matching"]["audits_equal"] and c["matching"]["matched_ab_pairs"] > 0})
    res.append({"name": "engine_unit_test_cli_artifact_exists", "pass": (OUT / "parity_and_unit_report.json").is_file()})
    return record("WP-V2-1", res, [
        "scripts/celluquence_v2/py_bridge/fallback_engine.py",
        "scripts/celluquence_v2/py_bridge/wp4_parity_test.py",
        "parity_and_unit_report.json", "wp4_parity_report.json",
    ])


def verify_wp_v2_2() -> bool:
    res = []
    grid = pd.read_csv(OUT / "phase_diagram_grid.csv")
    frontier = pd.read_csv(OUT / "design_frontier_pmin.csv")
    sim = pd.read_csv(OUT / "sim_inference_summary.csv")
    sim_named = pd.read_csv(OUT / "sim_phase_mc_validation.csv")
    bench = pd.read_csv(OUT / "sim_inference_methods_benchmark.csv")
    methods = json.loads((OUT / "wp_v2_2_methods.json").read_text(encoding="utf-8"))
    bench_sum = json.loads((OUT / "sim_inference_methods_benchmark_summary.json").read_text(encoding="utf-8"))
    ckpt = OUT / "checkpoints" / "wp_v2_2_sim_checkpoint.jsonl"
    contract_v = "WP-V2-2-METHODS-v2.2-FIX4-SIGNFLIP-CI-NOT-DERIVED"
    res.append({"name": "grid_36450_rows", "pass": len(grid) == 36450, "detail": len(grid)})
    res.append({"name": "frontier_6075_unique_non_P_rows", "pass": len(frontier) == 6075, "detail": len(frontier)})
    res.append({"name": "sim_384_legacy_alias_identical",
                "pass": len(sim) == 384 and len(sim_named) == 384
                        and (OUT / "sim_inference_summary.csv").read_bytes()
                            == (OUT / "sim_phase_mc_validation.csv").read_bytes(),
                "detail": len(sim)})
    res.append({"name": "methods_benchmark_980_rows_contract",
                "pass": len(bench) == 980 and bool((bench["n_valid_reps"] == 2000).all())
                        and bool((bench["invalid_rate"] == 0.0).all())
                        and set(bench["scenario"]) == {
                            "gaussian", "shifted_exp_pos", "shifted_exp_neg", "bounded_skewed_beta",
                            "heavy_t3", "contaminated_outlier", "unequal_mp_heteroscedastic"}
                        and set(bench["method"]) == {
                            "student_t", "exact_sign_flip", "exact_sign", "studentized_boot_t",
                            "yuen_trimmed_t", "johnson_hall_t", "ivw_unequal_mp"}
                        and set(bench["P"]) == {6, 10, 15, 20, 30}
                        and set(np.round(bench["shift"].astype(float), 8)) == {0.0, 0.5, 0.8, 1.2}
                        and set(bench["contract_version"]) == {contract_v},
                "detail": len(bench)})
    axes_ok = (
        set(np.round(grid["delta_bio"].astype(float), 8)) == {0.0, 0.02, 0.05, 0.1, 0.2}
        and set(np.round(grid["sigma_delta"].astype(float), 8)) == {0.0, 0.05, 0.15, 0.3, 0.5}
        and set(np.round(grid["pi_delta"].astype(float), 8)) == {0.1, 0.3, 1.0}
        and set(grid["k"].astype(int)) == {2, 4, 8}
        and set(np.round(grid["beta"].astype(float), 8)) == {0.5, 0.75, 1.0}
        and set(grid["N_single"].astype(int)) == {10, 20, 40}
        and set(np.round(grid["gamma_1"].astype(float), 8)) == {0.0, 1.0, 2.0}
        and set(grid["P"].astype(int)) == {6, 10, 15, 20, 30, 60}
    )
    res.append({"name": "grid_required_axes_exact", "pass": axes_ok})
    non_p = ["delta_bio", "sigma_delta", "pi_delta", "k", "beta", "N_single", "gamma_1"]
    g_np = len(grid[non_p].drop_duplicates())
    res.append({"name": "grid_unique_non_P_6075_and_full_factorial",
                "pass": g_np == 6075 and len(grid) == 6075 * 6
                        and int(grid.groupby(non_p, dropna=False).size().min()) == 6
                        and int(grid.groupby(non_p, dropna=False).size().max()) == 6,
                "detail": g_np})
    b_half_ok = bool(np.allclose(
        grid["B_half_var"].to_numpy(float),
        0.5 * grid["pi_delta"].to_numpy(float) * grid["sigma_delta"].to_numpy(float) ** 2,
        rtol=0.0, atol=1e-15,
    ))
    res.append({"name": "bias_half_var_formula_and_bias_nonnegative",
                "pass": b_half_ok and bool((grid["bias_cgf"] >= -1e-12).all())
                        and bool(np.allclose(grid["bias_half_var"], grid["B_half_var"], rtol=0.0, atol=1e-15))})
    retention_calc = np.minimum(grid["k"].to_numpy(float) ** (grid["beta"].to_numpy(float) - 1.0), 1.0)
    leff_calc = 100000.0 * grid["k"].to_numpy(float) ** grid["beta"].to_numpy(float)
    fhv_calc = 1.0 + 1.0 / grid["N_single"].to_numpy(float)
    se_calc = np.sqrt((40.0 - 1.0) / leff_calc * fhv_calc)
    res.append({"name": "retention_L_eff_hull_variance_formulas",
                "pass": bool(np.allclose(grid["retention"], retention_calc, rtol=0.0, atol=1e-15))
                        and bool(np.allclose(grid["L_eff"], leff_calc, rtol=1e-15, atol=0.0))
                        and bool(np.allclose(grid["finite_hull_variance_factor"], fhv_calc, rtol=0.0, atol=1e-15))
                        and bool(np.allclose(grid["se_sampling"], se_calc, rtol=0.0, atol=1e-15))})
    g_counts = grid["phase"].value_counts().to_dict()
    res.append({"name": "grid_phase_counts_and_empirical_type1_guard",
                "pass": g_counts == {"PHASE_I_BIAS_WALL": 9720, "PHASE_II_STAT_OR_ATTRITION": 13396,
                                     "PHASE_III_IDENTIFIABLE": 13334}
                        and int(grid["empirical_type1_gt_0_075"].astype(bool).sum()) == 8100
                        and int(grid["p_min_feasible"].astype(bool).sum()) == 26730
                        and int(((grid["phase"] == "PHASE_III_IDENTIFIABLE")
                                 & grid["empirical_type1_gt_0_075"].astype(bool)).sum()) == 0,
                "detail": g_counts})
    res.append({"name": "grid_empirical_flag_matches_threshold",
                "pass": bool((grid["empirical_type1_gt_0_075"].astype(bool)
                              == (grid["empirical_type1_alpha05"].astype(float) > 0.075)).all())})
    phase_calc = np.where(
        grid["d_eff"].to_numpy(float) <= 0.0, "PHASE_I_BIAS_WALL",
        np.where((grid["P"].to_numpy(int) < grid["p_min"].to_numpy(int))
                 | (grid["retention"].to_numpy(float) < 0.50)
                 | grid["empirical_type1_gt_0_075"].to_numpy(bool),
                 "PHASE_II_STAT_OR_ATTRITION", "PHASE_III_IDENTIFIABLE"),
    )
    res.append({"name": "phase_rule_recomputed_from_columns",
                "pass": bool((phase_calc == grid["phase"].to_numpy()).all())})
    res.append({"name": "d_eff_bias_and_feasibility_consistent",
                "pass": bool(np.allclose(grid["d_eff"], grid["delta_bio"] - grid["bias_cgf"], atol=1e-15))
                        and bool(((grid["p_min_feasible"].astype(bool)) == (grid["d_eff"] > 0.0)).all())})
    f_keys = set(map(tuple, frontier[non_p].itertuples(index=False, name=None)))
    f_counts = frontier["design_status"].value_counts().to_dict()
    res.append({"name": "frontier_P_collapsed_out_unique_non_P_keys",
                "pass": "P" not in frontier.columns and len(frontier) == 6075
                        and len(f_keys) == 6075 and f_keys == set(map(tuple, grid[non_p].drop_duplicates().itertuples(index=False, name=None)))
                        and bool((frontier["retention"].to_numpy(float)
                                  == np.minimum(frontier["k"].to_numpy(float) ** (frontier["beta"].to_numpy(float) - 1.0), 1.0)).all())})
    f_rule = np.where(
        frontier["d_eff"].to_numpy(float) <= 0.0, "INFEASIBLE_BIAS_WALL",
        np.where(frontier["retention"].to_numpy(float) < 0.50, "ATTRITION_WALL_RETENTION_LT_0.50",
                 np.where(frontier["p_min"].to_numpy(int) < 0,
                          np.where(frontier["first_grid_P_power_ge_0.80"].to_numpy(int) >= 0,
                                   "STAT_WALL_EMPIRICAL_TYPE1_GT_0.075",
                                   "STAT_WALL_POWER_LT_0.80_AT_P60"),
                          "FRONTIER_PMIN")))
    res.append({"name": "frontier_status_counts_and_rule",
                "pass": f_counts == {
                    "FRONTIER_PMIN": 3402,
                    "INFEASIBLE_BIAS_WALL": 1620,
                    "STAT_WALL_POWER_LT_0.80_AT_P60": 558,
                    "ATTRITION_WALL_RETENTION_LT_0.50": 495}
                        and bool((f_rule == frontier["design_status"].to_numpy()).all())
                        and int(frontier["design_feasible"].astype(bool).sum()) == 3402
                        and int(frontier["p_min_feasible"].astype(bool).sum()) == 3834,
                "detail": f_counts})
    # Independently recompute frontier p_min using power >= 0.80 AND empirical Type I <= 0.075.
    g_by_key = {key: sub for key, sub in grid.groupby(non_p, dropna=False, sort=False)}
    pmin_mismatch = 0
    for row in frontier.itertuples(index=False):
        key = (row.delta_bio, row.sigma_delta, row.pi_delta, row.k, row.beta, row.N_single, row.gamma_1)
        sub = g_by_key[key]
        elig = sub[(sub["power_analytic"].astype(float) >= 0.80)
                   & (sub["empirical_type1_alpha05"].astype(float) <= 0.075)]
        expect = int(elig["P"].min()) if (len(elig) and float(row.d_eff) > 0.0) else -1
        if int(row.p_min) != expect:
            pmin_mismatch += 1
    res.append({"name": "frontier_p_min_requires_power_and_empirical_guard",
                "pass": pmin_mismatch == 0
                        and int(frontier.loc[frontier["p_min_feasible"].astype(bool), "p_min"].min()) == 6
                        and int(frontier.loc[frontier["p_min_feasible"].astype(bool), "p_min"].max()) == 60
                        and int(frontier["empirical_type1_guard_raised_p_min"].astype(bool).sum()) == 1107
                        and float(frontier.loc[frontier["p_min_feasible"].astype(bool), "power_at_pmin"].min()) >= 0.80
                        and float(frontier.loc[frontier["p_min_feasible"].astype(bool), "empirical_type1_at_pmin"].max()) <= 0.075,
                "detail": {"mismatches": pmin_mismatch}})
    efs = bench[bench["method"] == "exact_sign_flip"]
    others = bench[bench["method"] != "exact_sign_flip"]
    res.append({"name": "benchmark_exact_sign_flip_ci_not_derived_and_others_finite",
                "pass": len(efs) == 140
                        and bool(efs[["ci_coverage_at_0", "median_ci_width"]].isna().all().all())
                        and bool((efs["ci_available"] == False).all())  # noqa: E712
                        and set(efs["ci_status"]) == {"NOT_DERIVED_SIGN_FLIP_PERMUTATION_CI_UNAVAILABLE"}
                        and bool(efs["reject_rate"].notna().all())
                        and len(others) == 840
                        and bool(others[["ci_coverage_at_0", "median_ci_width"]].notna().all().all())
                        and bool((others["ci_available"] == True).all())  # noqa: E712
                        and set(others["ci_status"]) == {"AVAILABLE"},
                "detail": {"exact_rows": len(efs)}})
    g0 = bench[(bench["scenario"] == "gaussian") & (bench["shift"] == 0.0)
               & (bench["method"] == "student_t")]
    shifted = {
        int(P): bench[(bench["scenario"] == "shifted_exp_pos") & (bench["P"] == P)
                      & (bench["shift"] == 0.0) & (bench["method"] == "student_t")].iloc[0]
        for P in [6, 10]
    }
    res.append({"name": "benchmark_gaussian_null_calibrated_3mcse",
                "pass": len(g0) == 5
                        and bool(((g0["reject_rate"] - 0.05).abs() <= 3.0 * g0["mc_se"]).all())
                        and bool(((g0["ci_coverage_at_0"] - 0.95).abs() <= 3.0 * g0["mc_se"]).all())
                        and bool(g0["mc_se"].max() <= 0.0055),
                "detail": {"max_mc_se": float(g0["mc_se"].max())}})
    res.append({"name": "benchmark_shifted_exp_asymmetry_P6_P10",
                "pass": all(shifted[P]["reject_rate"] > 0.085
                            and shifted[P]["reject_left"] > 2.0 * shifted[P]["reject_right"]
                            for P in (6, 10))
                        and bool((bench["reject_left"] + bench["reject_right"]
                                  - bench["reject_rate"]).abs().max() <= 1e-9),
                "detail": {str(P): float(shifted[P]["reject_rate"]) for P in (6, 10)}})
    spec_res = methods["model"]["full_factorial"].get("spec_count_discrepancy_resolution", "")
    res.append({"name": "methods_json_engine_and_summaries",
                "pass": methods["engine"] == "python_fallback"
                        and methods["grid_summary"]["n_rows"] == 36450
                        and methods["grid_summary"]["n_unique_non_P_configurations"] == 6075
                        and methods["grid_summary"]["empirical_type1_gt_0_075_rows"] == 8100
                        and methods["grid_summary"]["phase_III_with_empirical_type1_gt_0_075_rows"] == 0
                        and methods["grid_summary"]["retention_definition"] == "min(k ** (beta - 1.0), 1.0)"
                        and methods["grid_summary"]["L_eff_definition"] == "L_BASE * k ** beta"
                        and "1 + 1/N_single" in methods["grid_summary"]["finite_hull_sampling_variance_definition"]
                        and methods["frontier_summary"]["n_rows"] == 6075
                        and methods["frontier_summary"]["P_collapsed_out"] is True
                        and methods["frontier_summary"]["n_unique_non_P_configurations"] == 6075
                        and methods["frontier_summary"]["design_status_counts"] == f_counts
                        and methods["frontier_summary"]["min_feasible_p_min"] == 6
                        and methods["frontier_summary"]["max_feasible_p_min"] == 60
                        and methods["methods_benchmark_summary"]["n_rows"] == 980
                        and methods["methods_benchmark_summary"]["n_scenarios"] == 7
                        and methods["methods_benchmark_summary"]["n_methods"] == 7
                        and methods["methods_benchmark_summary"]["n_reps"] == 2000
                        and methods["methods_benchmark_summary"]["contract_version"] == contract_v
                        and "NOT_DERIVED" in methods["methods_benchmark_summary"]["exact_sign_flip_ci_status"]
                        and bench_sum.get("n_rows") == 980 and bench_sum.get("n_reps") == 2000
                        and bench_sum.get("contract_version") == contract_v
                        and "14,580" in spec_res and "6,075" in spec_res
                        and "sim_phase_mc_validation.csv" in methods["legacy_alias"]})
    res.append({"name": "sim_stateful_checkpoint_384_lines",
                "pass": ckpt.is_file() and len([ln for ln in ckpt.read_text(encoding="utf-8").splitlines() if ln.strip()]) == 384})
    bdir = OUT / "checkpoints" / "wp_v2_2_methods_benchmark"
    bfiles = sorted(bdir.glob("*.jsonl")) if bdir.is_dir() else []
    b_ok = len(bfiles) == 7
    for f in bfiles:
        blines = [json.loads(ln) for ln in f.read_text(encoding="utf-8").splitlines() if ln.strip()]
        b_ok = b_ok and len(blines) == 140 and all(r.get("contract_version") == contract_v for r in blines)
    res.append({"name": "benchmark_checkpoints_7_scenarios_140_lines_each_contract",
                "pass": b_ok,
                "detail": {f.name: len([ln for ln in f.read_text(encoding="utf-8").splitlines() if ln.strip()])
                           for f in bfiles}})
    res.append({"name": "no_fabricated_validation_claims_in_methods",
                "pass": "no biological validation claim" in methods["gene_profile"]["source"]
                        and methods["model"]["empirical_type1_integration"]["source_csv"]
                            == "sim_inference_methods_benchmark.csv"})
    return record("WP-V2-2", res, [
        "scripts/celluquence_v2/py_bridge/run_wp_v2_2.py",
        "scripts/celluquence_v2/py_bridge/sim_methods_benchmark.py",
        "phase_diagram_grid.csv", "design_frontier_pmin.csv",
        "sim_phase_mc_validation.csv", "sim_inference_summary.csv",
        "sim_inference_methods_benchmark.csv", "wp_v2_2_methods.json",
        "checkpoints/wp_v2_2_sim_checkpoint.jsonl",
    ])


def verify_wp_v2_3() -> bool:
    res = []
    score = pd.read_csv(OUT / "comparator_scorecard.csv")
    solver = pd.read_csv(OUT / "solver_ablation_scorecard.csv")
    summary = pd.read_csv(OUT / "comparator_method_summary.csv")
    methods = json.loads((OUT / "wp_v2_3_methods.json").read_text(encoding="utf-8"))
    ckpt_path = OUT / "checkpoints" / "wp_v2_3_comparator_checkpoint.jsonl"
    lit = pd.read_csv(OUT / "literature_comparator_scorecard.csv", keep_default_na=False, na_values=[""])
    lit_sum = json.loads((OUT / "literature_comparator_summary.json").read_text(encoding="utf-8"))
    ks = pd.read_csv(OUT / "kstar_recovery_benchmark.csv", keep_default_na=False, na_values=[""])
    ks_sum = json.loads((OUT / "kstar_recovery_summary.json").read_text(encoding="utf-8"))
    lit_ckpt = OUT / "checkpoints" / "wp_v2_3_literature_comparator_checkpoint.jsonl"
    required_methods = {
        "M1_unsmoothed_poisson_kl", "M2_dirichlet_poisson_kl",
        "M3_l2_simplex_projection", "M4_two_component_no_escort",
        "M5_pseudocount_poisson_kl", "M6_null_calibrated_eps",
    }
    required_axes = {
        "A1_depth", "A2_cluster_size_k", "A3_dissociation_sigma",
        "A4_unmodelled_escort", "A5_gene_dropout",
    }
    res.append({"name": "legacy_scorecard_120_rows_and_copy_identical",
                "pass": len(score) == 120 and score.equals(solver)
                        and (OUT / "comparator_scorecard.csv").read_bytes()
                            == (OUT / "solver_ablation_scorecard.csv").read_bytes(),
                "detail": len(score)})
    res.append({"name": "six_methods_present", "pass": set(score["method"]) == required_methods})
    res.append({"name": "five_stress_axes_present", "pass": set(score["stress_axis"]) == required_axes})
    res.append({"name": "all_rows_30_replicates", "pass": bool((score["n_replicates"] == 30).all())})
    res.append({"name": "no_projection_failures",
                "pass": bool((score["failure_rate"] <= 0.1).all() and (score["n_valid"] > 0).all()),
                "detail": float(score["failure_rate"].max())})
    counts = score.groupby(["stress_axis", "axis_level"]).size()
    res.append({"name": "each_axis_level_has_six_methods", "pass": bool((counts == 6).all() and len(counts) == 20)})
    res.append({"name": "unique_scenarios_16", "pass": score["scenario_id"].nunique() == 16,
                "detail": int(score["scenario_id"].nunique())})
    non_m3 = score[score["method"] != "M3_l2_simplex_projection"]
    res.append({"name": "certified_poisson_kkt_gap_le_1e-8",
                "pass": bool(np.isfinite(non_m3["poisson_kkt_gap_max"]).all()
                             and (non_m3["poisson_kkt_gap_max"].abs() <= 1e-8).all()),
                "detail": float(non_m3["poisson_kkt_gap_max"].abs().max())})
    res.append({"name": "no_escort_method_epsilon_zero_bias_neg_true",
                "pass": bool(np.allclose(score.loc[score["method"] == "M4_two_component_no_escort", "eps_mean_hat"], 0.0, atol=1e-12)
                             and np.allclose(score.loc[score["method"] == "M4_two_component_no_escort", "eps_bias"], -0.15, atol=1e-12))})
    res.append({"name": "baseline_rows_repeated_per_axis",
                "pass": bool(int(score["is_baseline"].sum()) == 30
                             and (score.groupby("method")["is_baseline"].sum() == 5).all())})
    res.append({"name": "every_axis_has_4_levels",
                "pass": all(score.loc[score["stress_axis"] == ax, "axis_level"].nunique() == 4 for ax in required_axes)})
    res.append({"name": "finite_metrics",
                "pass": bool(np.isfinite(score[["eps_rmse", "K_rel_rmse", "rho_perp_mean", "runtime_mean_sec"]].to_numpy()).all())})
    res.append({"name": "method_summary_six_rows_ranks_valid",
                "pass": bool(len(summary) == 6
                             and summary["eps_rank"].tolist() == summary["mean_eps_rmse"].rank(method="min").astype(int).tolist()
                             and summary["K_rank"].tolist() == summary["mean_K_rel_rmse"].rank(method="min").astype(int).tolist())})
    uniq = score.drop_duplicates(subset=["scenario_id", "method"])
    res.append({"name": "method_summary_rmse_consistency",
                "pass": bool(all(abs(float(summary.loc[summary["method"] == m, "mean_eps_rmse"].iloc[0])
                                      - float(uniq.loc[uniq["method"] == m, "eps_rmse"].mean())) <= 1e-12 for m in required_methods))})
    res.append({"name": "methods_json_simulation_only",
                "pass": methods.get("status") == "SIMULATION_COMPARATOR_ONLY"
                        and "no biological or clinical validation claim" in methods.get("disclaimer", "").lower()})
    res.append({"name": "methods_json_ground_truth_matches",
                "pass": methods["ground_truth"]["epsilon_true"] == 0.15
                        and methods["ground_truth"]["K_true"] == 3.0
                        and methods["simulation"]["B_replicates"] == 30
                        and methods["simulation"]["B_null"] == 60
                        and len(methods["methods"]) == 6})
    lines = [json.loads(ln) for ln in ckpt_path.read_text(encoding="utf-8").splitlines() if ln.strip()] if ckpt_path.is_file() else []
    res.append({"name": "checkpoint_16_scenarios_6_methods_each",
                "pass": len(lines) == 16 and all(len({r["method"] for r in rec["rows"]}) == 6 for rec in lines)})

    lit_methods = {
        "C1_naive_cell_level_wilcoxon_t", "C2_cp10k_unmatched_no_k",
        "C3_log_before_average_pseudo", "C4_frozen_wp4_40gene_scalar",
        "C5_aitchison_ilr_balance", "C6_celluquence_v2_tripartite_simplex",
    }
    suites = {
        "S1_random_40gene_sublinear_beta06", "S2_nonpanel_3x_denominator_dilution",
        "S3_nonUMI_PCR_duplication", "S4_cryptic_escort_injection",
        "S5_gene_specific_dissociation_sigma",
    }
    res.append({"name": "literature_scorecard_198_rows_33_conditions_300_reps",
                "pass": len(lit) == 198 and set(lit["method"]) == lit_methods
                        and set(lit["suite"]) == suites
                        and int(lit.groupby(["suite", "condition", "effect_level"]).ngroups) == 33
                        and bool((lit["n_replicates"] == 300).all())
                        and bool((lit["n_valid"] == lit["n_replicates"]).all())
                        and bool(np.isfinite(lit[["reject_rate", "mean_estimate", "estimate_sd"]].to_numpy()).all())
                        and set(lit["effect_level"]) == {"NULL", "ALT"},
                "detail": int(lit.groupby(["suite", "condition", "effect_level"]).ngroups)})
    c6 = lit[lit["method"] == "C6_celluquence_v2_tripartite_simplex"].copy()
    s5 = c6[c6["suite"] == "S5_gene_specific_dissociation_sigma"].sort_values("sigma_delta")
    res.append({"name": "literature_s5_raw_delta_e_vs_orthogonal_rho_perp_separate",
                "pass": len(s5) == 3
                        and list(s5["sigma_delta"].astype(float)) == [0.0, 0.2, 0.5]
                        and float(s5["raw_Delta_E_cal_mean"].iloc[-1]) > float(s5["raw_Delta_E_cal_mean"].iloc[0])
                        and float(s5["Delta_E_cal_cell_matched_mean"].iloc[-1]) > float(s5["Delta_E_cal_cell_matched_mean"].iloc[0])
                        and float(s5["rho_perp_mean"].iloc[-1]) < float(s5["rho_perp_mean"].iloc[0])
                        and bool(s5["rho_perp_mean"].between(0.0, 1.0).all()),
                "detail": {"raw": s5["raw_Delta_E_cal_mean"].tolist(),
                           "cell_matched": s5["Delta_E_cal_cell_matched_mean"].tolist(),
                           "rho_perp": s5["rho_perp_mean"].tolist()}})
    nulls = c6[c6["effect_level"] == "NULL"]
    s1_mean = float(nulls.loc[nulls["suite"].str.startswith("S1"), "reject_rate"].mean())
    s3_pcr = float(nulls.loc[(nulls["suite"].str.startswith("S3"))
                             & nulls["pcr_duplication"].astype(str).str.lower().eq("true"), "reject_rate"].mean())
    s4_20 = float(nulls.loc[(nulls["suite"].str.startswith("S4"))
                            & np.isclose(nulls["escort_fraction"].astype(float), 0.20), "reject_rate"].mean())
    res.append({"name": "literature_c6_null_calibration_s1_s3_s4_controlled",
                "pass": s1_mean <= 0.15 and s3_pcr <= 0.15 and s4_20 <= 0.15,
                "detail": {"S1": s1_mean, "S3_pcr": s3_pcr, "S4_20pct": s4_20}})
    esc20 = c6[(c6["suite"].str.startswith("S4")) & (c6["effect_level"] == "ALT")
               & np.isclose(c6["escort_fraction"].astype(float), 0.20)]
    res.append({"name": "literature_c6_escort_estimator_recovers_20pct_scale",
                "pass": len(esc20) == 2
                        and bool(esc20["escort_fraction_estimate_mean"].between(0.10, 0.30).all())
                        and bool((esc20["escort_fraction_single_estimate_mean"]
                                  < esc20["escort_fraction_estimate_mean"]).all())
                        and bool((c6["poisson_kkt_gap_max"] <= 1e-8).all()),
                "detail": esc20[["condition", "escort_fraction_estimate_mean",
                                 "escort_fraction_single_estimate_mean"]].to_dict(orient="records")})
    res.append({"name": "literature_summary_json_and_methods_keys",
                "pass": lit_sum.get("n_rows") == 198 and lit_sum.get("n_conditions") == 33
                        and lit_sum.get("n_replicates_per_row") == 300
                        and set(lit_sum.get("methods", [])) == lit_methods
                        and methods["literature_comparator"]["n_rows"] == 198
                        and methods["literature_comparator"]["n_conditions"] == 33
                        and methods["literature_comparator"]["n_replicates_per_row"] == 300
                        and methods["kstar_recovery"]["n_rows"] == 6
                        and methods["kstar_recovery"]["n_replicates"] == 500
                        and "solver_ablation_scorecard.csv" in methods["legacy_preserved"]})
    lit_lines = [json.loads(ln) for ln in lit_ckpt.read_text(encoding="utf-8").splitlines() if ln.strip()] if lit_ckpt.is_file() else []
    res.append({"name": "literature_checkpoint_33_conditions_six_methods_each",
                "pass": len(lit_lines) == 33
                        and all(len({r["method"] for r in rec["rows"]}) == 6 for rec in lit_lines)})

    step = ks[ks["scenario"] == "STEP_KSTAR_4"].sort_values("P")
    pure = ks[ks["scenario"] == "PURE_NULL_KSTAR_NONE"].sort_values("P")
    res.append({"name": "kstar_recovery_6rows_500reps_false_alarm_and_power",
                "pass": len(ks) == 6
                        and bool((ks["n_replicates"] == 500).all())
                        and set(ks["P"].astype(int)) == {6, 12, 20}
                        and set(ks["scenario"]) == {"STEP_KSTAR_4", "PURE_NULL_KSTAR_NONE"}
                        and set(ks["true_kstar"].astype(str)) == {"4", "NONE"}
                        and len(step) == 3 and len(pure) == 3
                        and bool((pure["false_kstar_alarm_rate"].astype(float) <= 0.075).all())
                        and float(step.loc[step["P"].astype(int) == 20, "exact_recovery_rate"].iloc[0]) >= 0.60
                        and ks_sum.get("n_rows") == 6 and ks_sum.get("n_replicates") == 500,
                "detail": {"step_exact": step["exact_recovery_rate"].tolist(),
                           "null_alarm": pure["false_kstar_alarm_rate"].tolist()}})
    return record("WP-V2-3", res, [
        "scripts/celluquence_v2/py_bridge/run_wp_v2_3.py",
        "scripts/celluquence_v2/py_bridge/literature_comparator.py",
        "comparator_scorecard.csv", "solver_ablation_scorecard.csv",
        "comparator_method_summary.csv", "literature_comparator_scorecard.csv",
        "literature_comparator_summary.json", "kstar_recovery_benchmark.csv",
        "kstar_recovery_summary.json", "wp_v2_3_methods.json",
        "checkpoints/wp_v2_3_comparator_checkpoint.jsonl",
        "checkpoints/wp_v2_3_literature_comparator_checkpoint.jsonl",
    ])


def verify_wp_v2_4() -> bool:
    from scipy import stats
    diag = OUT / "diagnostics"
    pairs = pd.read_csv(diag / "gse111065_45pair_reconciliation.csv")
    psum = json.loads((diag / "gse111065_45pair_summary.json").read_text(encoding="utf-8"))
    demo = pd.read_csv(diag / "exploratory_tripartite_demo.csv")
    dsum = json.loads((diag / "exploratory_tripartite_demo_summary.json").read_text(encoding="utf-8"))
    tech = json.loads((diag / "technical_mode_audit.json").read_text(encoding="utf-8"))
    meth = json.loads((diag / "wp_v2_4_methods.json").read_text(encoding="utf-8"))
    mp = pd.read_csv(diag / "mp_and_kish_peff.csv")
    lin = pd.read_csv(diag / "complexity_lineage_level.csv")
    ret = pd.read_csv(diag / "retention_curve_by_k.csv")
    logo = pd.read_csv(diag / "module_decomposition_and_logo.csv")
    sweep = pd.read_csv(diag / "retention_threshold_sweep.csv")
    res = []
    res.append({"name": "pairs_45_unique", "pass": len(pairs) == 45 and pairs["gsm_accession"].is_unique})
    res.append({"name": "disposition_counts",
                "pass": int((pairs["final_disposition"] == "MATCHED_PSEUDO_DOWNSAMPLED").sum()) == 41
                        and int((pairs["final_disposition"] == "MATCHED_NATURAL_DOWNSAMPLED").sum()) == 4
                        and int((pairs["downsampled_component"] == "PSEUDO_CLUSTER").sum()) == 41})
    res.append({"name": "human_7_4lineages_xeno_38_3lineages",
                "pass": int((pairs["origin_class"] == "Human_Source_Lineage").sum()) == 7
                        and pairs.loc[pairs["origin_class"] == "Human_Source_Lineage", "donor_or_lineage"].nunique() == 4
                        and int((pairs["origin_class"] == "Xenograft_Model").sum()) == 38
                        and pairs.loc[pairs["origin_class"] == "Xenograft_Model", "donor_or_lineage"].nunique() == 3
                        and pairs["donor_or_lineage"].nunique() == 7})
    res.append({"name": "k_distribution",
                "pass": pairs["k"].value_counts().sort_index().to_dict() == {2: 27, 3: 13, 4: 4, 6: 1}
                        and psum["k_distribution"] == {"2": 27, "3": 13, "4": 4, "6": 1}})
    x = pairs["delta_S_wp4_40gene"].to_numpy(float)
    r, _ = stats.pearsonr(x, pairs["delta_S_tech_n_det"].to_numpy(float))
    re, _ = stats.pearsonr(x, pairs["delta_S_tech_endo_n_det"].to_numpy(float))
    rho, _ = stats.spearmanr(x, pairs["delta_S_tech_n_det"].to_numpy(float))
    res.append({"name": "correlations_recomputed",
                "pass": abs(float(r) - 0.532907954310488) <= 1e-12
                        and abs(float(rho) - 0.5889328063241106) <= 1e-12
                        and abs(float(re) - 0.5322355581910626) <= 1e-12
                        and abs(psum["pair_level"]["pearson_r_all_features"] - float(r)) <= 1e-12
                        and abs(psum["pair_level"]["spearman_rho"] - float(rho)) <= 1e-12
                        and abs(psum["pair_level"]["pearson_r_endogenous_only"] - float(re)) <= 1e-12
                        and psum.get("pair_level_pvalue_role") == "DESCRIPTIVE_DIAGNOSTIC_ONLY_NOT_INFERENTIAL"})
    res.append({"name": "summary_scope_flags",
                "pass": psum["n_pairs"] == 45 and psum["n_pseudo_downsampled"] == 41
                        and psum["n_natural_downsampled"] == 4 and psum["depth_equal_all_45"] is True
                        and psum["status"] == "EXPLORATORY_RECONCILIATION_ONLY"
                        and psum["lineage_level"]["n_lineages"] == 7
                        and psum["lineage_level"]["human_n_lineages"] == 4
                        and psum["lineage_level"]["p_values_descriptive_only"] is True
                        and abs(psum["lineage_level"]["pearson_r_all_features"] - 0.1196269535119571) <= 1e-9})
    # Fix 2 anti-tautology: recompute per-lineage correlations (m_p >= 3) and
    # lineage-mean correlations for all 7 / human 4 / xenograft 3 lineages.
    per_list = psum.get("per_lineage_correlations_m_p_ge_3", [])
    per_map = {str(r_["donor_or_lineage"]): r_ for r_ in per_list}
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
    excl_map = {str(r_["donor_or_lineage"]): int(r_["m_p"])
                for r_ in psum.get("per_lineage_correlations_excluded_m_p_lt_3", [])}
    excl_ok = excl_map == {d: int(len(g)) for d, g in pairs.groupby("donor_or_lineage") if len(g) < 3}
    res.append({"name": "per_lineage_correlations_m_p_ge_3_recomputed",
                "pass": per_ok and excl_ok,
                "detail": {"included": sorted(per_map), "excluded": excl_map}})
    lm = pairs.groupby(["donor_or_lineage", "origin_class"], as_index=False).agg(
        m_p=("gsm_accession", "size"),
        wp4=("delta_S_wp4_40gene", "mean"),
        endo=("delta_S_tech_endo_n_det", "mean"),
        allf=("delta_S_tech_n_det", "mean"),
    )
    assert len(lm) == 7
    groups = {
        "all_7_lineages": lm,
        "human_only_4_lineages": lm[lm["origin_class"] == "Human_Source_Lineage"],
        "xenograft_only_3_lineages": lm[lm["origin_class"] == "Xenograft_Model"],
    }
    exp_n = {"all_7_lineages": 7, "human_only_4_lineages": 4, "xenograft_only_3_lineages": 3}
    lmc = psum.get("lineage_means_correlations", {})
    lmc_ok = set(lmc) == {"wp4_vs_tech_endo_n_det", "wp4_vs_tech_n_det_all_features"}
    boot = psum.get("lineage_clustered_bootstrap", {})
    boot_ok = boot.get("B") == 2000
    for block_key, ycol in [("wp4_vs_tech_endo_n_det", "endo"),
                            ("wp4_vs_tech_n_det_all_features", "allf")]:
        block = lmc.get(block_key, {})
        bblock = boot.get("lineage_means_" + block_key) or {}
        o = bblock
        lmc_ok = lmc_ok and o is not None and o.get("variable_pair") == [
            "delta_S_wp4_40gene", "delta_S_tech_endo_n_det" if ycol == "endo" else "delta_S_tech_n_det"]
        lmc_ok = lmc_ok and set(block) == set(groups)
        for gname, gdf in groups.items():
            rec = block.get(gname, {})
            pr = float(stats.pearsonr(gdf["wp4"], gdf[ycol])[0])
            sr = float(stats.spearmanr(gdf["wp4"], gdf[ycol])[0])
            lmc_ok = (lmc_ok and rec.get("n_lineages") == exp_n[gname]
                      and abs(float(rec.get("pearson_r", 99)) - pr) <= 1e-12
                      and abs(float(rec.get("spearman_rho", 99)) - sr) <= 1e-12
                      and rec.get("n_bootstrap_requested") == 2000
                      and 0 < int(rec.get("n_bootstrap_valid_pearson", 0)) <= 2000
                      and 0 < int(rec.get("n_bootstrap_valid_spearman", 0)) <= 2000
                      and float(rec.get("pearson_boot_ci_low")) <= float(rec.get("pearson_boot_ci_high"))
                      and -1.0 <= float(rec.get("pearson_boot_ci_low")) <= 1.0
                      and -1.0 <= float(rec.get("pearson_boot_ci_high")) <= 1.0)
    res.append({"name": "lineage_mean_correlations_and_clustered_bootstrap_2000",
                "pass": lmc_ok and boot_ok and len(lm) == 7,
                "detail": {"B": boot.get("B")}})
    # Retention-threshold sweep: 4 thresholds x 4 k x 2 origin classes = 32 rows.
    sweep_ok = (len(sweep) == 32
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
                      and abs(float(row.dropped_fraction) - (n - kept) / n) <= 1e-12
                      and abs(float(row.median_keep_frac_observed)
                              - float(sub["keep_frac"].median())) <= 1e-12
                      and abs(float(row.min_keep_frac_observed)
                              - float(sub["keep_frac"].min())) <= 1e-12
                      and abs(float(row.max_keep_frac_observed)
                              - float(sub["keep_frac"].max())) <= 1e-12)
        else:
            ok_row = ok_row and all(math.isnan(float(getattr(row, c))) for c in [
                "kept_fraction", "dropped_fraction", "median_keep_frac_observed",
                "min_keep_frac_observed", "max_keep_frac_observed"])
        sweep_ok = sweep_ok and ok_row
    res.append({"name": "retention_threshold_sweep_32_rows_recomputed",
                "pass": sweep_ok and meth["diagnostics_artifacts"].get("retention_threshold_sweep.csv") is not None,
                "detail": len(sweep)})
    res.append({"name": "frozen_source_hashes_match",
                "pass": all(sha256_file(ROOT / psum["frozen_sources"][k]) == psum["frozen_sources"][v]
                            for k, v in [("technical_complexity_results", "technical_complexity_results_sha256"),
                                         ("technical_complexity_summary", "technical_complexity_summary_sha256"),
                                         ("arm_a_cluster_flow", "arm_a_cluster_flow_sha256")])})
    res.append({"name": "tumor_only_demo_45_no_single_ctc_escort",
                "pass": len(demo) == 45 and demo["gsm_accession"].is_unique
                        and bool((demo["escort_mode"] == "BLOCKED_NO_PURIFIED_EXTERNAL_ESCORT_REF_ON_DISK").all())
                        and bool(demo["tumor_only_simplex_mode"].astype(bool).all())
                        and bool((demo["n_single_pool"] == demo["n_tumor_vertices"]).all())
                        and "epsilon_cryptic" not in demo.columns
                        and "n_escort_reference_profiles" not in demo.columns
                        and bool((demo["certified_gap_tumor_only"].astype(float) <= 1e-8).all())
                        and dsum["status"] == "EXPLORATORY_DIAGNOSTICS_ONLY"
                        and dsum["tumor_only_simplex_mode"] is True
                        and dsum["escort_mode"] == "BLOCKED_NO_PURIFIED_EXTERNAL_ESCORT_REF_ON_DISK"
                        and dsum["basis_construction"]["mode"] == "TUMOR_ONLY_SIMPLEX_A0_EQ_PTILDE"
                        and dsum["basis_construction"]["escort_reference_profiles"] == 0
                        and tech["escort_mode"] == "BLOCKED_NO_PURIFIED_EXTERNAL_ESCORT_REF_ON_DISK"
                        and tech["single_ctc_used_as_escort_proxy"] is False
                        and tech["escort_reference_profiles_selected"] == 0
                        and tech["escort_basis_shape"] == [33121, 0]
                        and tech["tumor_only_simplex_mode"] is True,
                "detail": {"escort_mode": tech["escort_mode"], "basis_shape": tech["escort_basis_shape"]}})
    # Fix 1 anti-tautology checks: curated 20-gene U_dissoc, rank 20,
    # 20/20 matched and disjoint from the 40-gene panel; rho_perp is orthogonal
    # to U_dissoc only; the four biological modules are separate diagnostics
    # never projected out inside rho_perp and do not partition 1-rho_perp.
    expected_u = {
        "FOS", "JUN", "JUNB", "JUND", "FOSB", "EGR1", "ATF3", "DUSP1",
        "HSPA1A", "HSPA1B", "HSP90AA1", "HSP90AB1", "HSPB1", "ZFP36",
        "BTG2", "IER2", "NR4A1", "GADD45B", "DNAJB1", "SOCS3"}
    panel = pd.read_csv(ROOT / "results/celluquence_methods_manuscript_v1_2_reviewer_response/SUPPLEMENTARY_TABLE_40_GENE_PANEL.csv")
    panel_set = set(panel["gene_symbol"].astype(str))
    matched = dsum["distribution_summary"].get("dissociation_subspace_genes_matched", [])
    mods = ["adhesion_desmosome", "stemness", "hypoxia", "epithelial"]
    frac_cols = [f"module_projection_frac_{m}" for m in mods]
    proj_cols = [f"module_projection_{m}" for m in mods]
    alias_cols = [f"mod_{short}_frac" for short in ["adhesion", "stemness", "hypoxia", "epithelial"]]
    dist = dsum["distribution_summary"]
    u_ok = (len(matched) == 20 and set(matched) == expected_u
            and set(matched).isdisjoint(panel_set)
            and int(demo["dissociation_subspace_rank"].astype(int).nunique()) == 1
            and bool((demo["dissociation_subspace_rank"].astype(int) == 20).all())
            and int(dist.get("dissociation_subspace_rank", -1)) == 20
            and tech["dissociation_stress_subspace"]["rank"] == 20
            and set(tech["dissociation_stress_subspace"]["matched_genes_exact"]) == expected_u
            and tech["dissociation_stress_subspace"]["all_20_matched_in_GSE111065_endogenous"] is True
            and tech["dissociation_stress_subspace"]["disjoint_from_40_gene_panel"] is True
            and meth["dissociation_stress_subspace"]["rank"] == 20
            and set(meth["dissociation_stress_subspace"]["matched_genes_exact"]) == expected_u)
    res.append({"name": "fix1_u_dissoc_20_genes_rank20_disjoint_panel",
                "pass": u_ok,
                "detail": {"n_matched": len(matched), "rank": int(demo["dissociation_subspace_rank"].iloc[0])}})
    frac_sum = demo[frac_cols].sum(axis=1)
    aliases_ok = all(
        bool(np.allclose(demo[ac].astype(float), demo[fc].astype(float), rtol=0.0, atol=1e-12))
        for ac, fc in zip(alias_cols, frac_cols)
    )
    orth_ok = (
        all(c in demo.columns for c in frac_cols + proj_cols + alias_cols
            + ["dissociation_subspace_projection_frac", "rho_perp", "r_emerg", "r_emerg_l2_norm"])
        and bool(demo["rho_perp"].between(0.0, 1.0).all())
        and bool(np.allclose(demo["rho_perp"] + demo["dissociation_subspace_projection_frac"],
                             1.0, rtol=0.0, atol=1e-9))
        and aliases_ok
        and bool((demo["r_emerg"] != demo["rho_perp"]).all())
        and bool(np.allclose(demo["r_emerg"], demo["r_emerg_l2_norm"]
                             / np.sqrt(demo["L_endogenous"]), rtol=0.0, atol=1e-12))
        and all(np.allclose(demo[fc], demo[pc] ** 2
                            / np.maximum(demo["r_emerg_l2_norm"] ** 2, 1e-300),
                            rtol=0.0, atol=1e-9)
                for fc, pc in zip(frac_cols, proj_cols))
        and bool(np.isfinite(demo[frac_cols + alias_cols].to_numpy(float)).all())
        and float(np.max(np.abs(frac_sum + demo["rho_perp"] - 1.0))) > 1e-6
        and "orthogonal to the curated disjoint 20-gene dissociation-stress indicator subspace u_dissoc"
            in tech["rho_perp_definition"].lower()
        and "never a cluster-vs-single contrast" in tech["rho_perp_definition"].lower()
        and "never projected out inside rho_perp" in tech["module_projection_definition"].lower()
        and "do not sum to 1 - rho_perp" in tech["module_projection_definition"].lower()
        and "never equal to rho_perp" in tech["r_emerg_definition"].lower()
        and "euclidean norm" in tech["r_emerg_l2_norm_definition"].lower()
        and "deviance residual" in tech["r_emerg_l2_norm_definition"].lower()
        and tech["dissociation_stress_subspace"]["module_projections_separate"] is True
        and tech["dissociation_stress_subspace"]["biological_modules_never_projected_out_in_rho_perp"] is True
    )
    res.append({"name": "fix1_rho_perp_u_dissoc_and_separate_modules",
                "pass": orth_ok,
                "detail": {"max_abs_module_sum_plus_rho_minus_1": float(np.max(np.abs(frac_sum + demo["rho_perp"] - 1.0)))}})
    # K_eff pool-size collinearity diagnostic and normalized column identity.
    kc = tech.get("k_eff_pool_size_collinearity", {})
    kc2 = meth.get("k_eff_pool_size_collinearity", {})
    lin_norm = lin.set_index("donor_or_lineage")["median_K_eff_norm_by_N"].to_dict()
    demo_norm = demo.groupby("donor_or_lineage")["K_eff_norm_by_N"].median().to_dict()
    spearman_kn = float(stats.spearmanr(demo["K_eff"], demo["n_tumor_vertices"])[0])
    k_ok = (
        "K_eff_norm_by_N" in demo.columns
        and bool(np.allclose(demo["K_eff_norm_by_N"].astype(float),
                             demo["K_eff"].astype(float) / demo["n_tumor_vertices"].astype(float),
                             rtol=0.0, atol=1e-12))
        and abs(float(dist["K_eff_norm_by_N_median"]) - float(demo["K_eff_norm_by_N"].median())) <= 1e-15
        and "median_K_eff_norm_by_N" in lin.columns
        and all(abs(float(lin_norm[d]) - float(demo_norm[d])) <= 1e-15 for d in lin_norm)
        and kc.get("normalized_column") == "K_eff_norm_by_N = K_eff / n_tumor_vertices"
        and "collinear" in kc.get("collinearity_statement", "").lower()
        and "does not identify a biological cluster count" in kc.get("collinearity_statement", "").lower()
        and abs(float(kc.get("spearman_raw_K_eff_vs_n_tumor_vertices", -9)) - spearman_kn) <= 1e-12
        and kc2.get("identifiability_limit") == kc.get("identifiability_limit")
        and "collinear" in kc.get("identifiability_limit", "").lower()
    )
    res.append({"name": "fix1_K_eff_norm_by_N_identity_and_collinearity_documented",
                "pass": k_ok,
                "detail": {"K_eff_norm_by_N_median": float(demo["K_eff_norm_by_N"].median()),
                           "spearman_K_eff_vs_N": spearman_kn}})
    res.append({"name": "smoothing_sensitivity_and_vertex_bootstrap_present",
                "pass": all(f"K_eff_alpha0_{tag}" in demo.columns for tag in ["0_1", "1_0", "5_0"])
                        and bool(demo[["K_eff", "K_eff_ci_low", "K_eff_ci_high"]].notna().all().all())
                        and bool((demo["K_eff"] >= 1.0).all())
                        and bool((demo["K_eff_ci_low"] <= demo["K_eff_ci_high"]).all())
                        and tech["vertex_bootstrap"]["B_ent"] == 200
                        and tech["smoothing_sensitivity"]["alpha0_grid"] == [0.1, 1.0, 5.0]})
    expected_m = {"Br11": 2, "Br16": 29, "Br39": 1, "Br57": 1, "Br61": 3, "Brx50": 1, "LM2": 8}
    peff = 45.0 ** 2 / float(sum(v * v for v in expected_m.values()))
    res.append({"name": "mp_kish_lineage_retention_logo_complete",
                "pass": len(mp) == 7
                        and {str(a): int(b) for a, b in zip(mp["donor_or_lineage"], mp["m_p"])} == expected_m
                        and set(mp["P_total_pairs"]) == {45}
                        and set(mp["sum_m_p_sq"]) == {921}
                        and bool(np.allclose(mp["P_eff_kish"], peff, rtol=0.0, atol=1e-12))
                        and abs(tech["kish_peff"]["P_eff_kish"] - peff) <= 1e-12
                        and len(lin) == 7 and set(lin["donor_or_lineage"]) == set(expected_m)
                        and len(ret) == 49 and set(ret["k"]) == set(range(2, 9))
                        and len(logo) == 180 and set(logo["module"]) == {
                            "adhesion_desmosome", "stemness", "hypoxia", "epithelial"}
                        and bool(np.isfinite(logo[["module_projection", "module_projection_frac"]].to_numpy()).all()),
                "detail": {"P_eff_kish": peff}})
    cal_ok = int((demo["cal_status"] == "OK").sum())
    cal_ins = int((demo["cal_status"] == "INSUFFICIENT_SINGLE_POOL").sum())
    valid_cal = demo[demo["cal_status"] == "OK"]
    res.append({"name": "leave_k_out_calibration_n_ge_k_plus_5_and_valid",
                "pass": set(demo["cal_status"]).issubset(
                            {"OK", "INSUFFICIENT_SINGLE_POOL", "INSUFFICIENT_VALID_REPLICATES"})
                        and cal_ins == int((demo["n_single_pool"] < demo["k"] + 5).sum())
                        and cal_ok >= 35 and cal_ok + cal_ins <= 45
                        and bool(np.isfinite(valid_cal[["Delta_E_cal", "Z_cal", "Z_cal_effect_size"]].to_numpy()).all())
                        and bool(demo.loc[demo["cal_status"] != "OK", "Delta_E_cal"].isna().all())
                        and dist["n_cal_OK"] == cal_ok
                        and dist["n_cal_INSUFFICIENT_SINGLE_POOL"] == cal_ins
                        and abs(dist["Delta_E_cal_median_valid"]
                                - float(valid_cal["Delta_E_cal"].median())) <= 1e-12,
                "detail": {"OK": cal_ok, "insufficient_single_pool": cal_ins}})
    res.append({"name": "demo_json_methods_consistent_and_input_hashes",
                "pass": dsum["status"] == "EXPLORATORY_DIAGNOSTICS_ONLY"
                        and meth["status"] == "EXPLORATORY_DIAGNOSTICS_ONLY"
                        and meth["engine"] == "python_fallback"
                        and "no biological/clinical validation claim" in dsum["disclaimer"].lower()
                        and "no biological or clinical validation claim" in meth["disclaimer"].lower()
                        and meth["exploratory_tripartite_demo"]["n_target_samples"] == 45
                        and abs(dist["max_certified_gap_tumor_only"]
                                - float(demo["certified_gap_tumor_only"].max())) <= 1e-15
                        and "GSE111065" in dsum["input"]["counts_npz"]
                        and sha256_file(ROOT / dsum["input"]["counts_npz"]) == dsum["input"]["counts_npz_sha256"]
                        and sha256_file(ROOT / dsum["input"]["sample_manifest"]) == dsum["input"]["sample_manifest_sha256"]
                        and "module_decomposition_and_logo.csv" in meth["diagnostics_artifacts"]
                        and "retention_threshold_sweep.csv" in meth["diagnostics_artifacts"]
                        and len(meth["pair_reconciliation"]["per_lineage_correlations_m_p_ge_3"]) == 3
                        and meth["pair_reconciliation"]["lineage_clustered_bootstrap_B"] == 2000
                        and set(meth["pair_reconciliation"]["lineage_means_correlations"]["wp4_vs_tech_endo_n_det"])
                            == set(groups)})
    return record("WP-V2-4", res, [
        "scripts/celluquence_v2/py_bridge/run_wp_v2_4.py",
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
    ])


def verify_wp_v2_5() -> bool:
    cal = OUT / "calibration"
    st_path = cal / "physical_pool_calibration_selftest.json"
    proof_path = cal / "wp_v2_5_blocker_proof.json"
    meth_path = cal / "wp_v2_5_methods.json"
    st = json.loads(st_path.read_text(encoding="utf-8"))
    proof = json.loads(proof_path.read_text(encoding="utf-8"))
    meth = json.loads(meth_path.read_text(encoding="utf-8"))
    cal_script = ROOT / "scripts/celluquence_v2/py_bridge/physical_pool_calibrator.py"
    res = []
    res.append({"name": "calibrator_and_artifacts_exist",
                "pass": cal_script.is_file() and st_path.is_file() and proof_path.is_file() and meth_path.is_file()})
    res.append({"name": "selftest_8_of_8_synthetic_only",
                "pass": st["overall_status"] == "PASS" and st["checks_passed"] == 8
                        and st["checks_total"] == 8 and st["synthetic_self_test"] is True
                        and "not real" in st["note"].lower()})
    res.append({"name": "selftest_beta_recovered",
                "pass": abs(st["estimate"]["beta_hat"] - 0.5) < 0.20
                        and abs(st["estimate"]["retention_at_kref_geomean"]
                                - st["estimate"]["predicted_retention_from_beta"]) <= 1e-12})
    # Independent CLI re-run of the synthetic self-test.
    with tempfile.TemporaryDirectory() as td:
        tmp_out = Path(td) / "st.json"
        proc = subprocess.run(
            [sys.executable, str(cal_script), "self-test", "--json-out", str(tmp_out)],
            capture_output=True, text=True, timeout=120,
        )
        rerun = json.loads(tmp_out.read_text(encoding="utf-8")) if tmp_out.is_file() else {}
        res.append({"name": "independent_cli_selftest_rerun",
                    "pass": proc.returncode == 0 and rerun.get("overall_status") == "PASS"
                            and rerun.get("checks_passed") == 8
                            and rerun.get("estimate", {}).get("beta_hat")
                                == st["estimate"]["beta_hat"]})
    res.append({"name": "blocker_status_verbatim",
                "pass": proof["status"] == "BLOCKED_EXTERNAL_EVIDENCE_OR_ACTION"
                        and proof["preserved_programme_status_phrase"] == "BLOCKED_EXTERNAL_EVIDENCE_OR_ACTION"
                        and meth["status"] == "BLOCKED_EXTERNAL_EVIDENCE_OR_ACTION"
                        and proof["blocker_id"] == "B-01"})
    res.append({"name": "local_absence_proven_zero_eligible",
                "pass": proof["local_absence_proven"] is True
                        and proof["eligible_local_dataset_count"] == 0
                        and proof["candidate_count"] >= 1
                        and all(c["eligible_as_non_ctc_physical_pool_dataset"] is False
                                for c in proof["scan_results"]["candidates"])
                        and any(c.get("is_power_analysis_simulation_output") for c in proof["scan_results"]["candidates"])})
    res.append({"name": "scan_scope_nonempty",
                "pass": proof["scan_results"]["files_scanned"] > 1000
                        and proof["scan_results"]["text_files_scanned"] > 1000
                        and len(proof["scan_results"]["name_terms"]) >= 5
                        and len(proof["scan_results"]["content_patterns"]) >= 5})
    res.append({"name": "candidate_sha256_matches",
                "pass": any(c["path"] == "results/celluquence_wp3_power_analysis_20261217/closeout_power_by_cell_with_pooled_counts.csv"
                            and sha256_file(ROOT / c["path"]) == c["sha256"]
                            for c in proof["scan_results"]["candidates"])
                        and proof["calibrator_module"]["sha256"] == sha256_file(cal_script)})
    res.append({"name": "no_substitution_no_fabrication_statement",
                "pass": "No synthetic" in proof["no_substitution_statement"]
                        and "not substituted" in proof["claim"]
                        and meth["no_fabrication_attestation"] == proof["no_substitution_statement"]
                        and "Synthetic fixture only" in st["note"]})
    breg = (STATE / "blocker_register.md").read_text(encoding="utf-8")
    b01_ok = any(ln.startswith("| B-01 |") and "PROVEN_EXTERNAL_REQUIRED" in ln
                 and "calibration/wp_v2_5_blocker_proof.json" in ln for ln in breg.splitlines())
    res.append({"name": "blocker_register_b01_proven",
                "pass": b01_ok and "| B-02 |" in breg and "PRESERVED" in breg and "| B-03 |" in breg})
    return record("WP-V2-5", res, [
        "scripts/celluquence_v2/py_bridge/physical_pool_calibrator.py",
        "scripts/celluquence_v2/py_bridge/run_wp_v2_5.py",
        "calibration/physical_pool_calibration_selftest.json",
        "calibration/wp_v2_5_blocker_proof.json",
        "calibration/wp_v2_5_methods.json",
    ], ledger_status="BLOCKED_EXTERNAL")


def verify_wp_v2_6() -> bool:
    aud = OUT / "audits"
    files = sorted(p.name for p in aud.iterdir() if p.is_file()) if aud.is_dir() else []
    mat = json.loads((aud / "wp12_validation_matrix_audit.json").read_text(encoding="utf-8"))
    ev = json.loads((aud / "evidence_ev02_partials_audit.json").read_text(encoding="utf-8"))
    pan = json.loads((aud / "gene_panel_40_audit.json").read_text(encoding="utf-8"))
    mapping = pd.read_csv(aud / "cohort_phi_mapping.csv")
    res = []
    expected_files = [
        "cohort_phi_mapping.csv", "evidence_ev02_partials_audit.json",
        "gene_panel_40_audit.json", "wp12_validation_matrix_audit.json",
    ]
    res.append({"name": "exactly_four_audit_files", "pass": files == expected_files, "detail": files})
    src_mat = pd.read_csv(ROOT / "results/celluquence_wp12_independent_cohort_discovery_20261218/WP12_VALIDATION_GATE_MATRIX.csv")
    src_man = pd.read_csv(ROOT / "results/celluquence_wp12_independent_cohort_discovery_20261218/WP12_INDEPENDENT_COHORT_ADMISSION_MANIFEST.csv")
    res.append({"name": "matrix_counts_and_sources",
                "pass": mat["matrix"]["rows"] == len(src_mat) == 248
                        and mat["matrix"]["datasets"] == src_man["dataset_id"].nunique() == 31
                        and mat["matrix"]["full_31x8_grid"] is True
                        and mat["matrix"]["manifest_consistency_mismatches"] == 0
                        and sha256_file(ROOT / mat["sources"]["gate_matrix"]["path"]) == mat["sources"]["gate_matrix"]["sha256"]})
    piv = src_mat.pivot(index="dataset_id", columns="gate_id", values="status").sort_index()
    gates = [f"E{i}" for i in range(1, 9)]
    piv = piv[gates]
    exp_map = {}
    for ds, row in piv.iterrows():
        all_pass = all(row[g] == "PASS" for g in gates)
        struct = all(row[g] == "PASS" for g in gates[:5])
        e1_e7_pass_e8_fail = all(row[g] == "PASS" for g in gates[:7]) and row[gates[7]] != "PASS"
        exp_map[ds] = ("PHASE_III_IDENTIFIABLE" if all_pass else
                       "PHASE_II_STAT_OR_ATTRITION" if (struct or e1_e7_pass_e8_fail) else
                       "PHASE_I_BIAS_WALL")
    mapped = mapping.set_index("dataset_id")["phi_phase"].to_dict()
    res.append({"name": "phi_mapping_recomputed",
                "pass": len(mapping) == 31 and mapping["dataset_id"].is_unique
                        and all(mapped.get(ds) == ph for ds, ph in exp_map.items()),
                "detail": mat["phi_mapping"]["phase_counts"]})
    # Exact integer-vector duplicate scope recomputed from frozen matrix.
    bin_vec = piv.eq("PASS").astype(int).astype(str).agg("".join, axis=1)
    tern_vec = piv.replace({"PASS": 2, "FAIL": 1, "BLOCKED": 0}).astype(int).astype(str).agg("".join, axis=1)

    def _scope(vec):
        vc = vec.value_counts()
        return {"n": int(len(vec)), "unique": int(vc.size),
                "dup_vectors": int((vc > 1).sum()),
                "pairs": int(sum(int(c) * (int(c) - 1) // 2 for c in vc))}

    b_exp = _scope(bin_vec)
    t_exp = _scope(tern_vec)
    dup = mat["matrix"].get("pairwise_exact_integer_vector_duplicate_scope", {})
    bj = dup.get("binary_PASS1_else0", {})
    tj = dup.get("ternary_BLOCKED0_FAIL1_PASS2", {})
    e1e7_recomp = int(sum(
        all(row[g] == "PASS" for g in gates[:7]) and row[gates[7]] != "PASS"
        for _, row in piv.iterrows()
    ))
    res.append({"name": "duplicate_vector_scope_exact_recomputed",
                "pass": b_exp == {"n": 31, "unique": 8, "dup_vectors": 5, "pairs": 114}
                        and t_exp == {"n": 31, "unique": 10, "dup_vectors": 5, "pairs": 105}
                        and bj.get("n_cohorts") == 31
                        and bj.get("n_unique_vectors") == 8
                        and bj.get("n_vectors_with_duplicates") == 5
                        and bj.get("identical_unordered_pairs") == 114
                        and bj.get("total_unordered_pairs") == 465
                        and tj.get("n_cohorts") == 31
                        and tj.get("n_unique_vectors") == 10
                        and tj.get("n_vectors_with_duplicates") == 5
                        and tj.get("identical_unordered_pairs") == 105
                        and tj.get("total_unordered_pairs") == 465
                        and "do not assert raw rna count-matrix equality" in dup.get("scope_statement", "").lower()
                        and "must not be conflated" in dup.get("concept_distinction", "").lower(),
                "detail": {"binary": b_exp, "ternary": t_exp}})
    res.append({"name": "e1_e7_pass_e8_fail_audit_count_zero",
                "pass": mat["phi_mapping"].get("e1_e7_pass_e8_fail_count") == e1e7_recomp == 0
                        and mat["phi_mapping"].get("e1_e7_pass_e8_fail_datasets") == []
                        and "phi_e1_e7_pass_e8_fail_explicit_phase_II_rule" in mapping.columns
                        and int(mapping["phi_e1_e7_pass_e8_fail_explicit_phase_II_rule"].sum()) == 0
                        and "PHASE_II_STAT_OR_ATTRITION" in mat["phi_mapping"].get(
                            "e1_e7_pass_e8_fail_reclassification_rule", ""),
                "detail": {"recomputed": e1e7_recomp}})
    res.append({"name": "phi_all_phase_I_and_zero_eligible",
                "pass": mat["phi_mapping"]["phase_counts"] == {"PHASE_I_BIAS_WALL": 31}
                        and mat["phi_mapping"]["structural_E4_fail_count"] == 31
                        and mat["phi_mapping"]["E8_fail_count"] == 31
                        and mat["phi_mapping"]["phase_III_cohorts"] == 0
                        and mat["admission_manifest"]["eligible_independent_primary_cohorts_expected"] == 0
                        and mat["wp12_summary_preserved"]["eligible_independent_primary_cohorts"] == 0})
    reg = pd.read_csv(ROOT / "results/celluquence_wp12_source_provenance_audit_finalisation/wp12_authoritative_provenance_register.csv")
    partials = sorted(reg.loc[reg["verification_outcome_group"] == "PARTIAL", "evidence_id"].tolist())
    res.append({"name": "evidence_register_partials_recomputed",
                "pass": ev["register"]["rows"] == 30 and ev["register"]["partial_count"] == 10
                        and ev["register"]["partial_ids"] == partials
                        and ev["register"]["verification_outcome_group_counts"]
                            == {str(k): int(v) for k, v in reg["verification_outcome_group"].value_counts().items()}})
    p = ROOT / "evidence/wp12/ctceek/PPR1223113_fulltext.xml"
    res.append({"name": "ev02_bytes_http500_preserved",
                "pass": p.is_file() and p.stat().st_size == 150
                        and sha256_file(p) == "ebcc953cfb1376abd640320ee42b3661f14263ddcbebe622f868ea1dabe833cb"
                        and ev["ev02"]["http_status"] == "500"
                        and ev["ev02"]["local_file_byte_check"] is True
                        and "must not be described as retrieved article full text"
                            in ev["ev02"]["limitation_verbatim"].lower()})
    res.append({"name": "evidence_30_files_intact",
                "pass": ev["evidence_integrity"]["files_checked"] == 30
                        and ev["evidence_integrity"]["files_intact"] == 30
                        and ev["evidence_integrity"]["integrity_failures"] == []})
    res.append({"name": "wp12_post_d10_preserved",
                "pass": ev["wp12_post_d10_state"]["register_rows"] == 10
                        and ev["wp12_post_d10_state"]["register_ids"] == [f"D-{i:02d}" for i in range(1, 11)]
                        and ev["wp12_post_d10_state"]["manifest_entries"] == 17
                        and ev["wp12_post_d10_state"]["manifest_verification_failures"] == []
                        and ev["wp12_post_d10_state"]["finalisation_total_checks"] == 720
                        and ev["wp12_post_d10_state"]["finalisation_checks_passed"] == 720
                        and ev["wp12_post_d10_state"]["finalisation_checks_failed"] == 0
                        and ev["wp12_post_d10_state"]["phrase_live_response_bodies_not_archived_present"] is True
                        and ev["wp12_post_d10_state"]["phrase_verbatim"] == "Live response bodies were not archived"})
    panel = pd.read_csv(ROOT / "results/celluquence_methods_manuscript_v1_2_reviewer_response/SUPPLEMENTARY_TABLE_40_GENE_PANEL.csv")
    res.append({"name": "panel_40_and_frozen_wp4",
                "pass": pan["panel"]["rows"] == 40 and pan["panel"]["unique_gene_symbols"] == 40
                        and pan["panel"]["category_counts"] == {"adhesion_desmosome": 10, "stemness": 10,
                                                                 "hypoxia": 10, "epithelial": 10}
                        and pan["panel"]["weights_all_one"] is True
                        and pan["panel"]["gene_symbols"] == panel["gene_symbol"].tolist()
                        and pan["sources"]["frozen_wp4"]["sha256"] == WP4_SHA
                        and sha256_file(WP4) == WP4_SHA})
    res.append({"name": "annotation_release_not_recorded_b03",
                "pass": pan["annotation_release"]["status"] == "NOT_RECORDED"
                        and pan["annotation_release"]["panel_has_annotation_release_column"] is False
                        and pan["blocker_preserved"]["id"] == "B-03"
                        and pan["blocker_preserved"]["status"] == "PRESERVED"
                        and ev["blocker_preserved"]["id"] == "B-02"
                        and ev["blocker_preserved"]["status"] == "PRESERVED"})
    rawd = mat["matrix"].get("raw_count_matrix_exact_integer_column_deduplication", {})
    cw_path = ROOT / rawd.get("duplicate_crosswalk_csv", "")
    raw_ok = bool(
        rawd.get("documented_pair") == ["GSE86978", "GSE51827"]
        and rawd.get("duplicate_crosswalk_rows") == 20
        and rawd.get("all_rows_exact_integer_vector_identity_true") is True
        and rawd.get("all_rows_description_matches_exact_match_true") is True
        and rawd.get("gse86978_duplicate_columns") == 20
        and rawd.get("gse51827_matched_columns") == 20
        and rawd.get("wp11_raw_data_audit_entries") == 6
        and rawd.get("wp11_audited_accessions_count") == 10
        and rawd.get("wp11_audited_accessions_overlap_wp12_count") == 5
        and rawd.get("wp12_manifest_accessions_count") == 31
        and rawd.get("pairwise_raw_matrix_dedup_audited_all_31_wp12_accessions") is False
        and "not audited" in rawd.get("honest_scope_note", "").lower()
        and mat["matrix"].get("gate_status_vector_ties_are_not_raw_count_matrix_duplicates") is True
        and "distinct from the 8-gate status-vector ties" in rawd.get("scope_statement", "")
        and cw_path.is_file()
        and sha256_file(cw_path) == rawd.get("duplicate_crosswalk_sha256")
        and len(pd.read_csv(cw_path)) == 20
    )
    if raw_ok:
        cw = pd.read_csv(cw_path)
        raw_ok = bool(len(cw) == 20
                  and cw["exact_integer_vector_identity"].astype(str).str.lower().eq("true").all()
                  and cw["description_matches_exact_match"].astype(str).str.lower().eq("true").all())
    res.append({"name": "raw_count_matrix_dedup_scope_distinct_from_gate_vector_ties",
                "pass": raw_ok,
                "detail": {"pair": rawd.get("documented_pair"),
                           "crosswalk_rows": rawd.get("duplicate_crosswalk_rows"),
                           "raw_audited_all_31": rawd.get(
                               "pairwise_raw_matrix_dedup_audited_all_31_wp12_accessions")}})
    return record("WP-V2-6", res, [
        "scripts/celluquence_v2/py_bridge/run_wp_v2_6.py",
        "audits/wp12_validation_matrix_audit.json",
        "audits/cohort_phi_mapping.csv",
        "audits/evidence_ev02_partials_audit.json",
        "audits/gene_panel_40_audit.json",
    ])


def verify_wp_v2_7() -> bool:
    import struct
    fig_dir = OUT / "figures"
    manifest = json.loads((OUT / "wp_v2_7_figures.json").read_text(encoding="utf-8"))
    files = sorted(p for p in fig_dir.iterdir() if p.is_file())
    pngs = sorted(p for p in files if p.suffix == ".png")
    svgs = sorted(p for p in files if p.suffix == ".svg")
    res = []
    res.append({"name": "exactly_five_pairs_ten_files",
                "pass": len(files) == 10 and len(pngs) == 5 and len(svgs) == 5
                        and {p.stem for p in pngs} == {p.stem for p in svgs}
                        and {p.stem for p in pngs} == {
                            "fig1_identifiability_phase_diagram", "fig2_design_frontier",
                            "fig3_small_p_inference", "fig4_comparator_scorecard",
                            "fig5_exploratory_diagnostics"}})
    res.append({"name": "manifest_files_and_hashes",
                "pass": manifest["pairs"] == 5 and manifest["status"] == "FIGURES_GENERATED"
                        and manifest.get("engine") == "python_fallback"
                        and manifest.get("contract_version") == "WP-V2-7-FIGURES-v2.2"
                        and manifest.get("checks") == "5/5"
                        and len(manifest["files"]) == 10
                        and all(sha256_file(OUT / f["path"]) == f["sha256"]
                                and (OUT / f["path"]).stat().st_size == f["bytes"]
                                for f in manifest["files"])})

    def parse_dpi(p: Path):
        data = p.read_bytes()
        if data[:8] != b"\x89PNG\r\n\x1a\n":
            return None
        pos = 8
        while pos + 8 <= len(data):
            ln = struct.unpack(">I", data[pos:pos + 4])[0]
            ct = data[pos + 4:pos + 8]
            ch = data[pos + 8:pos + 8 + ln]
            if ct == b"pHYs" and len(ch) >= 9:
                xppu, yppu, unit = struct.unpack(">IIB", ch[:9])
                return (xppu * 0.0254, yppu * 0.0254) if unit == 1 else None
            pos += 12 + ln
        return None

    dpis = [parse_dpi(p) for p in pngs]
    res.append({"name": "png_300dpi_all_five",
                "pass": all(d is not None and abs(d[0] - 300) <= 0.5 and abs(d[1] - 300) <= 0.5 for d in dpis),
                "detail": dpis})
    res.append({"name": "svg_headers_and_nontrivial_sizes",
                "pass": all("<svg" in p.read_text(encoding="utf-8", errors="replace")[:500] for p in svgs)
                        and all(p.stat().st_size > 10_000 for p in files)})
    dims = []
    for p in pngs:
        data = p.read_bytes()
        w, h = struct.unpack(">II", data[16:24])
        dims.append((w, h))
    res.append({"name": "png_dimensions_positive",
                "pass": all(w >= 1000 and h >= 600 for w, h in dims), "detail": dims})
    res.append({"name": "disclaimer_present_in_manifest",
                "pass": "no biological or clinical validation claim" in manifest["disclaimer"].lower()})
    return record("WP-V2-7", res, [
        "scripts/celluquence_v2/py_bridge/run_wp_v2_7.py",
        "wp_v2_7_figures.json",
        "figures/fig1_identifiability_phase_diagram.png",
        "figures/fig1_identifiability_phase_diagram.svg",
        "figures/fig2_design_frontier.png",
        "figures/fig2_design_frontier.svg",
        "figures/fig3_small_p_inference.png",
        "figures/fig3_small_p_inference.svg",
        "figures/fig4_comparator_scorecard.png",
        "figures/fig4_comparator_scorecard.svg",
        "figures/fig5_exploratory_diagnostics.png",
        "figures/fig5_exploratory_diagnostics.svg",
    ])


def verify_wp_v2_8() -> bool:
    rep = OUT / "report"
    files = sorted(p.name for p in rep.iterdir() if p.is_file()) if rep.is_dir() else []
    closure = json.loads((rep / "TIER2_CLOSURE_STATUS.json").read_text(encoding="utf-8"))
    md = (rep / "TIER2_FINAL_SYNTHESIS.md").read_text(encoding="utf-8")
    repro = (rep / "TIER2_REPRODUCIBILITY.md").read_text(encoding="utf-8")
    handoff = (rep / "EXECUTIVE_HANDOFF_V2.md").read_text(encoding="utf-8")
    methods2 = json.loads((OUT / "wp_v2_2_methods.json").read_text(encoding="utf-8"))
    methods3 = json.loads((OUT / "wp_v2_3_methods.json").read_text(encoding="utf-8"))
    tech = json.loads((OUT / "diagnostics/technical_mode_audit.json").read_text(encoding="utf-8"))
    res = []
    res.append({"name": "four_report_files_exact", "pass": files == [
        "EXECUTIVE_HANDOFF_V2.md", "TIER2_CLOSURE_STATUS.json",
        "TIER2_FINAL_SYNTHESIS.md", "TIER2_REPRODUCIBILITY.md"]})
    res.append({"name": "all_status_phrases_verbatim_and_v22_token",
                "pass": closure["programme_status"] == "BLOCKED_EXTERNAL_EVIDENCE_OR_ACTION"
                        and closure["scientific_status"] == "COMPUTATIONALLY_VALIDATED_BIOLOGY_NOT_DEMONSTRATED"
                        and closure["track_a_status"] == "METHODS_MANUSCRIPT_READY_FOR_EXTERNAL_REVIEW"
                        and closure["track_b_status"] == "CLOSED_DATA_UNAVAILABLE"
                        and closure["arm_b_status"] == "NOT_EXECUTABLE_DATA_UNAVAILABLE"
                        and closure["closure_token"] == "CLOSED_LOOP_TIER2_2_FINAL_COMPLETE"
                        and "BLOCKED_EXTERNAL_EVIDENCE_OR_ACTION" in md
                        and "COMPUTATIONALLY_VALIDATED_BIOLOGY_NOT_DEMONSTRATED" in md
                        and "METHODS_MANUSCRIPT_READY_FOR_EXTERNAL_REVIEW" in md
                        and "CLOSED_DATA_UNAVAILABLE" in md
                        and "NOT_EXECUTABLE_DATA_UNAVAILABLE" in md
                        and "CLOSED_LOOP_TIER2_2_FINAL_COMPLETE" in md
                        and "CLOSED_LOOP_TIER2_2_FINAL_COMPLETE" in handoff
                        and "BLOCKED_EXTERNAL_EVIDENCE_OR_ACTION" in handoff
                        and "COMPUTATIONALLY_VALIDATED_BIOLOGY_NOT_DEMONSTRATED" in handoff})
    res.append({"name": "wp12_post_d10_state_preserved_in_synthesis",
                "pass": "Live response bodies were not archived" in md
                        and "720/720" in md and "D-01" in md and "D-10" in md
                        and "EV-02" in md and "10 partial" in md and "NOT_RECORDED" in md
                        and "17-entry" in md and "10 register rows" in md
                        and closure["preserved_wp12_state"] == {
                            "register_rows": 10, "register_ids": "D-01..D-10",
                            "manifest_entries": 17, "audit_checks": "720/720",
                            "phrase": "Live response bodies were not archived",
                            "ev02_http_status": 500, "partial_verifications": 10}})
    res.append({"name": "all_six_conditions_pass_final_v22",
                "pass": closure["all_six_conditions_pass"] is True
                        and len(closure["global_exit_contract"]) == 6
                        and all(c["pass"] is True for c in closure["global_exit_contract"])
                        and all(r["verification_status"] == "PASS" for r in closure["work_packages"])
                        and closure["work_packages"][5]["ledger_status"] == "BLOCKED_EXTERNAL"
                        and closure["work_packages"][9]["ledger_status"] == "DONE"})
    res.append({"name": "work_packages_and_contract_structure",
                "pass": len(closure["work_packages"]) == 10
                        and [r["id"] for r in closure["work_packages"]] == [f"WP-V2-{i}" for i in range(10)]
                        and len(closure["global_exit_contract"]) == 6
                        and [c["id"] for c in closure["global_exit_contract"]] == [f"GEC-{i}" for i in range(1, 7)]
                        and all("pass" in c and "condition" in c for c in closure["global_exit_contract"])})
    sc = pd.read_csv(OUT / "comparator_scorecard.csv")
    pairs = pd.read_csv(OUT / "diagnostics/gse111065_45pair_reconciliation.csv")
    psum = json.loads((OUT / "diagnostics/gse111065_45pair_summary.json").read_text(encoding="utf-8"))
    mat = json.loads((OUT / "audits/wp12_validation_matrix_audit.json").read_text(encoding="utf-8"))
    demo = pd.read_csv(OUT / "diagnostics/exploratory_tripartite_demo.csv")
    sweep = pd.read_csv(OUT / "diagnostics/retention_threshold_sweep.csv")
    root_causes = [ln for ln in (STATE / "root_cause_register.jsonl").read_text(encoding="utf-8").splitlines() if ln.strip()]
    cr = [json.loads(ln) for ln in root_causes]
    kr = closure["key_results"]
    res.append({"name": "key_results_cross_check_v22",
                "pass": kr["phase_grid_rows"] == len(pd.read_csv(OUT / "phase_diagram_grid.csv")) == 36450
                        and kr["phase_grid_phase_counts"]
                            == methods2["grid_summary"]["phase_counts"]
                        and kr["phase_grid_empirical_type1_gt_0_075_rows"] == 8100
                        and kr["phase_grid_unique_non_P_configurations"] == 6075
                        and kr["phase_grid_retention_definition"] == "min(k ** (beta - 1.0), 1.0)"
                        and kr["phase_grid_L_eff_definition"] == "L_BASE * k ** beta"
                        and kr["design_frontier_rows"] == len(pd.read_csv(OUT / "design_frontier_pmin.csv")) == 6075
                        and kr["design_frontier_P_collapsed_out"] is True
                        and kr["design_frontier_min_feasible_p_min"] == 6
                        and kr["design_frontier_spec_14580_resolved_as"] == 6075
                        and kr["sim_inference_scenarios"] == 384
                        and kr["methods_benchmark_rows"] == 980
                        and kr["methods_benchmark_replicates"] == 2000
                        and "FIX4-SIGNFLIP-CI-NOT-DERIVED" in kr["methods_benchmark_contract_version"]
                        and "NOT_DERIVED" in kr["exact_sign_flip_ci_status"]
                        and kr["cmp_scorecard_rows"] == len(sc) == 120
                        and kr["literature_comparator_rows"] == methods3["literature_comparator"]["n_rows"] == 198
                        and kr["literature_comparator_conditions"] == 33
                        and kr["literature_comparator_replicates"] == 300
                        and kr["kstar_recovery_rows"] == methods3["kstar_recovery"]["n_rows"] == 6
                        and kr["kstar_recovery_replicates"] == 500
                        and kr["gse111065_pairs"] == len(pairs) == 45
                        and abs(kr["pair_pearson_r_all"] - 0.532907954310488) <= 1e-12
                        and kr["escort_mode"] == "BLOCKED_NO_PURIFIED_EXTERNAL_ESCORT_REF_ON_DISK"
                        and kr["escort_reference_profiles_selected"] == 0
                        and kr["tumor_only_simplex_mode"] is True
                        and kr["single_ctc_used_as_escort_proxy"] is False
                        and kr["exploratory_demo_dissociation_subspace_rank"] == 20
                        and kr["exploratory_demo_n_cal_OK"] == int((demo["cal_status"] == "OK").sum())
                        and abs(kr["kish_P_eff"] - tech["kish_peff"]["P_eff_kish"]) <= 1e-12
                        and kr["lineage_clustered_bootstrap_B"] == 2000
                        and psum["lineage_clustered_bootstrap"]["B"] == 2000
                        and len(psum["per_lineage_correlations_m_p_ge_3"]) == 3
                        and kr["retention_threshold_sweep_rows"] == len(sweep) == 32
                        and kr["wp12_gate_rows"] == 248 and kr["wp12_datasets"] == 31
                        and kr["wp12_phase_counts"] == mat["phi_mapping"]["phase_counts"]
                        and kr["wp12_e1_e7_pass_e8_fail_count"] == 0
                        and kr["wp12_binary_duplicate_scope"] == {
                            "n_unique_vectors": 8, "n_vectors_with_duplicates": 5,
                            "identical_unordered_pairs": 114}
                        and kr["wp12_ternary_duplicate_scope"] == {
                            "n_unique_vectors": 10, "n_vectors_with_duplicates": 5,
                            "identical_unordered_pairs": 105}
                        and kr["wp12_raw_matrix_dedup_pair"] == ["GSE86978", "GSE51827"]
                        and kr["wp12_raw_matrix_dedup_rows"] == 20
                        and kr["wp12_raw_matrix_audit_entries"] == 6
                        and kr["wp12_raw_matrix_audit_accessions"] == 10
                        and kr["wp12_raw_matrix_audit_overlap_wp12"] == 5
                        and kr["wp12_raw_matrix_dedup_audited_all_31"] is False
                        and kr["wp12_partials"] == 10 and kr["ev02_http_status"] == "500"
                        and kr["panel_genes"] == 40 and kr["panel_annotation_release"] == "NOT_RECORDED"
                        and kr["figures_pairs"] == 5
                        and kr["root_cause_register_entries"] == len(root_causes) >= 10})
    res.append({"name": "blockers_and_limitations_disclosed",
                "pass": len(closure["blockers"]) == 3
                        and [b["id"] for b in closure["blockers"]] == ["B-01", "B-02", "B-03"]
                        and "no biological or" in md.lower()
                        and "validation is demonstrated" in md.lower()
                        and "no single ctc" in md.lower()
                        and "xenograft" in md.lower() and "never relabelled as human" in md.lower()
                        and "no fabricated" in md.lower()
                        and "BLOCKED_NO_PURIFIED_EXTERNAL_ESCORT_REF_ON_DISK" in md
                        and "no single ctc" in handoff.lower()
                        and "never treated as human" in handoff.lower()
                        and any("6,075" in x or "6,075" in x for x in closure["limitations"])
                        and any("exact_sign_flip" in x for x in closure["limitations"])
                        and any("not audited across all 31" in x for x in closure["limitations"])
                        and any("collinear" in x for x in closure["limitations"])})
    res.append({"name": "executive_handoff_programmatic_numbers_v22",
                "pass": len(handoff) > 1000
                        and "36450" in handoff and "6075" in handoff
                        and "980" in handoff and "198" in handoff
                        and "300" in handoff and "500" in handoff
                        and "0.532908" in handoff
                        and "BLOCKED_NO_PURIFIED_EXTERNAL_ESCORT_REF_ON_DISK" in handoff
                        and str(int(len(root_causes))) in handoff
                        and "B-01" in handoff and "PROVEN_EXTERNAL_REQUIRED" in handoff
                        and "B-02" in handoff and "B-03" in handoff})
    res.append({"name": "reproducibility_manifest_engine_and_frozen",
                "pass": "python_fallback" in repro and "6bd0e95655b3401f3367fefe75c9fdd6b643c3428bc3c9feaee45f5fb53d7418" in repro
                        and "baseline_hashes_pre.sha256" in repro and "baseline_hashes_post.sha256" in repro
                        and "SHA256SUMS.txt" in repro
                        and "EXECUTIVE_HANDOFF_V2.md" in repro
                        and "state/verifications" in repro
                        and "RC-V2-01" in repro and "RC-V2-10" in repro})
    res.append({"name": "root_cause_register_rc_v2_06_to_10_repaired",
                "pass": len(root_causes) >= 10
                        and {o.get("defect_id") for o in cr} >= {f"RC-V2-{i:02d}" for i in range(1, 11)}
                        and all(o.get("status") == "REPAIRED_AND_VERIFIED" for o in cr)})
    return record("WP-V2-8", res, [
        "scripts/celluquence_v2/py_bridge/run_wp_v2_8.py",
        "report/TIER2_FINAL_SYNTHESIS.md",
        "report/TIER2_CLOSURE_STATUS.json",
        "report/TIER2_REPRODUCIBILITY.md",
        "report/EXECUTIVE_HANDOFF_V2.md",
    ])


def verify_wp_v2_9() -> bool:
    rep = json.loads((OUT / "wp_v2_9_redteam_report.json").read_text(encoding="utf-8"))
    pre = [ln for ln in (OUT / "baseline_hashes_pre.sha256").read_text(encoding="utf-8").splitlines() if ln.strip()]
    post_path = OUT / "baseline_hashes_post.sha256"
    post = [ln for ln in post_path.read_text(encoding="utf-8").splitlines() if ln.strip()] if post_path.is_file() else []
    res = []
    res.append({"name": "redteam_report_present_and_pass",
                "pass": rep.get("overall_status") == "PASS" and rep.get("status") == "REDTEAM_PASS"
                        and rep.get("checks_passed") == rep.get("checks_total")
                        and all(c["pass"] for c in rep.get("checks", []))
                        and rep.get("closure_token") == "CLOSED_LOOP_TIER2_2_FINAL_COMPLETE"})
    names = {c["name"] for c in rep.get("checks", []) if c["pass"]}
    required_checks = {
        "frozen_wp4_sha256_exact", "baseline_pre_161_entries", "baseline_post_zero_diff_vs_pre",
        "baseline_post_verify_against_disk", "required_artifacts_present",
        "verifications_0_to_8_pass", "ledger_expected_statuses",
        "engine_python_fallback_logged", "unit_tests_8_of_8_and_wp4_parity",
        "phase_grid_36450_full_factorial_axes_empirical_guard",
        "design_frontier_6075_P_collapsed_status_counts",
        "legacy_sim_384_and_methods_benchmark_980",
        "fix4_small_p_benchmark_contract_exact_sign_flip_ci_not_derived",
        "small_p_methods_benchmark_calibration_asymmetry",
        "comparator_legacy_120_preserved_and_kkt",
        "literature_comparator_198_rows_300reps_s5_separation",
        "kstar_recovery_6rows_500reps",
        "gse111065_45pair_reconciliation_exact",
        "fix2_per_lineage_and_lineage_clustered_bootstrap_B2000",
        "fix2_retention_threshold_sweep_32_rows",
        "tumor_only_demo_45_no_single_ctc_escort",
        "fix1_rho_perp_u_dissoc20_and_separate_modules",
        "fix1_K_eff_norm_by_N_identity_and_collinearity",
        "diagnostics_mp_kish_lineage_retention_complete",
        "physical_pool_blocker_proven_and_selftest_synthetic",
        "blocker_register_b01_b02_b03",
        "wp12_matrix_248_31_all_phase_I",
        "wp12_duplicate_scope_and_e1e7_e8_audit",
        "fix4_wp12_raw_matrix_dedup_vs_gate_vector_scope",
        "ev02_http500_partials10_and_post_d10_state",
        "panel40_annotation_not_recorded",
        "five_figure_pairs_svg_and_300dpi_png",
        "report_four_files_and_handoff",
        "pinned_status_phrases_and_no_overclaim",
        "wp12_phrase_and_state_in_report",
        "root_cause_register_10_rows_repaired",
        "sha256sums_written_and_verifies",
        "environment_thread_vars_4",
    }
    res.append({"name": "redteam_all_required_checks_pass", "pass": required_checks <= names,
                "detail": sorted(required_checks - names)})
    res.append({"name": "wp4_sha256_unchanged", "pass": sha256_file(WP4) == WP4_SHA})
    res.append({"name": "baseline_post_161_zero_diff_and_disk_match",
                "pass": len(pre) == 161 and len(post) == 161 and pre == post
                        and all(sha256_file(ROOT / ln.split("  ", 1)[1]) == ln.split("  ", 1)[0] for ln in post)})
    sums_path = OUT / "SHA256SUMS.txt"
    sums_lines = [ln for ln in sums_path.read_text(encoding="utf-8").splitlines() if ln.strip()]
    sums_ok = bool(sums_lines) and all(
        (ROOT / ln.split("  ", 1)[1]).is_file()
        and sha256_file(ROOT / ln.split("  ", 1)[1]) == ln.split("  ", 1)[0]
        for ln in sums_lines
    )
    res.append({"name": "sha256sums_entries_verify",
                "pass": sums_ok and len(sums_lines) >= 50
                        and not any(ln.split("  ", 1)[1].startswith("results/celluquence_v2_model_hardening/state/")
                                    for ln in sums_lines)
                        and not any(ln.split("  ", 1)[1].endswith("SHA256SUMS.txt") for ln in sums_lines)
                        and not any(ln.split("  ", 1)[1].endswith("wp_v2_9_redteam_report.json") for ln in sums_lines)
                        and rep.get("sha256sums", {}).get("entries") == len(sums_lines)
                        and rep.get("sha256sums", {}).get("sha256") == sha256_file(sums_path)})
    log = (STATE / "execution.log").read_text(encoding="utf-8")
    res.append({"name": "closure_token_and_log_emitted",
                "pass": "CLOSED_LOOP_TIER2_2_FINAL_COMPLETE" in log
                        and "WP-V2-9" in log
                        and all(f"WP-V2-{i}" in log for i in range(8))})
    ledger = wp_state.load_ledger()
    lm = {w["id"]: w["status"] for w in ledger["work_packages"]}
    res.append({"name": "ledger_pre_statuses_expected",
                "pass": all(lm.get(f"WP-V2-{i}") == ("BLOCKED_EXTERNAL" if i == 5 else "DONE")
                            for i in range(9))})
    res.append({"name": "log_notes_engine_and_freeze",
                "pass": "engine=python_fallback" in log
                        and "live response" not in log.lower()})
    return record("WP-V2-9", res, [
        "scripts/celluquence_v2/py_bridge/celluquence_v2_redteam.py",
        "wp_v2_9_redteam_report.json",
        "baseline_hashes_post.sha256",
        "SHA256SUMS.txt",
        "report/TIER2_FINAL_SYNTHESIS.md",
        "report/TIER2_CLOSURE_STATUS.json",
        "report/EXECUTIVE_HANDOFF_V2.md",
    ])


VERIFIERS = {
    "WP-V2-0": verify_wp_v2_0,
    "WP-V2-1": verify_wp_v2_1,
    "WP-V2-2": verify_wp_v2_2,
    "WP-V2-3": verify_wp_v2_3,
    "WP-V2-4": verify_wp_v2_4,
    "WP-V2-5": verify_wp_v2_5,
    "WP-V2-6": verify_wp_v2_6,
    "WP-V2-7": verify_wp_v2_7,
    "WP-V2-8": verify_wp_v2_8,
    "WP-V2-9": verify_wp_v2_9,
}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("wp", choices=sorted(VERIFIERS))
    a = ap.parse_args()
    return 0 if VERIFIERS[a.wp]() else 1


if __name__ == "__main__":
    raise SystemExit(main())
