#!/usr/bin/env python3
"""Fast reviewer verification for the SimplexCTC v1.0 release.

Run from the repository root:
    PYTHONPATH=src python3 tests/test_reviewer_repro.py

The script is intentionally plain Python (no pytest dependency). It verifies:
  * U1–U8 mathematical unit tests;
  * core CSV/JSON row counts and schema invariants;
  * the five 300-dpi PNG + SVG figure pairs;
  * SHA256SUMS.txt coverage and hashes;
  * absence of local absolute paths, credentials, and unrelated-project terms.

All checks are computational. No biological or clinical validation is claimed.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import pandas as pd  # noqa: E402

from simplexctc import checksums  # noqa: E402
from simplexctc import reproduce as rep  # noqa: E402

TEXT_SUFFIXES = {
    ".py", ".md", ".txt", ".csv", ".json", ".jsonl", ".cff", ".yml", ".yaml",
    ".toml", ".cfg", ".ini", ".svg", ".sh", ".mk", "",
}
SKIP_TEXT_SUFFIXES = {".png", ".jpg", ".jpeg", ".pdf", ".npz", ".gz", ".zip", ".pyc"}


def check_schema() -> None:
    grid = pd.read_csv(rep.TABLES_DIR / "phase_diagram_grid.csv")
    assert list(grid.columns)[:9] == [
        "grid_id", "delta_bio", "sigma_delta", "pi_delta", "k", "beta",
        "N_single", "gamma_1", "P",
    ]
    frontier = pd.read_csv(rep.TABLES_DIR / "design_frontier_pmin.csv")
    assert "P" not in frontier.columns
    lit = pd.read_csv(rep.TABLES_DIR / "literature_comparator_scorecard.csv")
    assert lit["effect_level"].isna().sum() == 0
    assert set(lit["effect_level"].unique()) == {"NULL_EFFECT", "ALT_EFFECT"}
    panel = pd.read_csv(rep.TABLES_DIR / "SUPPLEMENTARY_TABLE_40_GENE_PANEL.csv")
    assert len(panel) == 40 and panel["gene_symbol"].is_unique


def check_leaks() -> None:
    forbidden = [
        "/Users" + "/", "lakshmi" + "kanthreddy", "7396" + "980319", "@" + "gmail",
        "BEGIN PRIVATE" + " KEY", "gh" + "p_", "AI" + "za",
        "shear" + "_frailty", "mechanical" + "_adaptation", "PHASE_III" + "_CORRECTED",
        "ME" + "CAS", "Cite" + "Guard",
    ]
    hits: list[str] = []
    for path, rel in checksums.iter_published(ROOT):
        if path.suffix.lower() in SKIP_TEXT_SUFFIXES:
            continue
        if path.suffix.lower() not in TEXT_SUFFIXES and path.name != "Makefile":
            continue
        try:
            text = path.read_text(encoding="utf-8", errors="ignore")
        except OSError:
            continue
        for token in forbidden:
            if token in text:
                hits.append(f"{rel}: {token}")
    assert not hits, "forbidden tokens found:\n" + "\n".join(hits[:20])


def check_provenance() -> None:
    prov = json.loads((rep.AUDITS_DIR / "PROVENANCE.json").read_text(encoding="utf-8"))
    assert prov["frozen_reference_sha256"] == (
        "6bd0e95655b3401f3367fefe75c9fdd6b643c3428bc3c9feaee45f5fb53d7418"
    )
    assert len(prov["frozen_reference_sha256"]) == 64
    assert prov["source_baseline_entries"] == 161
    assert prov["source_baseline_zero_diff"] is True
    assert prov["independent_redteam_checks"] == "45/45"
    assert prov["root_cause_register_rows"] == 13
    assert prov["release_closure"] == "CLOSED_LOOP_TIER2_3_LOCKED_COMPLETE"


def main() -> int:
    checks = {
        "unit_tests_U1_U8": rep.check_unit_tests(),
        "phase_grid": rep.check_phase_grid(smoke=False),
        "design_frontier": rep.check_frontier(),
        "small_p_benchmark": rep.check_small_p(),
        "comparator_scorecard": rep.check_comparator(),
        "kstar_recovery": rep.check_kstar(),
        "gse111065_exploratory": rep.check_gse(),
        "cohort_audit_31": rep.check_wp12_audit(),
        "figures": rep.check_figures(),
        "sha256sums": rep.check_checksums(),
    }
    check_schema()
    check_leaks()
    check_provenance()

    failed = [name for name, result in checks.items() if not result["pass"]]
    print(json.dumps({
        "release": "SimplexCTC v1.0.0",
        "checks_passed": len(checks) - len(failed),
        "checks_total": len(checks),
        "failed": failed,
        "schema": "PASS",
        "leak_scan": "PASS",
        "provenance": "PASS",
        "sha256sums_entries": len(checksums.build_manifest(ROOT)),
    }, indent=2))
    if failed:
        print(json.dumps({k: checks[k] for k in failed}, indent=2))
        return 1
    print("REVIEWER_VERIFICATION_PASS")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
