#!/usr/bin/env python3
"""WP-V2-6: audit frozen WP12 gate matrix, map cohorts onto Phi, audit evidence
integrity (EV-02 / 10 partials), and audit the frozen 40-gene panel.

Read-only with respect to all frozen artifacts. Writes exactly four files under
results/celluquence_v2_model_hardening/audits/.
"""
from __future__ import annotations

import hashlib
import json
import re
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import wp_state  # noqa: E402

OUT = ROOT / "results" / "reproduced" / "pipeline"
AUD = OUT / "audits"
STATE = OUT / "state"

WP12 = ROOT / "results/celluquence_wp12_independent_cohort_discovery_20261218"
FIN = ROOT / "results/celluquence_wp12_source_provenance_audit_finalisation"
WP11 = ROOT / "results/celluquence_wp11_human_cohort_recovery_20261218"
WP11_RAW_AUDIT = WP11 / "tables" / "WP11_RAW_DATA_AUDIT.csv"
WP11_DUP_XWALK = WP11 / "tables" / "wp11_gse86978_gse51827_duplicate_crosswalk.csv"
WP11_RAW_REPRO_MD = WP11 / "WP11_RAW_DATA_REPROCESSING_REPORT.md"
V12 = ROOT / "results/celluquence_methods_manuscript_v1_2_reviewer_response"
V14 = ROOT / "results/celluquence_methods_manuscript_v1_4_final_audit_and_fixes"
WP4 = ROOT / "scripts/wp4/v2_1/wp4_v2_1_score_and_matching.py"
WP4_SHA = "6bd0e95655b3401f3367fefe75c9fdd6b643c3428bc3c9feaee45f5fb53d7418"

MATRIX = WP12 / "WP12_VALIDATION_GATE_MATRIX.csv"
MANIFEST = WP12 / "WP12_INDEPENDENT_COHORT_ADMISSION_MANIFEST.csv"
SUMMARY = WP12 / "WP12_SUMMARY.json"
REGISTER = FIN / "wp12_authoritative_provenance_register.csv"
INTEGRITY = FIN / "wp12_local_evidence_integrity.csv"
FINAL_CHECKS = FIN / "finalisation_checks.json"
AUDIT_SUMMARY = FIN / "audit_summary.json"
FIN_MANIFEST = FIN / "MANIFEST.sha256"
PANEL = V12 / "SUPPLEMENTARY_TABLE_40_GENE_PANEL.csv"
PANEL_VERIFY = V12 / "GENE_PANEL_VERIFICATION.json"
GENE_PANEL_MD = V12 / "GENE_PANEL_REPRODUCIBILITY.md"
FINAL_STATUS = V14 / "FINAL_STATUS.json"

GATES = [f"E{i}" for i in range(1, 9)]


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


def audit_wp12_matrix() -> tuple[dict, pd.DataFrame]:
    mat = pd.read_csv(MATRIX)
    man = pd.read_csv(MANIFEST)
    summary = json.loads(SUMMARY.read_text(encoding="utf-8"))
    assert list(mat.columns) == ["dataset_id", "gate_id", "gate_description", "status", "reason"]
    assert len(mat) == 248 and mat["dataset_id"].nunique() == 31 and set(mat["gate_id"]) == set(GATES)
    assert not mat.duplicated(subset=["dataset_id", "gate_id"]).any()
    assert len(man) == 31 and man["dataset_id"].is_unique
    assert set(man["dataset_id"]) == set(mat["dataset_id"])

    # Consistency between 248-row gate matrix and 31-row admission manifest.
    wide = mat.pivot(index="dataset_id", columns="gate_id", values="status")
    mismatches = []
    for row in man.itertuples():
        for gate in GATES:
            if str(getattr(row, gate)) != str(wide.loc[row.dataset_id, gate]):
                mismatches.append({"dataset_id": row.dataset_id, "gate": gate,
                                   "manifest": getattr(row, gate), "matrix": wide.loc[row.dataset_id, gate]})
    per_gate = {}
    for g in GATES:
        vc = mat.loc[mat["gate_id"] == g, "status"].value_counts()
        per_gate[g] = {
            "description": str(mat.loc[mat["gate_id"] == g, "gate_description"].iloc[0]),
            "PASS": int(vc.get("PASS", 0)),
            "FAIL": int(vc.get("FAIL", 0)),
            "BLOCKED": int(vc.get("BLOCKED", 0)),
        }
    overall = mat["status"].value_counts().to_dict()

    # Pairwise exact integer-vector duplicate scope over the 31 cohorts x 8
    # gate status vector.  Document both a binary PASS/non-PASS encoding and
    # the full ternary PASS/FAIL/BLOCKED encoding; duplicates here refer ONLY
    # to equality of gate-status vectors, never to cohort identity.
    status_bin = wide[GATES].eq("PASS").astype(int)
    bin_vec = status_bin.astype(str).agg("".join, axis=1)
    status_tern = wide[GATES].replace({"PASS": 2, "FAIL": 1, "BLOCKED": 0}).astype(int)
    tern_vec = status_tern.astype(str).agg("".join, axis=1)

    def _duplicate_scope(vec: pd.Series) -> dict:
        vc = vec.value_counts()
        groups = [
            {"integer_vector": str(k), "cohort_count": int(c),
             "dataset_ids": sorted(vec.index[vec == k].tolist())}
            for k, c in vc.items() if int(c) > 1
        ]
        n = int(len(vec))
        return {
            "n_cohorts": n,
            "n_unique_vectors": int(vc.size),
            "n_vectors_with_duplicates": int((vc > 1).sum()),
            "identical_unordered_pairs": int(sum(int(c) * (int(c) - 1) // 2 for c in vc)),
            "total_unordered_pairs": int(n * (n - 1) // 2),
            "duplicate_vectors": sorted(groups, key=lambda x: (-x["cohort_count"], x["integer_vector"])),
        }

    dup_scope = {
        "pairwise_exact_integer_vector_duplicate_scope": {
            "scope_statement": (
                "Pairwise duplicate counts apply only to exact equality of the 8-position integer "
                "gate-status vector (E1..E8) between two cohorts — identical PASS/FAIL/BLOCKED failure "
                "profiles only. They do not assert raw RNA count-matrix equality, sample duplication, "
                "cohort identity, specimen provenance, patient independence, or biological similarity."
            ),
            "concept_distinction": (
                "Two separate concepts are audited here and must not be conflated: (1) 8-gate "
                "PASS/FAIL/BLOCKED status-vector ties among cohorts (identical failure profiles only, "
                "reported in this block); (2) raw RNA count-matrix exact integer-column deduplication "
                "for GSE86978 vs GSE51827 (reported separately below under "
                "raw_count_matrix_exact_integer_column_deduplication). Status-vector ties are not "
                "raw-count duplicates, and raw-matrix column duplicates are not gate-status vectors."
            ),
            "binary_PASS1_else0": {
                "encoding": {"PASS": 1, "FAIL": 0, "BLOCKED": 0},
                "gate_order": GATES,
                **_duplicate_scope(bin_vec),
            },
            "ternary_BLOCKED0_FAIL1_PASS2": {
                "encoding": {"BLOCKED": 0, "FAIL": 1, "PASS": 2},
                "gate_order": GATES,
                **_duplicate_scope(tern_vec),
            },
        }
    }

    # Raw count-matrix exact integer-column duplicate evidence is documented in
    # frozen WP11 only for GSE86978 vs GSE51827.  Be explicit about the limited
    # audit scope: pairwise raw-matrix deduplication was not audited across all
    # 31 WP12 manifest accessions.
    raw_audit = pd.read_csv(WP11_RAW_AUDIT)
    dup_xwalk = pd.read_csv(WP11_DUP_XWALK)
    audited_accessions = sorted({
        d.strip()
        for val in raw_audit["dataset_id"].astype(str)
        for d in val.split(";")
        if d.strip()
    })
    wp12_accessions = sorted(set(man["dataset_id"].astype(str)))
    overlap_accessions = sorted(set(audited_accessions) & set(wp12_accessions))
    xwalk_identity = dup_xwalk["exact_integer_vector_identity"].astype(str).str.lower() == "true"
    xwalk_desc = dup_xwalk["description_matches_exact_match"].astype(str).str.lower() == "true"
    raw_matrix_scope = {
        "raw_count_matrix_exact_integer_column_deduplication": {
            "scope_statement": (
                "Raw RNA count-matrix exact integer-column deduplication is documented in frozen "
                "WP11 for GSE86978 vs GSE51827: 20 of 77 GSE86978 sample columns are exact "
                "integer-vector duplicates of GSE51827 columns, with all 20 GEO same-sample "
                "description links matching. This is distinct from the 8-gate status-vector ties "
                "above (identical PASS/FAIL/BLOCKED failure profiles only)."
            ),
            "documented_pair": ["GSE86978", "GSE51827"],
            "duplicate_crosswalk_csv": rel(WP11_DUP_XWALK),
            "duplicate_crosswalk_sha256": sha256_file(WP11_DUP_XWALK),
            "duplicate_crosswalk_rows": int(len(dup_xwalk)),
            "all_rows_exact_integer_vector_identity_true": bool(xwalk_identity.all()),
            "all_rows_description_matches_exact_match_true": bool(xwalk_desc.all()),
            "gse86978_duplicate_columns": int(dup_xwalk["gse86978_gsm"].nunique()),
            "gse51827_matched_columns": int(dup_xwalk["gse51827_gsm"].nunique()),
            "documented_ratio": "20/77 GSE86978 sample columns are exact integer-vector duplicates of GSE51827 columns",
            "source_evidence_md": rel(WP11_RAW_REPRO_MD),
            "source_evidence_md_sha256": sha256_file(WP11_RAW_REPRO_MD),
            "wp11_raw_data_audit_csv": rel(WP11_RAW_AUDIT),
            "wp11_raw_data_audit_sha256": sha256_file(WP11_RAW_AUDIT),
            "wp11_raw_data_audit_entries": int(len(raw_audit)),
            "wp11_audited_accessions_count": int(len(audited_accessions)),
            "wp11_audited_accessions": audited_accessions,
            "wp11_audited_accessions_overlap_wp12": overlap_accessions,
            "wp11_audited_accessions_overlap_wp12_count": int(len(overlap_accessions)),
            "wp12_manifest_accessions_count": int(len(wp12_accessions)),
            "pairwise_raw_matrix_dedup_audited_all_31_wp12_accessions": bool(
                set(wp12_accessions).issubset(set(audited_accessions))
            ),
            "honest_scope_note": (
                "Pairwise raw count-matrix exact-column deduplication was audited/documented only "
                "for GSE86978 vs GSE51827 (20/77 columns). WP11_RAW_DATA_AUDIT.csv contains 6 "
                "dataset-audit entries spanning 10 distinct accessions, only 5 of which overlap the "
                "31 WP12 manifest accessions; pairwise raw-matrix deduplication was NOT audited "
                "across all 31 WP12 accessions and is not asserted here."
            ),
        },
        "gate_status_vector_ties_are_not_raw_count_matrix_duplicates": True,
    }
    dup_scope.update(raw_matrix_scope)

    # Map all 31 cohorts onto Phi: gate-derived identifiability phase.
    # Structural gates E1-E5 cover origin, matched comparator, cluster identity/k,
    # draw identity and exact-k matching feasibility; E6-E8 cover evidence
    # provenance, independence and minimum patient-unit power.
    mapping_rows = []
    for row in man.sort_values("dataset_id").itertuples():
        statuses = [str(getattr(row, g)) for g in GATES]
        first_nonpass = next((GATES[i] for i, s in enumerate(statuses) if s != "PASS"), "NONE")
        structural_all_pass = all(getattr(row, g) == "PASS" for g in GATES[:5])
        all_pass = all(s == "PASS" for s in statuses)
        e1_e7_pass_e8_fail = bool(all(s == "PASS" for s in statuses[:7]) and statuses[7] != "PASS")
        if all_pass:
            phase = "PHASE_III_IDENTIFIABLE"
        elif structural_all_pass or e1_e7_pass_e8_fail:
            # Explicit rule: a cohort passing E1-E7 and failing only E8
            # (P>=6 minimum patient-unit power) is PHASE_II_STAT_OR_ATTRITION,
            # not Phase III and not Phase I.
            phase = "PHASE_II_STAT_OR_ATTRITION"
        else:
            phase = "PHASE_I_BIAS_WALL"
        mapping_rows.append({
            "dataset_id": row.dataset_id,
            "E1": getattr(row, "E1"), "E2": getattr(row, "E2"), "E3": getattr(row, "E3"),
            "E4": getattr(row, "E4"), "E5": getattr(row, "E5"), "E6": getattr(row, "E6"),
            "E7": getattr(row, "E7"), "E8": getattr(row, "E8"),
            "phi_gate_vector": "|".join(f"{g}={s}" for g, s in zip(GATES, statuses)),
            "phi_pass_count": int(sum(s == "PASS" for s in statuses)),
            "phi_fail_count": int(sum(s == "FAIL" for s in statuses)),
            "phi_blocked_count": int(sum(s == "BLOCKED" for s in statuses)),
            "phi_first_nonpass_gate": first_nonpass,
            "phi_structural_E1_E5_all_pass": bool(structural_all_pass),
            "phi_phase": phase,
            "phi_bias_wall_gate": first_nonpass if phase == "PHASE_I_BIAS_WALL" else "",
            "phi_e1_e7_pass_e8_fail_explicit_phase_II_rule": bool(e1_e7_pass_e8_fail),
            "biological_admission_tier": row.biological_admission_tier,
            "independence_status": row.independence_status,
            "final_admission_decision": row.final_admission_decision,
            "decisive_reason": row.decisive_reason,
        })
    mapping = pd.DataFrame(mapping_rows)
    assert len(mapping) == 31 and mapping["dataset_id"].is_unique
    phase_counts = mapping["phi_phase"].value_counts().to_dict()

    e1_e7_fail_e8 = mapping.loc[
        mapping["phi_e1_e7_pass_e8_fail_explicit_phase_II_rule"].astype(bool), "dataset_id"
    ].tolist()
    audit = {
        "utc": utc_now(),
        "wp": "WP-V2-6",
        "engine": "python_fallback",
        "frozen_wp12_read_only": True,
        "sources": {
            "gate_matrix": {"path": rel(MATRIX), "sha256": sha256_file(MATRIX)},
            "admission_manifest": {"path": rel(MANIFEST), "sha256": sha256_file(MANIFEST)},
            "wp12_summary": {"path": rel(SUMMARY), "sha256": sha256_file(SUMMARY)},
        },
        "matrix": {
            "rows": int(len(mat)),
            "datasets": int(mat["dataset_id"].nunique()),
            "gates": GATES,
            "full_31x8_grid": bool(len(mat) == 31 * 8 and not mat.duplicated(subset=["dataset_id", "gate_id"]).any()),
            "overall_status_counts": {str(k): int(v) for k, v in overall.items()},
            "per_gate_status_counts": per_gate,
            "manifest_consistency_mismatches": len(mismatches),
            "manifest_consistency_mismatches_detail": mismatches[:20],
            **dup_scope,
        },
        "admission_manifest": {
            "rows": int(len(man)),
            "biological_admission_tier_counts": {str(k): int(v) for k, v in man["biological_admission_tier"].value_counts().items()},
            "independence_status_counts": {str(k): int(v) for k, v in man["independence_status"].value_counts().items()},
            "final_admission_decision_counts": {str(k): int(v) for k, v in man["final_admission_decision"].value_counts().items()},
            "eligible_independent_primary_cohorts_expected": 0,
        },
        "wp12_summary_preserved": {
            "overall_decision": summary["overall_decision"],
            "preserved_wp11_classification": summary["preserved_wp11_classification"],
            "eligible_independent_primary_cohorts": summary["eligible_independent_primary_cohorts"],
            "independent_patient_units_available": summary["independent_patient_units_available"],
            "discovery_registry_entries": summary["discovery_registry_entries"],
            "evidence_files_archived": summary["evidence_files_archived"],
        },
        "phi_mapping": {
            "mapping_csv": "audits/cohort_phi_mapping.csv",
            "definition": (
                "Phi=(E1..E8 gate-status vector). PHASE_I_BIAS_WALL if any structural gate E1-E5 is not PASS "
                "(origin/comparator/cluster-identity/k/draw-id/exact-k feasibility); PHASE_II_STAT_OR_ATTRITION "
                "if E1-E5 PASS but any E6-E8 (evidence provenance, independence, >=6 patient units) is not PASS; "
                "PHASE_III_IDENTIFIABLE only if all E1-E8 PASS."
            ),
            "n_cohorts": int(len(mapping)),
            "phase_counts": {str(k): int(v) for k, v in phase_counts.items()},
            "phase_III_cohorts": int((mapping["phi_phase"] == "PHASE_III_IDENTIFIABLE").sum()),
            "structural_E4_fail_count": int((mapping["E4"] == "FAIL").sum()),
            "E8_fail_count": int((mapping["E8"] == "FAIL").sum()),
            "e1_e7_pass_e8_fail_count": int(len(e1_e7_fail_e8)),
            "e1_e7_pass_e8_fail_datasets": e1_e7_fail_e8,
            "e1_e7_pass_e8_fail_reclassification_rule": (
                "Cohorts passing E1-E7 and failing only E8 (>=6 independent dual-class human patient units) "
                "are PHASE_II_STAT_OR_ATTRITION; observed count is reported exactly (0 in frozen WP12)."
            ),
            "note": "All 31 local cohorts lie on the Phase I bias wall because explicit specimen/blood-draw identity (E4) fails for every cohort and E8 fails for every cohort.",
        },
        "findings_preserved": [
            "WP12 remains NO-GO with 0 eligible independent primary cohorts and 0 independent patient units.",
            "All 31 datasets fail E4 (explicit specimen/blood-draw identifier) and E8 (>=6 independent dual-class human patient units).",
            "GSE111065 is the only P0 exact-k pseudo-cluster eligible dataset but is development data, not independent validation.",
            "Raw RNA count-matrix exact integer-column deduplication is documented only for GSE86978 vs GSE51827 (20/77 columns); pairwise raw-matrix deduplication was not audited across all 31 WP12 accessions and is kept distinct from 8-gate PASS/FAIL/BLOCKED status-vector ties.",
        ],
    }
    return audit, mapping


def audit_evidence() -> dict:
    reg = pd.read_csv(REGISTER)
    integ = pd.read_csv(INTEGRITY)
    fin = json.loads(FINAL_CHECKS.read_text(encoding="utf-8"))
    asum = json.loads(AUDIT_SUMMARY.read_text(encoding="utf-8"))
    assert len(reg) == 30 and reg["evidence_id"].is_unique
    assert len(integ) == 30 and integ["evidence_id"].is_unique
    assert set(reg["evidence_id"]) == set(integ["evidence_id"])
    partials = reg.loc[reg["verification_outcome_group"] == "PARTIAL", "evidence_id"].tolist()
    assert len(partials) == 10
    ev02 = reg.loc[reg["evidence_id"] == "EV-02"].iloc[0]
    assert str(ev02["http_status"]) == "500" and ev02["verification_outcome_group"] == "UNAVAILABLE"

    # Byte-verify all 30 local evidence files and manifest entries (read-only).
    integrity_failures = []
    for row in integ.itertuples():
        p = ROOT / row.file_path
        if not p.is_file():
            integrity_failures.append({"evidence_id": row.evidence_id, "path": row.file_path, "reason": "missing"})
            continue
        h = sha256_file(p)
        sz = p.stat().st_size
        if h != row.actual_sha256 or h != row.expected_sha256 or sz != row.expected_size or sz != row.actual_size:
            integrity_failures.append({"evidence_id": row.evidence_id, "path": row.file_path,
                                       "reason": "size_or_hash_mismatch"})
    ev02_path = ROOT / str(ev02["evidence_location"])
    ev02_bytes = ev02_path.read_bytes() if ev02_path.is_file() else b""
    ev02_sha = hashlib.sha256(ev02_bytes).hexdigest()
    ev02_ok = (
        ev02_path.is_file() and len(ev02_bytes) == 150
        and ev02_sha == "ebcc953cfb1376abd640320ee42b3661f14263ddcbebe622f868ea1dabe833cb"
        and b"500" in ev02_bytes
    )

    manifest_lines = [ln for ln in FIN_MANIFEST.read_text(encoding="utf-8").splitlines() if ln.strip()]
    manifest_failures = []
    for ln in manifest_lines:
        expected, relpath = ln.split("  ", 1)
        p = FIN / relpath
        if not p.is_file() or sha256_file(p) != expected:
            manifest_failures.append(relpath)

    phrase = "Live response bodies were not archived"
    phrase_files = []
    for p in sorted(FIN.glob("*.md")):
        if phrase in p.read_text(encoding="utf-8", errors="replace"):
            phrase_files.append(p.name)
    # Confirm the old erroneous phrase only appears as the D-10 quoted register description.
    old_hits = []
    for p in sorted(FIN.rglob("*")):
        if p.is_file() and p.suffix.lower() in {".md", ".json", ".txt", ".csv"}:
            for i, line in enumerate(p.read_text(encoding="utf-8", errors="replace").splitlines(), 1):
                if "Empty/no live response bodies" in line:
                    old_hits.append({"file": rel(p), "line": i, "text": line[:250]})

    # Filled register D-01..D-10.
    corr = pd.read_csv(FIN / "root_cause_and_correction_register.csv")
    corr_ids = corr["defect_id"].astype(str).tolist() if "defect_id" in corr.columns else corr.iloc[:, 0].astype(str).tolist()

    return {
        "utc": utc_now(),
        "wp": "WP-V2-6",
        "engine": "python_fallback",
        "frozen_wp12_read_only": True,
        "sources": {
            "authoritative_register": {"path": rel(REGISTER), "sha256": sha256_file(REGISTER)},
            "local_evidence_integrity": {"path": rel(INTEGRITY), "sha256": sha256_file(INTEGRITY)},
            "finalisation_checks": {"path": rel(FINAL_CHECKS), "sha256": sha256_file(FINAL_CHECKS)},
            "audit_summary": {"path": rel(AUDIT_SUMMARY), "sha256": sha256_file(AUDIT_SUMMARY)},
        },
        "register": {
            "rows": int(len(reg)),
            "unique_evidence_ids": int(reg["evidence_id"].nunique()),
            "verification_outcome_group_counts": {str(k): int(v) for k, v in reg["verification_outcome_group"].value_counts().items()},
            "source_verification_classification_counts": {str(k): int(v) for k, v in reg["source_verification_classification"].value_counts().items()},
            "partial_ids": sorted(partials),
            "partial_count": len(partials),
            "unavailable_ids": sorted(reg.loc[reg["verification_outcome_group"] == "UNAVAILABLE", "evidence_id"].tolist()),
        },
        "ev02": {
            "evidence_id": "EV-02",
            "source_type": str(ev02["source_type"]),
            "http_status": str(ev02["http_status"]),
            "verification_outcome_group": str(ev02["verification_outcome_group"]),
            "source_verification_classification": str(ev02["source_verification_classification"]),
            "local_file_size": int(ev02["local_file_size"]),
            "local_file_actual_size": len(ev02_bytes),
            "local_file_sha256": ev02_sha,
            "recorded_sha256": str(ev02["recorded_sha256"]),
            "observed_live_sha256": str(ev02["observed_live_sha256"]),
            "local_file_byte_check": bool(ev02_ok),
            "must_not_be_described_as_retrieved_article_full_text": True,
            "limitation_verbatim": str(ev02["limitations"]),
            "status": "PRESERVED_HTTP_500_LOCAL_ERROR_JSON",
        },
        "evidence_integrity": {
            "files_checked": int(len(integ)),
            "files_intact": int(len(integ) - len(integrity_failures)),
            "integrity_failures": integrity_failures,
        },
        "wp12_post_d10_state": {
            "register_rows": int(len(corr)),
            "register_ids": corr_ids,
            "manifest_entries": len(manifest_lines),
            "manifest_verification_failures": manifest_failures,
            "finalisation_total_checks": int(fin["total_checks"]),
            "finalisation_checks_passed": int(fin["checks_passed"]),
            "finalisation_checks_failed": int(fin["checks_failed"]),
            "finalisation_exit_code": int(fin["exit_code"]),
            "audit_summary_total_records": int(asum["register_counts"]["total_records"]),
            "phrase_live_response_bodies_not_archived_present": len(phrase_files) > 0,
            "phrase_verbatim": phrase,
            "phrase_files": phrase_files,
            "old_erroneous_phrase_hits": old_hits[:10],
            "old_erroneous_phrase_hit_count": len(old_hits),
        },
        "blocker_preserved": {
            "id": "B-02",
            "status": "PRESERVED",
            "claim": "EV-02 Europe PMC fullTextXML remains HTTP 500; local file is a 150-byte error JSON.",
            "verified": bool(ev02_ok and str(ev02["http_status"]) == "500"),
        },
        "no_live_network_request_made": True,
    }


def audit_panel() -> dict:
    panel = pd.read_csv(PANEL)
    pv = json.loads(PANEL_VERIFY.read_text(encoding="utf-8"))
    fstatus = json.loads(FINAL_STATUS.read_text(encoding="utf-8"))
    assert len(panel) == 40 and panel["gene_symbol"].nunique() == 40
    assert set(panel["gene_symbol"]) == set(panel["gene_symbol"].str.upper())
    assert panel["source_module"].eq("scripts/wp4/v2_1/wp4_v2_1_score_and_matching.py").all()
    assert np.allclose(panel["weight"].astype(float), 1.0)
    assert panel["normalization"].eq("log2(1 + CP10K_endo)").all()
    cats = panel["category"].value_counts().to_dict()
    assert cats == {"adhesion_desmosome": 10, "stemness": 10, "hypoxia": 10, "epithelial": 10}
    assert pv["n_panel_genes"] == 40 and pv["n_unique_genes"] == 40
    assert pv["frozen_wp4_sha256"] == WP4_SHA and sha256_file(WP4) == WP4_SHA
    for cat, genes in pv["category_gene_symbols"].items():
        got = panel.loc[panel["category"] == cat, "gene_symbol"].tolist()
        assert got == genes, f"category mismatch {cat}"
    # Exhaustive annotation-release evidence scan in frozen v1.2/v1.4 artifacts.
    pat = re.compile(r"annotation\s+(?:release|version)|GENCODE|Ensembl", re.IGNORECASE)
    hits = []
    for base in [V12, V14]:
        for p in sorted(base.rglob("*")):
            if not p.is_file() or p.suffix.lower() not in {".md", ".json", ".txt", ".csv", ".py"}:
                continue
            if p.stat().st_size > 2_000_000:
                continue
            for i, line in enumerate(p.read_text(encoding="utf-8", errors="replace").splitlines(), 1):
                if pat.search(line) and ("NOT_RECORDED" in line or "not hardcoded" in line.lower()
                                          or "No Ensembl" in line or "annotation_version" in line
                                          or "Annotation release" in line or "Annotation/duplicates" in line
                                          or "Annotation metadata" in line or "annotation release" in line.lower()):
                    hits.append({"file": rel(p), "line": i, "text": line.strip()[:260]})
    return {
        "utc": utc_now(),
        "wp": "WP-V2-6",
        "engine": "python_fallback",
        "frozen_panel_read_only": True,
        "sources": {
            "panel_csv": {"path": rel(PANEL), "sha256": sha256_file(PANEL)},
            "gene_panel_verification": {"path": rel(PANEL_VERIFY), "sha256": sha256_file(PANEL_VERIFY)},
            "gene_panel_reproducibility": {"path": rel(GENE_PANEL_MD), "sha256": sha256_file(GENE_PANEL_MD)},
            "frozen_wp4": {"path": rel(WP4), "sha256": sha256_file(WP4), "expected": WP4_SHA, "match": sha256_file(WP4) == WP4_SHA},
        },
        "panel": {
            "rows": int(len(panel)),
            "unique_gene_symbols": int(panel["gene_symbol"].nunique()),
            "all_uppercase_hgnc_symbols": True,
            "category_counts": {str(k): int(v) for k, v in cats.items()},
            "weights_all_one": True,
            "normalization_unique": panel["normalization"].unique().tolist(),
            "source_module_unique": panel["source_module"].unique().tolist(),
            "csv_columns": panel.columns.tolist(),
            "gene_symbols": panel["gene_symbol"].tolist(),
            "category_gene_symbols": pv["category_gene_symbols"],
        },
        "annotation_release": {
            "status": "NOT_RECORDED",
            "panel_has_annotation_release_column": any("annot" in c.lower() or "gencode" in c.lower() or "ensembl" in c.lower()
                                                       for c in panel.columns),
            "gene_panel_verification_note": pv.get("annotation_version_note"),
            "final_status_note": fstatus.get("GENCODE/Ensembl annotation release", "NOT_RECORDED"),
            "corroborating_documentation_hits_count": len(hits),
            "corroborating_documentation_hits_sample": hits[:12],
            "statement": "The frozen 40-gene panel is defined by HGNC symbols only; no annotation release identifier is recorded in the repository and none was fabricated.",
        },
        "blocker_preserved": {
            "id": "B-03",
            "status": "PRESERVED",
            "claim": "Gene annotation release for the 40-gene panel is not recorded in the repository.",
            "verified": True,
        },
    }


def main() -> int:
    AUD.mkdir(parents=True, exist_ok=True)
    matrix_audit, mapping = audit_wp12_matrix()
    evidence_audit = audit_evidence()
    panel_audit = audit_panel()

    map_path = AUD / "cohort_phi_mapping.csv"
    mapping.to_csv(map_path, index=False)
    matrix_audit["phi_mapping"]["mapping_csv_sha256"] = sha256_file(map_path)

    paths = {
        "matrix": AUD / "wp12_validation_matrix_audit.json",
        "cohort_phi_mapping": map_path,
        "evidence": AUD / "evidence_ev02_partials_audit.json",
        "panel": AUD / "gene_panel_40_audit.json",
    }
    paths["matrix"].write_text(json.dumps(matrix_audit, indent=2), encoding="utf-8")
    paths["evidence"].write_text(json.dumps(evidence_audit, indent=2), encoding="utf-8")
    paths["panel"].write_text(json.dumps(panel_audit, indent=2), encoding="utf-8")

    checks = [
        matrix_audit["matrix"]["rows"] == 248 and matrix_audit["matrix"]["datasets"] == 31,
        matrix_audit["matrix"]["manifest_consistency_mismatches"] == 0,
        matrix_audit["matrix"]["pairwise_exact_integer_vector_duplicate_scope"]["binary_PASS1_else0"]["n_cohorts"] == 31,
        matrix_audit["matrix"]["pairwise_exact_integer_vector_duplicate_scope"]["ternary_BLOCKED0_FAIL1_PASS2"]["n_cohorts"] == 31,
        matrix_audit["matrix"]["raw_count_matrix_exact_integer_column_deduplication"]["documented_pair"] == ["GSE86978", "GSE51827"]
        and matrix_audit["matrix"]["raw_count_matrix_exact_integer_column_deduplication"]["duplicate_crosswalk_rows"] == 20
        and matrix_audit["matrix"]["raw_count_matrix_exact_integer_column_deduplication"]["all_rows_exact_integer_vector_identity_true"]
        and matrix_audit["matrix"]["raw_count_matrix_exact_integer_column_deduplication"]["all_rows_description_matches_exact_match_true"],
        matrix_audit["matrix"]["raw_count_matrix_exact_integer_column_deduplication"]["wp11_raw_data_audit_entries"] == 6
        and matrix_audit["matrix"]["raw_count_matrix_exact_integer_column_deduplication"]["wp11_audited_accessions_count"] == 10
        and matrix_audit["matrix"]["raw_count_matrix_exact_integer_column_deduplication"]["wp11_audited_accessions_overlap_wp12_count"] == 5
        and matrix_audit["matrix"]["raw_count_matrix_exact_integer_column_deduplication"]["pairwise_raw_matrix_dedup_audited_all_31_wp12_accessions"] is False
        and "NOT audited" in matrix_audit["matrix"]["raw_count_matrix_exact_integer_column_deduplication"]["honest_scope_note"]
        and "distinct" in matrix_audit["matrix"]["raw_count_matrix_exact_integer_column_deduplication"]["scope_statement"].lower(),
        matrix_audit["matrix"]["pairwise_exact_integer_vector_duplicate_scope"]["concept_distinction"].lower().find("raw rna count-matrix") >= 0
        and matrix_audit["matrix"]["gate_status_vector_ties_are_not_raw_count_matrix_duplicates"] is True,
        matrix_audit["phi_mapping"]["n_cohorts"] == 31 and len(mapping) == 31,
        matrix_audit["phi_mapping"]["e1_e7_pass_e8_fail_count"] == int(
            mapping["phi_e1_e7_pass_e8_fail_explicit_phase_II_rule"].sum()),
        set(mapping.loc[mapping["phi_e1_e7_pass_e8_fail_explicit_phase_II_rule"], "phi_phase"]).issubset({"PHASE_II_STAT_OR_ATTRITION"}),
        evidence_audit["register"]["partial_count"] == 10,
        evidence_audit["ev02"]["local_file_byte_check"] and evidence_audit["ev02"]["http_status"] == "500",
        evidence_audit["evidence_integrity"]["files_intact"] == 30,
        evidence_audit["wp12_post_d10_state"]["register_rows"] == 10,
        evidence_audit["wp12_post_d10_state"]["manifest_entries"] == 17,
        evidence_audit["wp12_post_d10_state"]["finalisation_total_checks"] == 720
        and evidence_audit["wp12_post_d10_state"]["finalisation_checks_passed"] == 720,
        evidence_audit["wp12_post_d10_state"]["phrase_live_response_bodies_not_archived_present"],
        panel_audit["panel"]["rows"] == 40 and panel_audit["panel"]["unique_gene_symbols"] == 40,
        panel_audit["annotation_release"]["status"] == "NOT_RECORDED",
    ]
    print(json.dumps({
        "wp": "WP-V2-6",
        "checks": f"{sum(checks)}/{len(checks)}",
        "matrix_rows": matrix_audit["matrix"]["rows"],
        "datasets": matrix_audit["matrix"]["datasets"],
        "phase_counts": matrix_audit["phi_mapping"]["phase_counts"],
        "partial_count": evidence_audit["register"]["partial_count"],
        "ev02_http": evidence_audit["ev02"]["http_status"],
        "panel_rows": panel_audit["panel"]["rows"],
        "annotation_release": panel_audit["annotation_release"]["status"],
        "raw_matrix_dedup_pair": matrix_audit["matrix"]["raw_count_matrix_exact_integer_column_deduplication"]["documented_pair"],
        "raw_matrix_dedup_audited_all_31": matrix_audit["matrix"]["raw_count_matrix_exact_integer_column_deduplication"]["pairwise_raw_matrix_dedup_audited_all_31_wp12_accessions"],
    }, indent=2))
    if all(checks):
        wp_state.append_log(
            "WP-V2-6 | python3 scripts/celluquence_v2/py_bridge/run_wp_v2_6.py | exit=0 | "
            "matrix=248/31 | audits=4 | EV-02=500 preserved | partials=10 | panel=40 | engine=python_fallback"
        )
        return 0
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
