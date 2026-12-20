#!/usr/bin/env python3
"""WP-V2-1 independent parity test: v2 Python engine vs frozen WP4 v2.1 script.

Reads the frozen WP4 module read-only through importlib and never writes into
any frozen directory.
"""
from __future__ import annotations

import hashlib
import importlib.util
import json
import math
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import fallback_engine as eng  # noqa: E402

OUT = ROOT / "results" / "reproduced" / "pipeline"
WP4 = ROOT / "scripts" / "wp4" / "v2_1" / "wp4_v2_1_score_and_matching.py"
WP4_SHA = "6bd0e95655b3401f3367fefe75c9fdd6b643c3428bc3c9feaee45f5fb53d7418"
PNG = ROOT / "data/external_cohorts/GSE111065_raw/derived/GSE111065_counts_and_logcpm.npz"


def utc_now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_wp4():
    spec = importlib.util.spec_from_file_location("frozen_wp4_v2_1", WP4)
    mod = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(mod)
    return mod


def test_score_synthetic(wp4) -> dict:
    rng = np.random.default_rng(7001)
    gene_names = list(wp4.ALL_40_GENES) + [f"DECOY_{i}" for i in range(15)]
    perm = rng.permutation(len(gene_names))
    gene_names = [gene_names[i] for i in perm]
    counts = rng.integers(0, 500, size=(25, len(gene_names)), dtype=np.int64)
    a = wp4.score_40_gene_cluster_bio(counts, gene_names)
    b = eng.score_40_gene_cluster_bio(counts, gene_names)
    ercc_mask = rng.random(len(gene_names)) < 0.15
    a_e = wp4.score_40_gene_cluster_bio(counts, gene_names, ercc_mask=ercc_mask)
    b_e = eng.score_40_gene_cluster_bio(counts, gene_names, ercc_mask=ercc_mask)
    return {
        "n_cells": int(counts.shape[0]),
        "max_abs_diff": float(np.max(np.abs(a - b))),
        "max_abs_diff_ercc_masked": float(np.max(np.abs(a_e - b_e))),
        "exact_equal": bool(np.array_equal(a, b) and np.array_equal(a_e, b_e)),
        "allclose": bool(np.allclose(a, b, rtol=0, atol=0) and np.allclose(a_e, b_e, rtol=0, atol=0)),
    }


def test_score_gse111065(wp4) -> dict:
    z = np.load(PNG, allow_pickle=True)
    counts = np.asarray(z["counts"], dtype=np.float64)
    genes = [str(g) for g in z["genes"].tolist()]
    a = wp4.score_40_gene_cluster_bio(counts, genes)
    b = eng.score_40_gene_cluster_bio(counts, genes)
    return {
        "n_samples": int(counts.shape[0]),
        "n_genes": int(counts.shape[1]),
        "max_abs_diff": float(np.max(np.abs(a - b))),
        "pearson_r": float(np.corrcoef(a, b)[0, 1]),
        "exact_equal": bool(np.array_equal(a, b)),
    }


def test_downsample(wp4) -> dict:
    rng = np.random.default_rng(7002)
    exact_all = True
    max_diff = 0
    for i in range(30):
        vec = rng.integers(0, 1000, size=80, dtype=np.int64)
        vec[:20] = 0
        target = int(vec.sum() * rng.uniform(0.05, 1.2))
        a = wp4.multivariate_hypergeom_downsample(vec, target, np.random.default_rng(900 + i))
        b = eng.multivariate_hypergeom_downsample(vec, target, np.random.default_rng(900 + i))
        exact_all = exact_all and np.array_equal(a, b)
        max_diff = max(max_diff, int(np.max(np.abs(np.asarray(a, dtype=np.int64) - np.asarray(b, dtype=np.int64)))))
    return {"n_trials": 30, "exact_equal": bool(exact_all), "max_abs_diff": max_diff}


def make_matching_fixture(seed: int = 7003):
    rng = np.random.default_rng(seed)
    n_genes = 60
    base = rng.random(n_genes) + 0.05
    base /= base.sum()
    rows = []
    count_rows = []
    cell_ids = []
    # 3 patients x 2 draws; each has pseudo-clusters (k=2,3) and singleton pool.
    for pi in range(3):
        pid = f"P{pi}"
        for di in range(2):
            did = f"D{pi}_{di}"
            cluster_specs = [(2, 1.0), (3, 0.8)]
            if pi == 2 and di == 0:
                # low-depth cluster to exercise min_post_match_depth/min_keep_frac
                cluster_specs.append((2, 0.02))
            for ci, (k, scale) in enumerate(cluster_specs):
                # cluster profile slightly shifted
                prof = base * rng.uniform(0.6, 1.4, size=n_genes)
                prof /= prof.sum()
                cell_prof = prof.copy()
                # cluster cell counts = sum of k sub-profiles
                Lcell = int(4000 * scale)
                c = rng.multinomial(Lcell, cell_prof).astype(np.int64)
                cid = f"{pid}_{did}_CL{ci}"
                rows.append({
                    "patient_id": pid, "blood_draw_id": did, "cell_id": cid,
                    "y_cluster": 1, "n_cells": k, "qc_pass": True,
                    "tumour_origin_confirmed": True,
                })
                cell_ids.append(cid)
                count_rows.append(c * k)
            # singles: 14 per draw with varying depth
            for si in range(14):
                Lcell = int(rng.choice([1200, 2500, 4000, 6000]))
                c = rng.multinomial(Lcell, base).astype(np.int64)
                cid = f"{pid}_{did}_S{si}"
                rows.append({
                    "patient_id": pid, "blood_draw_id": did, "cell_id": cid,
                    "y_cluster": 0, "n_cells": 1, "qc_pass": True,
                    "tumour_origin_confirmed": True,
                })
                cell_ids.append(cid)
                count_rows.append(c)
            # one failed-QC single and one low-depth single
            for tag, qc, Lcell in [("QC", False, 3000), ("LOW", True, 200)]:
                c = rng.multinomial(Lcell, base).astype(np.int64)
                cid = f"{pid}_{did}_{tag}"
                rows.append({
                    "patient_id": pid, "blood_draw_id": did, "cell_id": cid,
                    "y_cluster": 0, "n_cells": 1, "qc_pass": qc,
                    "tumour_origin_confirmed": True,
                })
                cell_ids.append(cid)
                count_rows.append(c)
    df = pd.DataFrame(rows)
    counts = np.vstack(count_rows).astype(np.int64)
    return df, counts, cell_ids


def test_matching(wp4) -> dict:
    df, counts, cell_ids = make_matching_fixture()
    kw = dict(seed=20261218, allow_reuse=False, depth_caliper_log10=0.10,
              min_post_match_depth=1000, min_keep_frac=0.25, build_arm_c=True)
    a_ab, a_abc, a_bc, a_bcc, a_audit = wp4.build_wp4_v2_1_matched_pairs(
        df.copy(), counts.copy(), list(cell_ids), **kw
    )
    b_ab, b_abc, b_bc, b_bcc, b_audit = eng.build_v2_matched_pairs(
        df.copy(), counts.copy(), list(cell_ids), **kw
    )
    frames_equal = bool(a_ab.equals(b_ab) and a_bc.equals(b_bc))
    counts_equal = bool(np.array_equal(a_abc, b_abc) and np.array_equal(a_bcc, b_bcc))
    audits_equal = bool(a_audit == b_audit)
    return {
        "ab_rows": int(len(a_ab)),
        "bc_rows": int(len(a_bc)),
        "ab_counts_shape": list(a_abc.shape),
        "bc_counts_shape": list(a_bcc.shape),
        "frames_equal": frames_equal,
        "counts_equal": counts_equal,
        "audits_equal": audits_equal,
        "matched_ab_pairs": int(a_audit["matched_ab_pairs"]),
        "matched_bc_pairs": int(a_audit["matched_bc_pairs"]),
        "rejected_ab_caliper_or_excessive_thinning": int(a_audit["rejected_ab_caliper_or_excessive_thinning"]),
        "unmatched_ab_clusters": int(a_audit["unmatched_ab_clusters"]),
    }


def main() -> int:
    sha = sha256_file(WP4)
    wp4 = load_wp4()
    checks = {
        "wp4_sha256_match": sha == WP4_SHA,
        "score_synthetic": test_score_synthetic(wp4),
        "score_gse111065": test_score_gse111065(wp4),
        "downsample": test_downsample(wp4),
        "matching": test_matching(wp4),
    }
    ok = bool(
        checks["wp4_sha256_match"]
        and checks["score_synthetic"]["allclose"]
        and checks["score_gse111065"]["max_abs_diff"] <= 1e-12
        and checks["downsample"]["exact_equal"]
        and checks["matching"]["frames_equal"]
        and checks["matching"]["counts_equal"]
        and checks["matching"]["audits_equal"]
        and checks["matching"]["matched_ab_pairs"] > 0
    )
    report = {
        "utc": utc_now(),
        "wp": "WP-V2-1",
        "test": "WP4 v2.1 exact parity",
        "engine": "python_fallback",
        "wp4_path": str(WP4.relative_to(ROOT)),
        "wp4_sha256_expected": WP4_SHA,
        "wp4_sha256_actual": sha,
        "wp4_unchanged": sha == WP4_SHA,
        "checks": checks,
        "overall_status": "PASS" if ok else "FAIL",
    }
    (OUT / "wp4_parity_report.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(json.dumps({"overall_status": report["overall_status"], "checks": {
        k: (v if isinstance(v, bool) else ("ok" if (
            v.get("allclose", v.get("exact_equal", v.get("frames_equal", False)))
        ) else "FAIL")) for k, v in checks.items()
    }}, indent=2))
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
