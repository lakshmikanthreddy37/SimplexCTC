# Reproducibility Guide — SimplexCTC v1.0.2-review

This document describes exactly what is included in the release, what can be
verified offline, what requires external data, and how the frozen audit trail
maps onto the published artifacts.

> **Scope.** Every benchmark in this release is mathematical, computational, or
> exploratory. No biological or clinical validation is demonstrated. The
> exploratory `GSE111065` analysis uses mixed human and xenograft-model
> development pairs and is not independent confirmatory validation.

---

## 1. Environment

The release was produced and verified with:

| Component | Version |
|---|---|
| Python | 3.13.13 |
| NumPy | 2.5.5 |
| SciPy | 1.18.1 |
| pandas | 2.3.3 |
| Matplotlib | 3.11.2 |
| Platform | macOS (arm64) |

`requirements.txt` pins these versions. The code uses only NumPy/SciPy/pandas/
Matplotlib; no Rust toolchain is required. Original heavy runs used four
threads:

```bash
export RAYON_NUM_THREADS=4 OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 \
       MKL_NUM_THREADS=4 NUMEXPR_NUM_THREADS=4
```

---

## 2. What `make verify` checks

`make verify` runs `tests/test_reviewer_repro.py`, which executes in well under
30 seconds on an Apple M2 and asserts:

1. **U1–U8 mathematical unit tests** (`src/simplexctc/fallback_engine.py`):
   - `U1` zero-safe Dirichlet columns sum to one and are non-negative;
   - `U2` certified Poisson–KL KKT gap `<= 1e-8` over repeated random projections;
   - `U3` Theorem 1 scale invariance and exact-zero population exteriority;
   - `U4` uniform-tilt behaviour;
   - `U5` Theorem 2 CGF identity to `<= 1e-12`;
   - `U6` escort recovery;
   - `U7` effective-`k` recovery;
   - `U8` null calibration.
2. **Phase grid** (`results/tables/phase_diagram_grid.csv`): exactly `36,450`
   rows; `retention`, `L_eff`, finite-hull variance factor, sampling SE,
   `d_eff`, and `B_half_var` recomputed and matched; phase labels recomputed
   and matched; phase counts `9,720 / 13,396 / 13,334`; `6,075` unique non-`P`
   configurations.
3. **Design frontier** (`results/tables/design_frontier_pmin.csv`): exactly
   `6,075` rows, no `P` column, status counts
   `3,402 / 1,620 / 558 / 495`.
4. **Small-`P` benchmark** (`results/tables/sim_inference_methods_benchmark.csv`):
   exactly `980` rows, 7 methods, 7 scenarios, `P in {6,10,15,20,30}`,
   `2,000` valid replicates, zero invalid rate, and the exact sign-flip method
   correctly reports no confidence interval.
5. **Comparator scorecard** (`results/tables/literature_comparator_scorecard.csv`):
   exactly `198` rows; `effect_level` parses on a plain `pd.read_csv` with
   **zero** NaNs and only `NULL_EFFECT` / `ALT_EFFECT`; `33` suite-condition
   groups; `300` replicates; neutral-baseline maximum false-positive rate
   `<= 0.10`; 3× non-panel dilution separates C5 (calibrated) from C4/C6.
6. **`k*` recovery** (`results/tables/kstar_recovery_benchmark.csv`): exactly
   `6` rows, `500` replicates, `P in {6,12,20}`, scenarios
   `STEP_KSTAR_4` / `PURE_NULL_KSTAR_NONE`.
7. **Exploratory `GSE111065`** (`results/tables/diagnostics/gse111065_45pair_reconciliation.csv`):
   `45` unique accessions, `7` human-source and `38` xenograft-model pairs,
   `41` pseudo-downsampled and `4` natural-downsampled dispositions.
8. **31-cohort provenance audit** (`results/audits/wp12_validation_matrix_audit.json`):
   `248` gate rows over `31` datasets, all `31` in `PHASE_I_BIAS_WALL`, zero
   `E1–E7 pass / E8 fail` datasets.
9. **Figures**: five PNG + five SVG pairs with matching stems.
10. **Checksums**: `SHA256SUMS.txt` lists every published file with a matching
    SHA-256 and no stale or missing entries.
11. **Schema**: the 40-gene panel has `40` unique symbols.
12. **Leak scan**: no local absolute paths, personal identifiers, credentials,
    or unrelated-project terms in published text files.
13. **Provenance**: frozen WP4 SHA-256 is the exact 64-character digest
    `6bd0e95655b3401f3367fefe75c9fdd6b643c3428bc3c9feaee45f5fb53d7418`,
    the source baseline has `161` entries with zero diff, the independent
    red-team result is `45/45`, the root-cause register has `13` rows, and the
    closure token is `CLOSED_LOOP_TIER2_3_LOCKED_COMPLETE`.

---

## 3. What `make reproduce` checks

`make reproduce` re-derives the published invariants from the included
artifacts and writes `results/reproduced/reproduction_report.json`. It does not
download data. It runs the same U1–U8 tests plus the artifact checks above and
reports a per-check pass/fail JSON.

`make smoke` runs the same checks but validates only the first 2,000 phase-grid
rows, for a quick sanity pass.

---

## 4. What requires external data

The release intentionally omits raw GEO matrices and derived count matrices.
The following are **not** re-runnable from this repository alone:

- Rebuilding `GSE111065` derived counts from raw GEO supplementary files.
- The full 31-cohort provenance sweep, which depends on external cohort tables
  from the development workspace.
- Physical `k`-cell pool calibration, which is externally blocked (`B-01`).

The scripts under `src/simplexctc/` are the archival pipeline runners from the
development workspace. They are included for transparency and have been made
path-portable, but several require external cohort tables or derived `.npz`
files that are not bundled. They are **not** invoked by `make verify`.

To inspect or rebuild exploratory `GSE111065` diagnostics, download the public
series from NCBI GEO:

<https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE111065>

Place files under `data/external_cohorts/GSE111065_raw/` (git-ignored). The
frozen exploratory reference remains
`results/tables/diagnostics/gse111065_45pair_reconciliation.csv` and
`gse111065_45pair_summary.json`.

---

## 5. Determinism and seeds

All stochastic components use the fixed seed `20261219` and deterministic
sub-seeds derived from a stable string hash, so repeated runs on the same
environment reproduce identical tables. The published tables are frozen; the
verification recomputes their analytic columns rather than regenerating them.

---

## 6. Provenance and audit trail

| Item | Location | Value |
|---|---|---|
| Frozen WP4 reference SHA-256 | `results/audits/PROVENANCE.json` | `6bd0e95655b3401f3367fefe75c9fdd6b643c3428bc3c9feaee45f5fb53d7418` |
| Source baseline manifest | development workspace (not bundled) | `161` entries, `0` diff |
| Independent red-team | `results/audits/wp_v2_9_redteam_report.json` | `45/45` pass, `0` failed |
| Root-cause register | `results/audits/root_cause_register.jsonl` | `13` rows (`RC-V2-01`…`RC-V2-13`) |
| Closure token | `results/audits/TIER2_CLOSURE_STATUS.json` | `CLOSED_LOOP_TIER2_3_LOCKED_COMPLETE` |
| Detailed hardening report | `results/audits/HARDENED_V2_3_DETAILED_REPORT.md` | v2.3 locked |
| Figure contract | `results/audits/wp_v2_7_figures.json` | `WP-V2-7-FIGURES-v2.3`, `6/6` |
| Engine info | `results/audits/engine_info.json` | Python fallback (no Rust toolchain) |

Audit filenames preserve their internal development identifiers (`wp_v2_*`,
`wp12_*`) so that hashes and references remain traceable. The top-level
documentation uses journal terminology.

---

## 7. External blockers

| ID | Blocker |
|---|---|
| `B-01` | Physical `k`-cell pool calibration requires external non-CTC physical-pool data. |
| `B-02` | The `EV-02` source endpoint returned HTTP `500`; no live response body was archived. |
| `B-03` | The 40-gene panel annotation release is `NOT_RECORDED`; symbols only. |

These blockers are scientific/evidence limitations, not code defects. They are
recorded in `results/audits/blocker_register.md` and
`results/audits/calibration/wp_v2_5_blocker_proof.json`.

---

## 8. Integrity check

To verify every published file:

```bash
shasum -a 256 -c SHA256SUMS.txt
```

To regenerate the manifest after intentional changes:

```bash
make checksums
```
