# Celluquence v2.3 (Tier 2.3 Locked) — Detailed Scientific Hardening Report

**Generated (UTC):** 2026-12-20T07:27:43Z  
**Engine used:** `python_fallback` (`rustc`/`cargo` absent; authorized Python fallback)  
**Frozen WP4 SHA-256:** `6bd0e95655b3401f3367fefe75c9fdd6b643c3428bc3c9feaee45f5fb53d7418` (unchanged)  
**Baseline manifest:** 161 frozen entries; `baseline_hashes_post.sha256` equals pre-baseline with 0 diff (`True`)  
**Closure token:** `CLOSED_LOOP_TIER2_3_LOCKED_COMPLETE`  
**Contract version:** `WP-V2-8-SYNTHESIS-v2.3`

## 1. Status phrases and scope (verbatim)

| Field | Status |
|---|---|
| Programme | `BLOCKED_EXTERNAL_EVIDENCE_OR_ACTION` |
| Scientific | `COMPUTATIONALLY_VALIDATED_BIOLOGY_NOT_DEMONSTRATED` |
| Track A (methods manuscript) | `METHODS_MANUSCRIPT_READY_FOR_EXTERNAL_REVIEW` |
| Track B (independent cohort validation) | `CLOSED_DATA_UNAVAILABLE` |
| Arm B (physical pool comparator) | `NOT_EXECUTABLE_DATA_UNAVAILABLE` |
| Closure token | `CLOSED_LOOP_TIER2_3_LOCKED_COMPLETE` |

All results are computational or synthetic. No biological or clinical validation is demonstrated. No fabricated data, accession IDs, cluster sizes `k`, annotations, references, or URLs were introduced. The `E1–E8` admission gates and the `P >= 6` independent patient-unit requirement were not lowered. GSE111065 is exploratory development data only and is not a confirmatory or independent validation cohort. Xenograft-model pairs are never relabelled as human. No single CTC is used as an escort or stromal proxy (escort mode `BLOCKED_NO_PURIFIED_EXTERNAL_ESCORT_REF_ON_DISK`; 0 escort reference profiles).

## 2. Root-cause register (13 entries)

The append-only `state/root_cause_register.jsonl` contains `13` rows (`RC-V2-01`..`RC-V2-13`), all `REPAIRED_AND_VERIFIED`; existing rows were preserved and `RC-V2-11`..`RC-V2-13` were appended for Tier 2.3.

| Defect | Fix | WP | Component | Status |
|---|---|---|---|---|
| RC-V2-01 | FIX1 | WP-V2-4 | GSE111065 diagnostics / escort basis / rho_perp residual definition | REPAIRED_AND_VERIFIED |
| RC-V2-02 | FIX2 | WP-V2-2 | Small-P inference calibration benchmark and legacy phase MC validation schema | REPAIRED_AND_VERIFIED |
| RC-V2-03 | FIX3 | WP-V2-3 | Comparator scorecard lacked literature comparators and k* step-recovery benchmark | REPAIRED_AND_VERIFIED |
| RC-V2-04 | FIX4 | WP-V2-2, WP-V2-6 | Phase-diagram/design-frontier design space and frozen WP12 audit scope documentation | REPAIRED_AND_VERIFIED |
| RC-V2-05 | FIX5 | WP-V2-7, WP-V2-8, WP-V2-9 | Figures, synthesis/handoff reports, red-team anti-tautology checks, closure manifests/verifiers | REPAIRED_AND_VERIFIED |
| RC-V2-06 | FIX1 | WP-V2-4, WP-V2-1 | GSE111065 exploratory residual subspace definition, separate biological-module projections, and K_eff pool-size collinearity diagnostic | REPAIRED_AND_VERIFIED |
| RC-V2-07 | FIX2 | WP-V2-4 | GSE111065 45-pair reconciliation lineage-level summaries, clustered uncertainty, and retention-threshold sweep | REPAIRED_AND_VERIFIED |
| RC-V2-08 | FIX3 | WP-V2-2 | Full-factorial analytic phase grid, design-frontier P collapse, retention/effective-depth specification, and empirical Type I guard | REPAIRED_AND_VERIFIED |
| RC-V2-09 | FIX4 | WP-V2-2, WP-V2-6 | Small-P benchmark exact_sign_flip CI honesty and WP12 raw count-matrix dedup versus gate-status-vector tie scope | REPAIRED_AND_VERIFIED |
| RC-V2-10 | FIX5 | WP-V2-7, WP-V2-8, WP-V2-9 | Regenerated v2.2 figures/reports/verifiers/red-team anti-tautology checks, closure token, SHA256SUMS and detailed hardening report | REPAIRED_AND_VERIFIED |
| RC-V2-11 | FIX6 | WP-V2-3 | Literature comparator C5 Aitchison/ILR balance estimator | REPAIRED_AND_VERIFIED |
| RC-V2-12 | FIX7 | WP-V2-3 | Literature comparator C4 frozen WP4 40-gene scalar matched-pair estimator | REPAIRED_AND_VERIFIED |
| RC-V2-13 | FIX8 | WP-V2-3, WP-V2-8, WP-V2-9 | Comparator CSV effect_level parse trap, per-suite/per-condition reporting, report nits and v2.3 red-team closure | REPAIRED_AND_VERIFIED |

### Tier 2.2 repairs preserved (`RC-V2-01`..`RC-V2-10`)

- **Fix 1 (`RC-V2-06`)** — `rho_perp` is the fraction of deviance-residual squared norm orthogonal to the curated disjoint 20-gene dissociation-stress indicator subspace `U_dissoc` (`rho_basis="u_dissoc"`): 20/20 requested genes matched (`dissociation_subspace_rank=20`), disjoint from the 40-gene panel. The four biological modules remain separate diagnostic columns (`module_projection_*`, `module_projection_frac_*`, aliases `mod_*_frac`), never projected out inside `rho_perp`, and do not sum to `1 - rho_perp`. `r_emerg` and `r_emerg_l2_norm` are separate and never equal to `rho_perp`. Exploratory diagnostics (45 GSE111065 pairs, Tumor-Only Simplex Mode): median `rho_perp` = 0.991779378554, median `r_emerg` = 0.650773, median `K_eff` = 12.951363, median `K_eff_norm_by_N` = 0.569513. Raw `K_eff` is collinear with pool size N; `K_eff_norm_by_N` is reported and does not identify a biological cluster count.
- **Fix 2 (`RC-V2-07`)** — Pair-level descriptive Pearson r = 0.532907954310 (endogenous-only 0.532235558191), Spearman rho = 0.588932806324; N=45 p-values are descriptive diagnostics only. Per-lineage correlations for `m_p >= 3` (Br16, Br61, LM2), lineage-mean correlations (all 7 / human-only 4 / xenograft-only 3), and lineage-clustered bootstrap 95% CIs (`B=2000`) are in `diagnostics/gse111065_45pair_summary.json`; 32-row retention sweep is in `diagnostics/retention_threshold_sweep.csv`. These wide descriptive intervals are non-confirmatory.
- **Fix 3 (`RC-V2-08`)** — Full-factorial analytic grid `36,450` rows (36,450) over the enumerated axes: phase counts PHASE_I=9720, PHASE_II=13396, PHASE_III=13334; 8100 cells with empirical Type I > 0.075 are Phase II with zero Phase III violations. Retention = `min(k ** (beta - 1.0), 1.0)`; `L_eff = L_BASE * k ** beta`; `N_single` enters only finite-hull factor `1 + 1/N_single`. Frontier collapses `P` out to `6,075` unique non-P configurations (5 x 5 x 3 x 3 x 3 x 3 x 3); the specification's quoted `14,580` is arithmetically inconsistent with its own axes and the discrepancy is documented without fabricating rows. Status counts FRONTIER_PMIN=3402, INFEASIBLE_BIAS_WALL=1620, STAT_WALL_POWER_LT_0.80_AT_P60=558, ATTRITION_WALL_RETENTION_LT_0.50=495; minimum feasible `p_min=6`, maximum `60`; 1107 guard-raised p_min. Legacy 384-scenario simulation (`B=200`) and 980-row 7-method small-P benchmark (2000 reps/condition) preserved.
- **Fix 4 (`RC-V2-09`)** — `exact_sign_flip` CI fields are honestly unavailable (`ci_coverage_at_0 = NaN`, `median_ci_width = NaN`, `ci_available = false`, `ci_status = NOT_DERIVED_SIGN_FLIP_PERMUTATION_CI_UNAVAILABLE`), with the benchmark contract recorded in summary/checkpoints; other methods retain finite CIs. WP12 audit separates (i) 8-gate status-vector ties (binary PASS/non-PASS: 8 unique vectors, 5 duplicated, 114 identical pairs; ternary: 10 unique, 5 duplicated, 105 identical pairs) from (ii) raw RNA count-matrix exact integer-column deduplication documented frozen WP11 evidence only for `GSE86978` vs `GSE51827` (20/77 columns; 6 audit entries spanning 10 accessions, 5 overlapping the 31 WP12 accessions; pairwise raw-matrix dedup not audited across all 31 accessions, `audited_all_31=False`).
- **`RC-V2-10`** — prior Tier 2.2 figure/report/verifier/anti-tautology/closure artifacts recorded and preserved as historical provenance.

### Tier 2.3 surgical repairs (`RC-V2-11`..`RC-V2-13`)

- **C5 Aitchison/ILR balance (`RC-V2-11`)** — Implemented a scale-invariant subcompositional ILR balance on the 40-gene panel closure: CP10K relative frequencies per profile, fixed relative pseudocount `tau=0.5` CP10K, standardized ILR coefficient `sqrt(10*30/(10+30))` applied to the CLR contrast between the first 10 biological panel genes (`n_A=10`) and the remaining 30 internal non-diluted reference panel genes (`n_B=30`), tested via patient-level paired t-test on matched `B_cluster - B_pseudo`. Neutral baseline maximum across C4/C5/C6 is `0.090000` (all <=0.10). Under `S2 dilution_3x`, C5 remains invariant at `0.073333` <=0.10 while C4 (`1.000000`) and C6 (`0.963333`) exhibit expected denominator/full-simplex sensitivity.
- **C4 frozen WP4 estimator (`RC-V2-12`)** — Authenticated the frozen WP4 matched-pair estimator: exact-`k` summed pseudo-cluster vs intact cluster per patient; two-direction multivariate hypergeometric downsampling to `min(L_nat, L_pseudo)` with `min_keep_frac=0.25`; target post-match depth >=1000; frozen equal-weight 40-gene score `mean_g log2(CP10K_endogenous_g + 1)`; patient-level paired t-test on `S(nat) - S(pseudo)`. Neutral baselines all C4 FPR <=0.10; S2 dilution_3x FPR `1.000000` and S4 escort_20% minimum FPR `1.000000` honestly expose denominator/escort sensitivity. S3 non-UMI PCR overdispersion remains near nominal (C4 `0.050000`, C6 `0.073333`) and is reported without overstatement.
- **CSV parse trap and reporting (`RC-V2-13`)** — `literature_comparator_scorecard.csv` (`198` rows = 33 conditions x 6 methods x 300 replicates) uses `effect_level` labels `NULL_EFFECT`/`ALT_EFFECT`; plain `pd.read_csv` yields 0 missing `effect_level` values (`effect_level` NaNs = 0; labels = ['ALT_EFFECT', 'NULL_EFFECT']). All comparator reporting is per-suite and per-condition (no pooled NULL/ALT or neutral-plus-stress headline table). Reports now pull the exact 64-character WP4 SHA-256 from `baseline_hashes_post.sha256`, print the exact root-cause register row count `13`, omit stale repair-count and garbled fallback wording, include the 4-row `min_keep_frac` retention table, include the fig4/fig5 `rho` basis note, and state the exact independent red-team check total `45/45` and `SHA256SUMS.txt` entry count `129`.

### Retention-threshold aggregate table (4 `min_keep_frac` rows; aggregate over 32 source rows)

| min_keep_frac | n_pairs_total | n_kept | n_dropped | kept_fraction | mean observed median keep_frac |
|---:|---:|---:|---:|---:|---:|
| 0.10 | 45 | 45 | 0 | 1.000000 | 0.431468 |
| 0.25 | 45 | 45 | 0 | 1.000000 | 0.431468 |
| 0.50 | 45 | 22 | 23 | 0.488889 | 0.431468 |
| 0.75 | 45 | 2 | 43 | 0.044444 | 0.431468 |

## 3. Comparator scorecard — per-suite/per-condition calibration and per-suite signal recovery

All tables below are derived programmatically from `literature_comparator_scorecard.csv` (synthetic simulation-only; no biological or clinical validation claim). Neutral baselines (`S2 dilution_1x`, `S3 umi_baseline`, `S4 escort_0%`, `S5 sigma_delta_0`) and stress conditions (`S2 dilution_3x`, `S4 escort_5/10/20%`, `S5 sigma_delta>0`, `S3 pcr_duplication`, `S1` random panels) are reported separately and never pooled into a headline table.

### Per-suite/per-condition `NULL_EFFECT` false-positive rate

| Suite | Condition | C1 | C2 | C3 | C4 | C5 | C6 |
|---|---|---:|---:|---:|---:|---:|---:|
| S1_random_40gene_sublinear_beta06 | k2_beta0.6_random40 | 0.043 | 0.053 | 0.120 | 0.037 | 0.043 | 0.050 |
| S1_random_40gene_sublinear_beta06 | k4_beta0.6_random40 | 0.170 | 0.047 | 0.257 | 0.033 | 0.050 | 0.077 |
| S1_random_40gene_sublinear_beta06 | k8_beta0.6_random40 | 0.613 | 0.053 | 0.423 | 0.067 | 0.040 | 0.050 |
| S2_nonpanel_3x_denominator_dilution | dilution_1x | 0.023 | 0.043 | 0.520 | 0.050 | 0.040 | 0.040 |
| S2_nonpanel_3x_denominator_dilution | dilution_3x | 1.000 | 1.000 | 0.477 | 1.000 | 0.073 | 0.963 |
| S3_nonUMI_PCR_duplication | pcr_duplication | 0.033 | 0.027 | 0.790 | 0.050 | 0.027 | 0.073 |
| S3_nonUMI_PCR_duplication | umi_baseline | 0.023 | 0.053 | 0.533 | 0.070 | 0.047 | 0.080 |
| S4_cryptic_escort_injection | escort_CD45neg_platelet_CAF_endothelial_0pct | 0.023 | 0.057 | 0.497 | 0.057 | 0.050 | 0.040 |
| S4_cryptic_escort_injection | escort_CD45neg_platelet_CAF_endothelial_10pct | 0.460 | 1.000 | 0.450 | 0.873 | 0.060 | 0.100 |
| S4_cryptic_escort_injection | escort_CD45neg_platelet_CAF_endothelial_20pct | 0.970 | 1.000 | 0.450 | 1.000 | 0.033 | 0.143 |
| S4_cryptic_escort_injection | escort_CD45neg_platelet_CAF_endothelial_5pct | 0.130 | 1.000 | 0.443 | 0.320 | 0.043 | 0.127 |
| S4_cryptic_escort_injection | escort_CD45pos_WBC_0pct | 0.027 | 0.027 | 0.507 | 0.060 | 0.073 | 0.090 |
| S4_cryptic_escort_injection | escort_CD45pos_WBC_10pct | 0.470 | 1.000 | 0.457 | 0.823 | 0.027 | 0.040 |
| S4_cryptic_escort_injection | escort_CD45pos_WBC_20pct | 0.993 | 1.000 | 0.473 | 1.000 | 0.040 | 0.077 |
| S4_cryptic_escort_injection | escort_CD45pos_WBC_5pct | 0.130 | 1.000 | 0.537 | 0.307 | 0.040 | 0.087 |
| S5_gene_specific_dissociation_sigma | sigma_delta_0 | 0.033 | 0.040 | 0.513 | 0.057 | 0.063 | 0.050 |
| S5_gene_specific_dissociation_sigma | sigma_delta_0.2 | 0.480 | 0.813 | 0.527 | 0.637 | 0.810 | 0.767 |
| S5_gene_specific_dissociation_sigma | sigma_delta_0.5 | 0.770 | 0.940 | 0.793 | 0.843 | 0.910 | 1.000 |

Neutral baseline maximum FPR across C4/C5/C6 = `0.090000` across `15` neutral rows (all <=0.10). S2 dilution_3x: C5 `0.073333` (<=0.10 invariant) vs C4 `1.000000` and C6 `0.963333`. S4 escort_20% C4 minimum FPR = `1.000000`. S3 pcr_duplication values reported transparently above.

### Per-suite `ALT_EFFECT` true-positive rate

| Suite | C1 | C2 | C3 | C4 | C5 | C6 |
|---|---:|---:|---:|---:|---:|---:|
| S1_random_40gene_sublinear_beta06 | 0.106 | 0.732 | 0.691 | 0.736 | 0.993 | 0.579 |
| S2_nonpanel_3x_denominator_dilution | 0.748 | 0.953 | 0.887 | 0.918 | 1.000 | 0.950 |
| S3_nonUMI_PCR_duplication | 0.348 | 0.505 | 0.910 | 0.605 | 1.000 | 0.528 |
| S4_cryptic_escort_injection | 0.284 | 0.890 | 0.869 | 0.529 | 1.000 | 0.750 |

## 4. Work-package verification ledger

| WP | Ledger status | Independent verification | Checks |
|---|---|---|---|
| WP-V2-0 | DONE | PASS | 15/15 |
| WP-V2-1 | DONE | PASS | 14/14 |
| WP-V2-2 | DONE | PASS | 22/22 |
| WP-V2-3 | DONE | PASS | 24/24 |
| WP-V2-4 | DONE | PASS | 18/18 |
| WP-V2-5 | BLOCKED_EXTERNAL | PASS | 10/10 |
| WP-V2-6 | DONE | PASS | 13/13 |
| WP-V2-7 | DONE | PASS | 6/6 |
| WP-V2-8 | DONE | PASS | 10/10 |
| WP-V2-9 | DONE | PASS | 8/8 |

Total independent verifier checks from preserved verification snapshots: 140/140 PASS across WP-V2-0..WP-V2-9. WP-V2-5 remains `BLOCKED_EXTERNAL` (verifier PASS on blocker proof/self-test, not calibration completion). The v2.3 closure is driven by the updated independent red-team in `celluquence_v2_redteam.py`; total red-team checks `45/45`.

Selected WP results:

- WP-V2-1: hardened engine unit tests 8/8; WP4 parity PASS; Python fallback only (no Rust toolchain).
- WP-V2-2: 36,450-row phase grid, 6,075-row design frontier, 384 legacy scenarios, 980-row benchmark.
- WP-V2-3: legacy synthetic solver ablation scorecard 120 rows preserved; v2.3 literature comparator 198 rows / 33 conditions / 300 replicas; k* recovery 6 rows / 500 reps; labels `NULL_EFFECT`/`ALT_EFFECT`.
- WP-V2-4: 45-pair GSE111065 reconciliation, Tumor-Only Simplex exploratory diagnostics, median K_eff 12.951363, K_eff_norm_by_N 0.569513, rho_perp 0.991779, r_emerg 0.650773; leave-k-out valid Delta_E_cal 42/45 (3 insufficient single pool); Kish P_eff 2.198697 (sum m_p^2 = 921); max certified gap 4.776e-11; 32-row retention sweep.
- WP-V2-5: physical pool calibrator synthetic self-test 8/8; local scan of 6453 files proves no eligible real non-CTC physical k-cell pool dataset; B-01 `PROVEN_EXTERNAL_REQUIRED`.
- WP-V2-6: 248 gate rows / 31 datasets; all cohorts Phase I; E1–E7 PASS & E8 FAIL cohorts = 0; duplicate/raw-matrix scope as above; EV-02 HTTP 500, 10 partials, panel annotation `NOT_RECORDED` preserved.
- WP-V2-7: 5 figure pairs (SVG + 300-dpi PNG; 10 files); contract `WP-V2-7-FIGURES-v2.3`; only fig4 regenerated; fig1/2/3/5 preserved byte-identically; synthetic fig4 C6 `rho_perp` uses legacy `rho_basis="modules"` while GSE111065 fig5 uses the curated 20-gene `U_dissoc` basis.
- WP-V2-8: programmatic v2.3 synthesis, closure status, reproducibility manifest, executive handoff and this detailed report.
- WP-V2-9: independent red-team anti-tautology checks for v2.3 repairs, frozen baseline zero diff, SHA256SUMS closure; total checks `45/45`; closure token `CLOSED_LOOP_TIER2_3_LOCKED_COMPLETE`.

## 5. External blockers and preserved frozen state

| ID | Status | Preserved evidence |
|---|---|---|
| B-01 | PROVEN_EXTERNAL_REQUIRED | No local real non-CTC physical k-cell pool dataset; WP-V2-5 remains `BLOCKED_EXTERNAL`; external dataset/experiment required. |
| B-02 | PRESERVED | EV-02 remains HTTP 500 (`500`); local 150-byte error JSON hash verified; never described as retrieved full text. |
| B-03 | PRESERVED | 40-gene panel annotation release `NOT_RECORDED`; symbols only; not fabricated. |

WP12 post-D-10 frozen state preserved: 10 register rows (`D-01`..`D-10`), 17-entry manifest, audit checks `720/720`, phrase `"Live response bodies were not archived"`, EV-02 HTTP `500`, 10 partial verifications (`10 partial`). No frozen baseline (`161` entries, including WP4 SHA-256 `6bd0e95655b3401f3367fefe75c9fdd6b643c3428bc3c9feaee45f5fb53d7418`) was modified; baseline post-hash manifest has 0 diff.

## 6. Figures, manifests, and reproducibility

- Figures: `figures/fig1_identifiability_phase_diagram.{png,svg}`, `figures/fig2_design_frontier.{png,svg}`, `figures/fig3_small_p_inference.{png,svg}`, `figures/fig4_comparator_scorecard.{png,svg}`, `figures/fig5_exploratory_diagnostics.{png,svg}` (PNG parsed at 300 dpi; contract `WP-V2-7-FIGURES-v2.3`). v2.3 regenerated only `fig4_comparator_scorecard.{png,svg}`; fig1/2/3/5 preserved. Synthetic fig4 C6 `rho_perp` uses legacy `rho_basis="modules"`; GSE111065 fig5 diagnostics use the curated 20-gene `U_dissoc` basis.
- Reports: `report/TIER2_FINAL_SYNTHESIS.md`, `report/TIER2_CLOSURE_STATUS.json`, `report/TIER2_REPRODUCIBILITY.md`, `report/EXECUTIVE_HANDOFF_V2.md`, `HARDENED_V2_3_DETAILED_REPORT.md`.
- Manifests: `baseline_hashes_pre.sha256` and `baseline_hashes_post.sha256` (161 entries each, zero diff); `SHA256SUMS.txt` (129 entries) covers scripts and hardened results excluding mutable `state/` and itself; `state/verifications/WP-V2-0.json`..`WP-V2-9.json` preserved; `state/root_cause_register.jsonl` 13 rows.
- Environment: `RAYON_NUM_THREADS=4 OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4 NUMEXPR_NUM_THREADS=4`; all heavy steps run in deterministic `python_fallback` mode; no commit/push/tag/reset/clean/rebase.

## 7. Limitations

- No biological or clinical validation claim: all simulations are synthetic; GSE111065 diagnostics are exploratory only.
- GSE111065 has no purified non-malignant escort reference profiles on disk: Tumor-Only Simplex Mode with zero escort columns; no single CTC escort proxy.
- Xenograft-model lineages are analyzed as xenograft models only, never relabelled as human.
- `rho_perp` is orthogonal to the curated 20-gene `U_dissoc` subspace; it is not a biological cluster-count or cluster-vs-single contrast.
- Raw `K_eff` is collinear with single-CTC pool size N; `K_eff_norm_by_N` is reported and unconstrained simplex entropy does not identify a biological cluster count.
- `exact_sign_flip` has no derived permutation CI (`NaN` / `NOT_DERIVED`); only calibrated permutation p-values are used.
- The 14,580 vs 6,075 non-P configuration discrepancy is resolved arithmetically (product of listed axes = 6,075); no rows fabricated.
- Pairwise raw count-matrix deduplication was audited only for GSE86978 vs GSE51827 via frozen WP11 evidence; not audited across all 31 WP12 accessions.
- The small-P and literature comparator benchmarks are simulation-only; comparator ranking is not a biological claim.
- C4/C6 denominator/escort sensitivity under S2 dilution_3x and S4 escort_20% is reported honestly; C5 remains invariant under S2 dilution_3x; S3 PCR remaining near nominal is reported transparently rather than overstated.
- External B-01/B-02/B-03 remain blocked/preserved; no fabricated external data were introduced.

## 8. Final closure declaration

All 13 root-cause register entries (`RC-V2-01`..`RC-V2-13`) are repaired and independently verified; anti-tautology checks for Tier 2.3 are present in `celluquence_v2_redteam.py`; independent red-team total `45/45`; frozen baseline zero diff; `SHA256SUMS.txt` 129 entries; closure token emitted: `CLOSED_LOOP_TIER2_3_LOCKED_COMPLETE`.
