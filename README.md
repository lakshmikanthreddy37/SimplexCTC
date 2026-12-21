# SimplexCTC

**Convex-hull simplex modeling and identifiability phase boundaries for CTC-cluster transcriptomics**

SimplexCTC is a reproducible computational framework for modeling CTC-cluster
transcriptomes as mixtures of single-cell vertices on the probability simplex.
It combines a certified Poisson–KL simplex projection, an analytic
identifiability phase diagram, a small-P inference benchmark, a six-method
comparator scorecard, and exploratory CTC-cluster diagnostics.

> **Scientific scope.** All results in this repository are mathematical,
> computational, or exploratory. Biological and clinical validation are **not**
> demonstrated. The exploratory `GSE111065` analysis is development data with
> mixed human and xenograft-model pairs; it is **not** independent confirmatory
> validation, and xenograft-model pairs are never relabeled as human. No single
> CTC is used as an escort or stromal proxy. Physical k-cell pool calibration
> remains blocked pending external non-CTC physical-pool data.

---

## 1. What is implemented

### Theorems

- **Theorem 1 — Non-interacting aggregation invariance.** For an intact cluster
  combining $k \ge 2$ non-interacting single CTCs with compositions
  $p_1, \dots, p_k \in \Delta^{G-1}$, arbitrary positive RNA masses $m_j > 0$,
  and any global capture efficiency $c(k) > 0$ (including sublinear capture
  $c(k) = k^\beta$), the expected normalized cluster composition lies strictly
  inside $\operatorname{Conv}(p_1, \dots, p_k)$, yielding zero population
  simplex exteriority regardless of unknown $k$ or unequal cell depths.
- **Theorem 2 — Sharp gene-specific dissociation bias bound.** Under a
  multiplicative gene-specific handling tilt $\exp(\delta_g)$ shifting each
  single-cell vertex $p_j$ to $q_j$ ($q_{gj} = p_{gj}\exp(\delta_g)/Z_j(\delta)$,
  $Z_j(\delta) = \sum_h p_{hj}\exp(\delta_h)$), the tilted cluster profile
  $q_{\mathrm{agg}}$ stays inside $\operatorname{Conv}(q_1,\dots,q_N)$. True
  simplex exteriority is therefore bounded above by the exact
  cumulant-generating identity
  $\mathcal{E}(p_{\mathrm{agg}}; \operatorname{Conv}(q_1,\dots,q_N)) \le B_{\mathrm{dissoc}}(p_{\mathrm{agg}}, \delta) = \ln Z_{\mathrm{agg}}(\delta) - \mathbb{E}_{p_{\mathrm{agg}}}[\delta] = \tfrac{1}{2}\operatorname{Var}_p(\delta) + \mathcal{O}(\|\delta\|_\infty^3)$.
  Writing the tilted weights as $\tilde{w}_j = w_j Z_j(\delta) / Z_{\mathrm{agg}}(\delta)$, the KKT gradient coordinate at $q_{\mathrm{agg}}$ is $g_j(\tilde{w}) = \frac{Z_{\mathrm{agg}}(\delta)}{Z_j(\delta)} \sum_{g:\, p_{\mathrm{agg},g} > 0} p_{gj}$. Exact equality holds if and only if $g_j(\tilde{w}) = 1$ for every active cluster cell ($w_j > 0$, forcing all cluster cells to share one partition function $Z_j(\delta) = Z_{\mathrm{agg}}(\delta)$; shared composition is a special case, as in unit test `U5`) and $g_j(\tilde{w}) \le 1$ for every other vertex ($w_j = 0$, which reduces to $Z_j(\delta) \ge Z_{\mathrm{agg}}(\delta)$ when supports match $\operatorname{supp}(p_{\mathrm{agg}})$, as after Dirichlet smoothing). Because $\mathcal{E} \le B_{\mathrm{dissoc}}$ holds unconditionally, the Phase I boundary is a conservative safety guarantee for Phase III identifiability. Uniform global scaling
  ($\delta_g \equiv c$) yields zero bias identically.

### Propositions

- **Proposition 1 — Certified global optimality gap.** On zero-safe
  Dirichlet-smoothed simplex vertices (non-negative columns summing to 1),
  monotone multiplicative EM updates with active-set/Newton refinement
  certify the exact global suboptimality gap
  $0 \le \mathcal{F}(\theta) - \mathcal{F}(\theta^*) \le \max_j g_j(\theta) - 1 \le 10^{-8}$
  across all released benchmarks and exploratory runs.
- **Proposition 2 — Jensen concavity and exact ceiling of scalar log-CP10K (`C4`).**
  For the 40-gene reference baseline
  $S(x) = \tfrac{1}{40}\sum_{g=1}^{40} \log_2(1 + \mathrm{CP10K}_g(x))$,
  concavity imposes the exact ceiling $S(x) \le \log_2(251) \approx 7.9715$
  and causes $S(x)$ to rise monotonically when fixed panel RNA mass spreads
  across more detected genes.
- **Proposition 3 — Subcompositional invariance of CP10K Aitchison ILR (`C5`).**
  Computing an isometric log-ratio balance on CP10K-normalized counts with
  relative pseudocount $\tau = 0.5$ CP10K cancels common non-panel dilution
  factors identically (`S2` FPR `0.073` vs. `C6` `0.963`), enabling the
  coupled `C5 + C6` diagnostic matrix separating denominator dilution from
  cryptic escort RNA (`S4`) and gene-specific dissociation stress (`S5`).

### Certified Poisson–KL simplex projection

`project_poisson_kl` minimizes `D(y/L || A theta)` over the probability simplex
and returns the composition, exteriority, certified KKT gap, and iteration
count. Unit test `U2` checks the gap on repeated random projections.

### Identifiability phase diagram

The analytic grid spans `36,450` cells over `P`, biological effect, dissociation
stress, mixing proportion, cluster size, sublinear depth exponent, single-cell
count, and patient skewness (`gamma_1`). Phase counts are `9,720` bias-wall, `13,396`
statistical/attrition-wall, and `13,334` identifiable cells. The design frontier
collapses `P` out to `6,075` unique non-`P` configurations.

### Coupled C5 + C6 diagnostic protocol

- **C5 — scale-invariant subcompositional ILR balance.** CP10K panel closure,
  fixed relative pseudocount `tau = 0.5` CP10K, standardized ILR coefficient
  `sqrt(10·30/(10+30))`, first 10 biological panel genes versus the remaining
  30 internal reference genes, patient-level paired test.
- **C6 — full-simplex residual diagnostic.** Tripartite decomposition of the
  same matched pairs, retaining the full-simplex geometry.
- **C4 — frozen 40-gene scalar comparator.** Exact-`k` summed pseudo-cluster
  versus intact cluster, two-direction hypergeometric downsampling, equal-weight
  `log2(1 + CP10K)` score, patient-level paired test.

In the released synthetic comparator (`300` replicates/condition), the neutral
baseline maximum false-positive rate across C4/C5/C6 is `0.090` (all `<= 0.10`).
Under 3× non-panel denominator dilution, C5 remains calibrated at `0.073`,
whereas C4 is `1.000` and C6 is `0.963`. Use C5 as the scale-invariant anchor,
C6 for full-simplex response, and C4 for the frozen scalar comparator; always
report per suite and per condition, never pooled across neutral and stress
conditions.

### MI-CTC-Cluster reporting checklist

This release checklist is intended to make CTC-cluster transcriptomic studies
auditable. It is not an official community standard.

1. State the patient-level unit and the number of independent patients `P`;
   do not treat cells or clusters as independent replicates.
2. Report cluster size `k`, pool composition, and whether clusters were
   physically captured or computationally summed.
3. Report library size, endogenous fraction, normalization, and any
   downsampling; include post-matching depth.
4. Report strictly neutral controls and stress tests separately from the
   primary contrast.
5. Report escort/stromal reference profiles and purity; never substitute a
   single CTC for an escort profile.
6. Report C5 and C6 together, with C4 as the frozen scalar comparator.
7. Distinguish human and xenograft-model lineages explicitly.
8. State whether the analysis is exploratory, computational, or
   confirmatory; do not upgrade exploratory data into validation.
9. Preserve exact provenance: code version, seeds, environment, checksums, and
   external-blocker status.
10. Report all limitations, including unavailable external calibration data and
    any failed evidence retrievals.

---

## 2. Manuscript-to-repository map

### Figures 2–6

| Manuscript figure | Content | File(s) |
|---|---|---|
| Figure 2 | Identifiability phase diagram | `results/figures/fig1_identifiability_phase_diagram.png`, `.svg` |
| Figure 3 | Design frontier / minimum feasible patient count | `results/figures/fig2_design_frontier.png`, `.svg` |
| Figure 4 | Six-method comparator scorecard | `results/figures/fig4_comparator_scorecard.png`, `.svg` |
| Figure 5 | Small-P inference benchmark | `results/figures/fig3_small_p_inference.png`, `.svg` |
| Figure 6 | Exploratory CTC-cluster diagnostics | `results/figures/fig5_exploratory_diagnostics.png`, `.svg` |

All PNGs are 300 dpi; SVG sources are included. Manuscript **Figure 1**
is a conceptual schematic submitted separately with the manuscript and is
not part of this repository.

### Tables 1–6

| Manuscript table | Content | File(s) |
|---|---|---|
| Table 1 | Phase-grid axes, phase counts, and analytic formulas | `results/tables/phase_diagram_grid.csv`; `results/tables/wp_v2_2_methods.json` |
| Table 2 | Design frontier and minimum feasible `p_min` | `results/tables/design_frontier_pmin.csv` |
| Table 3 | Small-P inference benchmark (980 rows) | `results/tables/sim_inference_methods_benchmark.csv`; `results/tables/sim_inference_methods_benchmark_summary.json` |
| Table 4 | Six-method comparator scorecard (198 rows) | `results/tables/literature_comparator_scorecard.csv`; `results/tables/literature_comparator_summary.json` |
| Table 5 | `k*` recovery benchmark (6 rows) | `results/tables/kstar_recovery_benchmark.csv`; `results/tables/kstar_recovery_summary.json` |
| Table 6 | 31-cohort provenance audit and exploratory `GSE111065` diagnostics | `results/audits/wp12_validation_matrix_audit.json`; `results/audits/cohort_phi_mapping.csv`; `results/tables/diagnostics/gse111065_45pair_reconciliation.csv`; `results/tables/diagnostics/gse111065_45pair_summary.json` |

Additional diagnostics: `results/tables/diagnostics/` (retention sweep, module
decomposition, Kish effective sample size, technical-mode audit).

---

## 3. Three-command reviewer quickstart

```bash
pip install -r requirements.txt
make verify
make reproduce
```

- `make verify` runs the fast reviewer test (`< 30 s` on Apple M2): U1–U8,
  CSV schema, row counts, figure presence, checksum coverage, leak scan, and
  provenance.
- `make reproduce` re-derives the published invariants from the included
  artifacts and writes `results/reproduced/reproduction_report.json`.
- `make smoke` runs the faster subset.

Optional isolated environment:

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
make verify
```

Thread caps used for the original 4-thread runs:

```bash
export RAYON_NUM_THREADS=4 OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4 NUMEXPR_NUM_THREADS=4
```

---

## 4. Obtaining public GSE111065 data

Raw GEO matrices are intentionally **not** bundled in this release. Reviewers
who wish to inspect or re-run exploratory real-data diagnostics can obtain the
public series directly from NCBI GEO:

**GSE111065:** <https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE111065>

Suggested steps:

1. Open the GEO accession page and download the series matrix and supplementary
   raw-count archive.
2. Verify the accession, sample metadata, and the human versus xenograft-model
   lineage labels before analysis.
3. Place downloaded files under `data/external_cohorts/GSE111065_raw/` (this
   directory is ignored by git).
4. Use the published `results/tables/diagnostics/gse111065_45pair_reconciliation.csv`
   and `gse111065_45pair_summary.json` as the frozen exploratory reference.
   Rebuilding the derived count matrix requires the original preprocessing
   pipeline; the release does not fabricate or bundle a replacement.

The exploratory `GSE111065` results are not confirmatory and must not be
presented as independent biological validation.

---

## 5. What is not claimed

- No biological or clinical validation is demonstrated.
- No diagnostic, prognostic, or therapeutic utility is claimed.
- No fabricated accessions, sample IDs, cluster sizes, annotations, references,
  or URLs were introduced.
- `GSE111065` is mixed human/xenograft development data; xenograft-model pairs
  are never treated as human.
- No single CTC is used as an escort or stromal proxy.
- Physical k-cell pool calibration is blocked pending external non-CTC
  physical-pool data (`B-01`).
- The `EV-02` source endpoint returned HTTP `500`; no live response body was
  archived (`B-02`).
- The 40-gene panel annotation release is `NOT_RECORDED`; symbols only (`B-03`).

See `REPRODUCIBILITY.md` and `results/audits/PROVENANCE.json` for exact
provenance and blocker details.

---

## 6. Repository layout

```text
SimplexCTC/
├── README.md
├── REPRODUCIBILITY.md
├── CITATION.cff
├── LICENSE
├── requirements.txt
├── .gitignore
├── Makefile
├── data/README.md
├── src/simplexctc/          # framework code (path-portable)
├── results/
│   ├── tables/              # CSV/JSON tables and diagnostics
│   ├── figures/             # 5 PNG + 5 SVG figure pairs
│   └── audits/              # red-team, provenance, parity, blockers
├── tests/test_reviewer_repro.py
└── SHA256SUMS.txt
```

## 7. Citation and license

Citation metadata is in `CITATION.cff`. The code and documentation are released
under the MIT License; see `LICENSE`.

**Authors:** M. Lakshmi Kanth Reddy and Viswanath Buddolla
