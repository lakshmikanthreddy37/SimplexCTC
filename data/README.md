# Data directory

Raw and derived external data are **not** bundled in this release.

This directory is where reviewers may place external data that is ignored by
git:

```text
data/
└── external_cohorts/
    └── GSE111065_raw/        # NCBI GEO GSE111065 downloads (git-ignored)
        └── derived/          # optional derived count matrices (git-ignored)
```

## GSE111065

Public series page:

<https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE111065>

Download the series matrix and supplementary raw-count archive, confirm the
human versus xenograft-model lineage labels, and place the files under
`data/external_cohorts/GSE111065_raw/`.

The frozen exploratory reference outputs are:

- `results/tables/diagnostics/gse111065_45pair_reconciliation.csv`
- `results/tables/diagnostics/gse111065_45pair_summary.json`

Rebuilding the derived count matrix requires the original preprocessing
pipeline; this release does not fabricate or bundle a replacement.

The exploratory `GSE111065` results are not confirmatory and must not be
presented as independent biological validation.
