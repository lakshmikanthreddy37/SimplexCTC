"""Path resolution for the standalone SimplexCTC release.

All paths are relative to the repository root, which is resolved from this
file. Optional environment variables allow reviewers to point at external raw
data or an alternate output directory without editing code:

    SIMPLEXCTC_DATA_DIR   raw/derived data root (default: <repo>/data)
    SIMPLEXCTC_OUT_DIR    output root       (default: <repo>/results/reproduced)
"""

from __future__ import annotations

import os
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
DATA_DIR = Path(os.environ.get("SIMPLEXCTC_DATA_DIR", REPO_ROOT / "data")).resolve()
OUT_DIR = Path(os.environ.get("SIMPLEXCTC_OUT_DIR", REPO_ROOT / "results" / "reproduced")).resolve()
TABLES_DIR = REPO_ROOT / "results" / "tables"
FIGURES_DIR = REPO_ROOT / "results" / "figures"
AUDITS_DIR = REPO_ROOT / "results" / "audits"


def repo_path(*parts: str) -> Path:
    """Return a path under the repository root."""
    return REPO_ROOT.joinpath(*parts)
