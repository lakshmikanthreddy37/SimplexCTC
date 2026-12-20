"""SimplexCTC — reviewer-facing reproducible release package.

The package contains the computational framework used for the convex-hull
simplex modeling, certified Poisson–KL projection, identifiability phase
diagram, small-P inference benchmark, comparator scorecard, and exploratory
CTC-cluster diagnostics.

All results are mathematical/computational or exploratory. No biological or
clinical validation is claimed.
"""

__version__ = "1.0.0"
__author__ = "M. Lakshmi Kanth Reddy"

from .paths import AUDITS_DIR, DATA_DIR, FIGURES_DIR, REPO_ROOT, TABLES_DIR  # noqa: F401
