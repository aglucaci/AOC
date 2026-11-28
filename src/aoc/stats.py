"""Statistical helpers."""

from __future__ import annotations

from collections.abc import Iterable

from statsmodels.stats.multitest import fdrcorrection

#: Legacy significance threshold used throughout AOC tables and figures.
#: Changing it changes scientific output; see AGENTS.md.
LEGACY_ALPHA = 0.10


def safe_fdrcorrection(pvals: Iterable, alpha: float = LEGACY_ALPHA):
    """Benjamini-Hochberg adjusted p-values; empty input returns ``[]``.

    Note: callers apply this per GARD partition, so adjusted values are
    corrected within a partition, not across a whole gene.
    """
    vals = [float(x) for x in pvals]
    if len(vals) == 0:
        return []
    return fdrcorrection(vals, alpha=alpha, method="indep", is_sorted=False)[1]
