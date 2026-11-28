"""Contrast-FEL site-level table."""

from __future__ import annotations

import pandas as pd

from ..stats import LEGACY_ALPHA
from .common import hyphy_headers, hyphy_mle_content, is_skipped


def _p_column(columns) -> str | None:
    return next((c for c in columns if isinstance(c, str) and "p-value" in c.lower()), None)


def cfel_table(data: dict, sample: str, part) -> pd.DataFrame:
    if is_skipped(data):
        return pd.DataFrame([{
            "Sample": sample,
            "Partition": int(part),
            "CodonSite": None,
            "status": "skipped",
        }])

    df = pd.DataFrame(hyphy_mle_content(data), columns=hyphy_headers(data))
    df.index += 1
    df["CodonSite"] = df.index
    df.insert(0, "Partition", int(part))
    df.insert(0, "Sample", sample)
    df["status"] = "ok"

    pcol = _p_column(df.columns)
    if pcol is not None:
        # Raw (unadjusted) p-value threshold, as in legacy AOC.
        df["significant_site_0.10"] = (pd.to_numeric(df[pcol], errors="coerce") <= LEGACY_ALPHA).astype(int)
    else:
        df["significant_site_0.10"] = 0
    return df


def cfel_significant_site_count(data: dict) -> int:
    """Sites with raw p <= 0.10. Raises on malformed output (never returns 0 for it)."""
    headers = hyphy_headers(data)
    df = pd.DataFrame(hyphy_mle_content(data), columns=headers)
    pcol = _p_column(headers)
    if pcol is None:
        raise KeyError("no p-value column in CFEL MLE headers")
    return int((pd.to_numeric(df[pcol], errors="coerce") <= LEGACY_ALPHA).sum())
