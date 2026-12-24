"""Site-level tables for FEL and MEME."""

from __future__ import annotations

import pandas as pd

from ..stats import LEGACY_ALPHA, safe_fdrcorrection
from .common import hyphy_headers, hyphy_mle_content


def _site_table(data: dict) -> pd.DataFrame:
    df = pd.DataFrame(hyphy_mle_content(data), columns=hyphy_headers(data), dtype=float)
    df.index += 1
    df["CodonSite"] = df.index  # partition-local, 1-based codon index
    df["adjusted_p-value"] = safe_fdrcorrection(df["p-value"].tolist(), alpha=LEGACY_ALPHA)
    return df


def fel_site_table(data: dict) -> pd.DataFrame:
    """FEL MLE table plus ``CodonSite`` and within-partition BH ``adjusted_p-value``."""
    return _site_table(data)


def meme_site_table(data: dict) -> pd.DataFrame:
    """MEME MLE table plus ``CodonSite`` and within-partition BH ``adjusted_p-value``."""
    return _site_table(data)
