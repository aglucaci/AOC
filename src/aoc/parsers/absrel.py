"""aBSREL branch-level table."""

from __future__ import annotations

import pandas as pd

from ..stats import LEGACY_ALPHA
from .common import is_skipped


def _omega_keys(vals: dict) -> list[str]:
    return [k for k in vals.keys() if isinstance(k, str) and k.startswith("omega")]


def absrel_table(data: dict, sample: str, part) -> pd.DataFrame:
    """One row per branch from ``branch attributes['0']``."""
    if is_skipped(data):
        return pd.DataFrame([{
            "Sample": sample,
            "Partition": int(part),
            "Branch": None,
            "Corrected P-value": None,
            "Raw P-value": None,
            "Rate classes": None,
            "omega_max": None,
            "significant_branch_0.10": None,
            "status": "skipped",
        }])

    rows = []
    for branch, vals in data.get("branch attributes", {}).get("0", {}).items():
        if not isinstance(vals, dict):
            continue

        cp = vals.get("Corrected P-value", None)
        try:
            cp_num = float(cp)
        except (TypeError, ValueError):
            cp_num = None

        omega_vals = [v for k, v in vals.items()
                      if isinstance(k, str) and k.startswith("omega") and isinstance(v, (int, float))]

        rows.append({
            "Sample": sample,
            "Partition": int(part),
            "Branch": branch,
            "Corrected P-value": cp,
            "Raw P-value": vals.get("P-value", None),
            "Rate classes": len(_omega_keys(vals)),
            "omega_max": max(omega_vals) if omega_vals else None,
            # Legacy behaviour: a missing corrected p-value counts as not significant.
            "significant_branch_0.10": int(cp_num <= LEGACY_ALPHA) if cp_num is not None else 0,
            "status": "ok",
        })
    return pd.DataFrame(rows)


def absrel_significant_branch_count(data: dict) -> int:
    """Branches with corrected p <= 0.10 (missing/unparseable p treated as 1.0)."""
    sig = 0
    for _, vals in data.get("branch attributes", {}).get("0", {}).items():
        if not isinstance(vals, dict):
            continue
        cp = vals.get("Corrected P-value", 1.0)
        try:
            cp = float(cp)
        except (TypeError, ValueError):
            cp = 1.0
        if cp <= LEGACY_ALPHA:
            sig += 1
    return sig
