"""aBSREL branch-level table."""

from __future__ import annotations

import pandas as pd

from ..stats import LEGACY_ALPHA
from .common import is_skipped


def _omega_keys(vals: dict) -> list[str]:
    return [k for k in vals.keys() if isinstance(k, str) and k.startswith("omega")]


def _num(x) -> float | None:
    if isinstance(x, bool):
        return None
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


# HyPhy 2.5 writes "Uncorrected P-value", "Rate classes" and "Rate Distributions"
# ([[omega, weight], ...]) per branch. Older AOC read "P-value" and counted
# "omega*" keys, which HyPhy 2.5 does not write; those are kept as fallbacks.

def absrel_raw_p(vals: dict):
    """Uncorrected per-branch p-value, as written by HyPhy."""
    return vals.get("Uncorrected P-value", vals.get("P-value"))


def absrel_rate_classes(vals: dict) -> int | None:
    """Number of omega rate classes selected for the branch."""
    rc = vals.get("Rate classes")
    if rc is not None:
        return int(rc)
    dist = vals.get("Rate Distributions")
    if isinstance(dist, list):
        return len(dist)
    return len(_omega_keys(vals))


def absrel_omega_max(vals: dict) -> float | None:
    """Largest omega among the branch's rate classes."""
    dist = vals.get("Rate Distributions")
    omegas: list[float] = []
    if isinstance(dist, list):
        for item in dist:
            if isinstance(item, (list, tuple)) and item:
                v = _num(item[0])
                if v is not None:
                    omegas.append(v)
    if not omegas:
        omegas = [v for k, v in vals.items()
                  if isinstance(k, str) and k.startswith("omega") and isinstance(v, (int, float))]
    return max(omegas) if omegas else None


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


        rows.append({
            "Sample": sample,
            "Partition": int(part),
            "Branch": branch,
            "Corrected P-value": cp,
            "Raw P-value": absrel_raw_p(vals),
            "Rate classes": absrel_rate_classes(vals),
            "omega_max": absrel_omega_max(vals),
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
