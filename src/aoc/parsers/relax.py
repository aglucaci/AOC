"""RELAX gene-level table."""

from __future__ import annotations

import pandas as pd

from .common import is_skipped

K_KEY = "relaxation or intensification parameter"


def selection_shift(k) -> str | None:
    """Classify RELAX ``k``: >1 intensified, <1 relaxed, ==1 no_change."""
    try:
        k_num = float(k)
    except (TypeError, ValueError):
        return None
    if k_num > 1:
        return "intensified"
    if k_num < 1:
        return "relaxed"
    return "no_change"


def relax_table(data: dict, sample: str, part) -> pd.DataFrame:
    if is_skipped(data):
        return pd.DataFrame([{
            "Sample": sample,
            "Partition": int(part),
            "test": "RELAX",
            "k": None,
            "p_value": None,
            "LRT": None,
            "selection_shift": None,
            "status": "skipped",
        }])

    tr = data.get("test results", {})
    k = tr.get(K_KEY, None)
    return pd.DataFrame([{
        "Sample": sample,
        "Partition": int(part),
        "test": "RELAX",
        "k": k,
        "p_value": tr.get("p-value", None),
        "LRT": tr.get("LRT", None),
        "selection_shift": selection_shift(k),
        "status": "ok",
    }])
