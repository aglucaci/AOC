"""Small, dependency-free helpers shared across AOC modules."""

from __future__ import annotations

import json
import math
import os
from collections.abc import Mapping
from pathlib import Path
from typing import Any

import pandas as pd


def coerce_bool(value: Any) -> bool:
    if isinstance(value, bool):
        return value
    if value is None:
        return False
    return str(value).strip().lower() in {"1", "true", "yes", "y", "on"}


def coerce_int(value: Any) -> int | None:
    try:
        return int(str(value).strip())
    except (TypeError, ValueError, AttributeError):
        return None


def is_missing(x: Any) -> bool:
    """True for None, NaN, empty strings and the literal string 'nan'."""
    if x is None:
        return True
    if isinstance(x, float) and math.isnan(x):
        return True
    s = str(x).strip()
    return (s == "") or (s.lower() == "nan")


def read_json(path: str | os.PathLike) -> dict:
    with open(path, "r") as fh:
        return json.load(fh)


def write_csv(df: pd.DataFrame, path: str | os.PathLike) -> None:
    """Write ``df`` without the index, creating the parent directory."""
    os.makedirs(os.path.dirname(str(path)), exist_ok=True)
    df.to_csv(path, index=False)


def write_text(path: str | os.PathLike, text: str) -> None:
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as fh:
        fh.write(text)


def log_file(log: Any) -> str:
    """Return the first log path from a Snakemake ``log`` object or a string."""
    if isinstance(log, (str, os.PathLike)):
        return str(log)
    return str(log[0])


def environ_int(environ: Mapping[str, str], key: str) -> int | None:
    return coerce_int(environ.get(key))
