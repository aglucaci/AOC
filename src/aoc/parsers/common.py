"""Shared accessors for HyPhy JSON output."""

from __future__ import annotations


def hyphy_headers(data: dict) -> list[str]:
    """Column names of the first-partition ``MLE`` table."""
    return [x[0] for x in data["MLE"]["headers"]]


def hyphy_mle_content(data: dict) -> list:
    """Rows of the first-partition ``MLE`` table (AOC runs one partition per file)."""
    return data["MLE"]["content"]["0"]


def is_skipped(data: dict) -> bool:
    """True for AOC placeholder JSON written when a method was not applicable."""
    return bool(data.get("skipped"))
