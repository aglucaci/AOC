"""Merging per-partition tables and building the selection overview."""

from __future__ import annotations

import os
import re
import sys
from pathlib import Path

import pandas as pd

from .parsers.absrel import absrel_significant_branch_count
from .parsers.cfel import cfel_significant_site_count
from .parsers.common import is_skipped
from .parsers.relax import K_KEY
from .stats import LEGACY_ALPHA
from .utils import read_json

OVERVIEW_COLUMNS = ["sample", "partition", "method", "metric", "value"]


def merge_site_tables(files, sample: str, suffix: str) -> pd.DataFrame:
    """Concatenate per-partition FEL/MEME CSVs, prefixing Sample and Partition.

    ``suffix`` is the filename tail removed before reading ``partN``
    (e.g. ``.AOC.FEL_Results.csv``). Adjusted p-values remain
    partition-scoped; they are NOT re-corrected across the gene.
    """
    all_dfs = []
    for file in files:
        df = pd.read_csv(file)
        base = os.path.basename(file).replace(suffix, "")
        part_match = re.search(r"part(\d+)", base)
        part = int(part_match.group(1)) if part_match else None
        df.insert(0, "Partition", part)
        df.insert(0, "Sample", sample)
        all_dfs.append(df)
    if not all_dfs:
        return pd.DataFrame(columns=["Sample", "Partition"])
    return pd.concat(all_dfs, ignore_index=True)


def concat_tables(files) -> pd.DataFrame:
    dfs = [pd.read_csv(f) for f in files]
    return pd.concat(dfs, ignore_index=True) if dfs else pd.DataFrame()


def _site_rows(df: pd.DataFrame, sample: str, method: str) -> list[dict]:
    metric = "significant_sites_FDR_0.10"
    if "adjusted_p-value" in df.columns and "Partition" in df.columns:
        df = df.copy()
        df["adjusted_p-value"] = pd.to_numeric(df["adjusted_p-value"], errors="coerce")
        return [
            {"sample": sample, "partition": part, "method": method, "metric": metric,
             "value": int((subdf["adjusted_p-value"] <= LEGACY_ALPHA).sum())}
            for part, subdf in df.groupby("Partition")
        ]
    return [{"sample": sample, "partition": "all", "method": method, "metric": metric, "value": 0}]


def selection_overview(sample: str, fel_csv: str, meme_csv: str, json_paths) -> pd.DataFrame:
    """Long-format summary: one metric per (partition, method)."""
    rows: list[dict] = []

    fel = pd.read_csv(fel_csv) if os.path.exists(fel_csv) else pd.DataFrame()
    meme = pd.read_csv(meme_csv) if os.path.exists(meme_csv) else pd.DataFrame()
    if not fel.empty:
        rows.extend(_site_rows(fel, sample, "FEL"))
    if not meme.empty:
        rows.extend(_site_rows(meme, sample, "MEME"))

    for path in json_paths:
        test = Path(path).stem
        data = read_json(path)
        part_match = re.search(r"/part(\d+)/", str(path))
        partition = int(part_match.group(1)) if part_match else None

        def row(metric, value):
            return {"sample": sample, "partition": partition, "method": test,
                    "metric": metric, "value": value}

        if is_skipped(data):
            rows.append(row("status", "skipped"))
            continue

        if test == "BUSTEDS-MH":
            rows.append(row("gene_wide_pvalue", data.get("test results", {}).get("p-value", None)))
        elif test == "RELAX":
            tr = data.get("test results", {})
            rows.append(row("k", tr.get(K_KEY, None)))
            rows.append(row("pvalue", tr.get("p-value", None)))
        elif test == "ABSREL":
            rows.append(row("significant_branches", absrel_significant_branch_count(data)))
        elif test == "CFEL":
            # A parse failure must not look like "no significant sites".
            try:
                sig = cfel_significant_site_count(data)
            except (KeyError, IndexError, TypeError, ValueError) as e:
                print(f"[WARN] CFEL parse failed for {sample} partition {partition}: {e!r}", file=sys.stderr)
                sig = None
            rows.append(row("significant_sites_p_0.10", sig))

    return pd.DataFrame(rows, columns=OVERVIEW_COLUMNS)
