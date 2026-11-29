"""Standardized, method-independent result tables (AOC 2.0 output contract).

The legacy per-method CSVs are kept unchanged. This module builds a second,
tidy representation from the original HyPhy JSON files:

* ``site_selection``     one row per codon site per site-level method
* ``branch_selection``   one row per branch per branch-level method
* ``gene_selection``     one row per partition per gene-level method
* ``partition_metadata`` one row per GARD partition with coordinates
* ``analysis_status``    one row per (partition, method) with an explicit status

A missing, unreadable or malformed result is never reported as "no
significant findings": it gets ``failed`` / ``invalid_output`` in
``analysis_status`` and contributes no rows to the result tables.

Coordinates: ``partition_site`` is the 1-based codon index inside a GARD
partition (as HyPhy reports it); ``alignment_site`` is the 1-based codon index
in the full analysed codon alignment (``*.RD.SA.codons.cln.fa``). See
``docs/output-schema.md``.
"""

from __future__ import annotations

import json
import math
import os
from collections.abc import Mapping
from dataclasses import dataclass
from enum import Enum
from typing import Any

import pandas as pd

from .parsers.busted_mh import count_busteds_mh_branches
from .parsers.cfel import _p_column, cfel_table
from .parsers.common import is_skipped
from .parsers.relax import K_KEY, selection_shift
from .parsers.sites import fel_site_table, meme_site_table
from .stats import LEGACY_ALPHA

SCHEMA_VERSION = "1.1"

#: HyPhy runtimes whose JSON output AOC parsers were validated against.
#: Results from any other runtime are still parsed, but flagged in
#: ``analysis_status.message`` and in reports until they are validated
#: (``aoc compare-hyphy``; see docs/output-schema.md).
TESTED_HYPHY_RUNTIMES = ("2.5.74",)

SITE_METHODS = ("FEL", "MEME", "CFEL")
BRANCH_METHODS = ("ABSREL",)
GENE_METHODS = ("BUSTEDS-MH", "RELAX")
METHODS = ("FEL", "MEME", "ABSREL", "BUSTEDS-MH", "RELAX", "CFEL")


class Status(str, Enum):
    SUCCESS = "success"                # valid output with >= 1 significant result (or no call made)
    NO_SIGNIFICANT = "no_significant"  # valid output, every tested hypothesis non-significant
    SKIPPED = "skipped"                # method not applicable (e.g. no Test branches)
    FAILED = "failed"                  # expected result file is missing
    INVALID_OUTPUT = "invalid_output"  # file exists but cannot be parsed / has no results
    PARTIAL = "partial"                # parsed, but some tested hypotheses lack a p-value


#: Significance rule per method: (column compared to LEGACY_ALPHA, multiple-testing scope).
SIGNIFICANCE = {
    "FEL": ("q_value", "partition_bh"),
    "MEME": ("q_value", "partition_bh"),
    "CFEL": ("p_value", "none"),
    "ABSREL": ("q_value", "partition_holm_hyphy"),
    "BUSTEDS-MH": (None, "none"),
    "RELAX": (None, "none"),
}

SITE_COLUMNS = [
    "sample_id", "sequence_id", "method", "method_version", "partition_id",
    "partition_site", "alignment_site", "alpha", "beta", "omega",
    "branches_under_selection", "p_value", "q_value", "correction_scope",
    "significance_basis", "threshold", "significant", "selection", "source_file",
]
BRANCH_COLUMNS = [
    "sample_id", "sequence_id", "method", "method_version", "partition_id",
    "branch_id", "branch_set", "rate_classes", "omega_max", "p_value", "q_value",
    "correction_scope", "significance_basis", "threshold", "significant", "source_file",
]
GENE_COLUMNS = [
    "sample_id", "sequence_id", "method", "method_version", "partition_id",
    "lrt", "p_value", "k", "selection_shift", "tested_branches",
    "background_branches", "source_file",
]
PARTITION_COLUMNS = [
    "sample_id", "sequence_id", "partition_id", "start_nt", "end_nt", "length_nt",
    "n_codons", "first_alignment_site", "last_alignment_site",
]
STATUS_COLUMNS = [
    "sample_id", "sequence_id", "method", "method_version", "hyphy_runtime", "partition_id", "status",
    "message", "n_tested", "n_significant", "significance_basis", "threshold",
    "correction_scope", "source_file",
]
COLUMNS = {
    "site_selection": SITE_COLUMNS,
    "branch_selection": BRANCH_COLUMNS,
    "gene_selection": GENE_COLUMNS,
    "partition_metadata": PARTITION_COLUMNS,
    "analysis_status": STATUS_COLUMNS,
}
TABLES = tuple(COLUMNS)

_PARSE_ERRORS = (KeyError, IndexError, TypeError, ValueError, AttributeError)


# --------------------------------------------------------------------------- #
# Small helpers
# --------------------------------------------------------------------------- #

def to_float(x: Any) -> float | None:
    """Float or ``None`` for missing/unparseable/NaN values (never 0)."""
    try:
        v = float(x)
    except (TypeError, ValueError):
        return None
    return None if math.isnan(v) else v


def alignment_site(partition_start0: int, partition_site: int) -> int:
    """1-based alignment codon for a 1-based partition codon.

    ``partition_start0`` is the 0-based nucleotide start of the partition in
    the analysed alignment (``start0`` in the GARD manifest). Partitions are
    codon-aligned, so it must be a multiple of 3.
    """
    if partition_start0 % 3:
        raise ValueError(f"partition start {partition_start0} is not codon-aligned")
    if partition_site < 1:
        raise ValueError(f"partition site must be 1-based, got {partition_site}")
    return partition_start0 // 3 + int(partition_site)


def method_version(data: Mapping | None) -> str | None:
    if not isinstance(data, Mapping):
        return None
    v = (data.get("analysis") or {}).get("version") if isinstance(data.get("analysis"), Mapping) else None
    return None if v is None else str(v)


def hyphy_runtime(data: Mapping | None) -> str | None:
    """HyPhy version that wrote a JSON file (top-level ``runtime``), if recorded."""
    if not isinstance(data, Mapping) or data.get("runtime") is None:
        return None
    return str(data["runtime"]).strip() or None


def runtime_warning(runtime: str | None) -> str:
    if runtime is None or runtime in TESTED_HYPHY_RUNTIMES:
        return ""
    return (f"untested HyPhy runtime {runtime} (validated: {', '.join(TESTED_HYPHY_RUNTIMES)}); "
            "check with aoc compare-hyphy")


def _join(*msgs: str) -> str:
    return "; ".join(m for m in msgs if m)


def _significant(value: float | None) -> bool | None:
    return None if value is None else value <= LEGACY_ALPHA


@dataclass
class LoadedResult:
    status: Status | None  # None => parsed JSON is available in ``data``
    data: dict | None
    message: str = ""


def load_result(path: str | os.PathLike | None) -> LoadedResult:
    """Read a HyPhy (or AOC 'skipped') JSON without ever turning errors into negatives."""
    if path is None or not os.path.exists(path):
        return LoadedResult(Status.FAILED, None, "result file missing")
    try:
        with open(path) as fh:
            data = json.load(fh)
    except (json.JSONDecodeError, UnicodeDecodeError) as e:
        return LoadedResult(Status.INVALID_OUTPUT, None, f"unreadable JSON: {e}")
    if not isinstance(data, dict):
        return LoadedResult(Status.INVALID_OUTPUT, None, "JSON root is not an object")
    if is_skipped(data):
        return LoadedResult(Status.SKIPPED, data, str(data.get("reason", "")))
    return LoadedResult(None, data)


# --------------------------------------------------------------------------- #
# Per-method parsers -> standardized rows
# --------------------------------------------------------------------------- #

def site_rows(method: str, data: dict) -> list[dict]:
    """Method-specific site values; coordinates/identity are added by the caller."""
    rows = []
    if method == "FEL":
        df = fel_site_table(data)
        for _, r in df.iterrows():
            alpha, beta = to_float(r.get("alpha")), to_float(r.get("beta"))
            q = to_float(r["adjusted_p-value"])
            sig = _significant(q)
            sel = None
            if sig and alpha is not None and beta is not None and beta != alpha:
                sel = "pervasive_positive" if beta > alpha else "pervasive_negative"
            rows.append({
                "partition_site": int(r["CodonSite"]), "alpha": alpha, "beta": beta,
                "omega": to_float(r.get("dN/dS MLE")), "branches_under_selection": None,
                "p_value": to_float(r["p-value"]), "q_value": q, "significant": sig, "selection": sel,
            })
    elif method == "MEME":
        df = meme_site_table(data)
        for _, r in df.iterrows():
            q = to_float(r["adjusted_p-value"])
            sig = _significant(q)
            rows.append({
                "partition_site": int(r["CodonSite"]), "alpha": to_float(r.get("&alpha;")),
                "beta": to_float(r.get("&beta;<sup>+</sup>")), "omega": None,
                "branches_under_selection": to_float(r.get("# branches under selection")),
                "p_value": to_float(r["p-value"]), "q_value": q, "significant": sig,
                "selection": "episodic_positive" if sig else None,
            })
    elif method == "CFEL":
        df = cfel_table(data, "", 0)
        pcol = _p_column(df.columns)
        if pcol is None:
            raise KeyError("no p-value column in CFEL MLE headers")
        for _, r in df.iterrows():
            p = to_float(r[pcol])
            sig = _significant(p)
            rows.append({
                "partition_site": int(r["CodonSite"]), "alpha": None, "beta": None, "omega": None,
                "branches_under_selection": None, "p_value": p, "q_value": None,
                "significant": sig, "selection": "branch_set_difference" if sig else None,
            })
    else:
        raise ValueError(f"not a site-level method: {method}")
    return rows


def _omega_max(vals: Mapping) -> float | None:
    dist = vals.get("Rate Distributions")
    omegas = []
    if isinstance(dist, list):
        for item in dist:
            if isinstance(item, (list, tuple)) and item:
                v = to_float(item[0])
                if v is not None:
                    omegas.append(v)
    return max(omegas) if omegas else None


def branch_rows(method: str, data: dict) -> list[dict]:
    if method != "ABSREL":
        raise ValueError(f"not a branch-level method: {method}")
    attrs = data["branch attributes"]["0"]
    tested = (data.get("tested") or {}).get("0", {}) if isinstance(data.get("tested"), Mapping) else {}
    rows = []
    for branch, vals in attrs.items():
        if not isinstance(vals, Mapping):
            continue
        raw = vals.get("Uncorrected P-value", vals.get("P-value"))
        q = to_float(vals.get("Corrected P-value"))
        bset = tested.get(branch) if isinstance(tested, Mapping) else None
        rows.append({
            "branch_id": branch,
            "branch_set": None if bset is None else str(bset).lower(),
            "rate_classes": vals.get("Rate classes"),
            "omega_max": _omega_max(vals),
            "p_value": to_float(raw),
            "q_value": q,
            "significant": _significant(q),
        })
    return rows


def gene_row(method: str, data: dict) -> dict:
    tr = data["test results"]
    if not isinstance(tr, Mapping):
        raise TypeError("'test results' is not an object")
    row = {"lrt": to_float(tr.get("LRT")), "p_value": to_float(tr.get("p-value")),
           "k": None, "selection_shift": None, "tested_branches": None, "background_branches": None}
    if method == "BUSTEDS-MH":
        row["tested_branches"], row["background_branches"] = count_busteds_mh_branches(data)
    elif method == "RELAX":
        k = tr.get(K_KEY)
        row["k"] = to_float(k)
        row["selection_shift"] = selection_shift(k)
    else:
        raise ValueError(f"not a gene-level method: {method}")
    return row


# --------------------------------------------------------------------------- #
# Assembly
# --------------------------------------------------------------------------- #

def partition_metadata(manifest: Mapping, sample: str) -> pd.DataFrame:
    rows = []
    for p in manifest["parts"]:
        start0, end = int(p["start0"]), int(p["end_excl"])
        n_codons = (end - start0) // 3
        rows.append({
            "sample_id": sample, "sequence_id": manifest.get("sequence"),
            "partition_id": int(p["part"]), "start_nt": start0 + 1, "end_nt": end,
            "length_nt": end - start0, "n_codons": n_codons,
            "first_alignment_site": alignment_site(start0, 1),
            "last_alignment_site": alignment_site(start0, n_codons) if n_codons else None,
        })
    return pd.DataFrame(rows, columns=PARTITION_COLUMNS)


def _status_for(tested: list[float | None], significant: list[bool | None], has_calls: bool) -> Status:
    if any(v is None for v in tested):
        return Status.PARTIAL
    if not has_calls:
        return Status.SUCCESS
    return Status.SUCCESS if any(significant) else Status.NO_SIGNIFICANT


def build_standard_tables(
    sample: str,
    manifest: Mapping,
    json_paths: Mapping[tuple[int, str], str],
    relative_to: str | os.PathLike | None = None,
) -> dict[str, pd.DataFrame]:
    """Build all standardized tables for one sample.

    ``json_paths`` maps ``(partition_id, method)`` to the HyPhy JSON path.
    Every (partition in ``manifest``) x (method in ``METHODS``) pair gets an
    ``analysis_status`` row, including pairs with no entry in ``json_paths``.
    """
    sequence = manifest.get("sequence")
    parts = partition_metadata(manifest, sample)
    starts = {int(p["part"]): int(p["start0"]) for p in manifest["parts"]}

    def rel(path):
        if path is None:
            return None
        return os.path.relpath(path, relative_to) if relative_to else str(path)

    site, branch, gene, status = [], [], [], []
    for part in sorted(starts):
        for method in METHODS:
            path = json_paths.get((part, method))
            loaded = load_result(path)
            basis, scope = SIGNIFICANCE[method]
            base = {"sample_id": sample, "sequence_id": sequence, "method": method,
                    "method_version": method_version(loaded.data), "partition_id": part,
                    "source_file": rel(path)}
            runtime = hyphy_runtime(loaded.data)
            warn = runtime_warning(runtime)
            srow = {**base, "hyphy_runtime": runtime, "status": None,
                    "message": _join(loaded.message, warn), "n_tested": None,
                    "n_significant": None, "significance_basis": basis,
                    "threshold": LEGACY_ALPHA if basis else None, "correction_scope": scope}

            if loaded.status is not None:
                srow["status"] = loaded.status.value
                status.append(srow)
                continue

            try:
                if method in SITE_METHODS:
                    rows = site_rows(method, loaded.data)
                    for r in rows:
                        r.update(base, alignment_site=alignment_site(starts[part], r["partition_site"]),
                                 correction_scope=scope, significance_basis=basis, threshold=LEGACY_ALPHA)
                elif method in BRANCH_METHODS:
                    rows = branch_rows(method, loaded.data)
                    for r in rows:
                        r.update(base, correction_scope=scope, significance_basis=basis, threshold=LEGACY_ALPHA)
                else:
                    rows = [{**base, **gene_row(method, loaded.data)}]
            except _PARSE_ERRORS as e:
                srow.update(status=Status.INVALID_OUTPUT.value, message=_join(f"parse error: {e!r}", warn))
                status.append(srow)
                continue

            if not rows:
                srow.update(status=Status.INVALID_OUTPUT.value, message=_join("no results in output", warn))
                status.append(srow)
                continue

            if method in BRANCH_METHODS:
                # Background (untested) branches carry no p-value by design.
                tested_rows = [r for r in rows if r["branch_set"] in (None, "test")]
            else:
                tested_rows = rows
            pkey = basis or "p_value"
            tested_vals = [r[pkey] for r in tested_rows]
            sig = [r.get("significant") for r in tested_rows]
            st = _status_for(tested_vals, sig, has_calls=basis is not None)
            srow.update(
                status=st.value,
                n_tested=len(tested_rows),
                n_significant=sum(bool(s) for s in sig) if basis else None,
                message=_join("some tested hypotheses have no p-value" if st is Status.PARTIAL else "", warn),
            )
            status.append(srow)
            (site if method in SITE_METHODS else branch if method in BRANCH_METHODS else gene).extend(rows)

    return {
        "site_selection": pd.DataFrame(site, columns=SITE_COLUMNS),
        "branch_selection": pd.DataFrame(branch, columns=BRANCH_COLUMNS),
        "gene_selection": pd.DataFrame(gene, columns=GENE_COLUMNS),
        "partition_metadata": parts,
        "analysis_status": pd.DataFrame(status, columns=STATUS_COLUMNS),
    }


def standard_table_paths(directory: str | os.PathLike, fmt: str = "csv") -> dict[str, str]:
    """Paths of the five tables in ``directory``; ``fmt`` is ``csv`` or ``parquet``."""
    if fmt not in ("csv", "parquet"):
        raise ValueError(f"fmt must be 'csv' or 'parquet', got {fmt!r}")
    return {name: os.path.join(str(directory), f"{name}.{fmt}") for name in TABLES}


def parquet_output_paths(directory: str | os.PathLike) -> dict[str, str]:
    """Parquet paths keyed ``<table>_parquet``, for Snakemake named outputs."""
    return {f"{name}_parquet": path for name, path in standard_table_paths(directory, "parquet").items()}


def to_arrow(df: pd.DataFrame):
    """Arrow table for ``df`` with AOC metadata.

    Values are written as they are. An object column whose values cannot form
    one Arrow type (e.g. numbers mixed with text) is stored as text, with
    missing values kept as nulls rather than converted to strings.
    """
    import pyarrow as pa

    arrays, names = [], []
    for col in df.columns:
        values = df[col]
        try:
            arr = pa.array(values, from_pandas=True)
        except (pa.ArrowInvalid, pa.ArrowTypeError):
            arr = pa.array(values.map(lambda v: None if pd.isna(v) else str(v)), type=pa.string())
        arrays.append(arr)
        names.append(str(col))
    table = pa.Table.from_arrays(arrays, names=names)
    return table.replace_schema_metadata({"aoc_schema_version": SCHEMA_VERSION})


def write_parquet(df: pd.DataFrame, path: str | os.PathLike) -> None:
    import pyarrow.parquet as pq

    os.makedirs(os.path.dirname(str(path)) or ".", exist_ok=True)
    pq.write_table(to_arrow(df), str(path))


def write_standard_tables(tables: Mapping[str, pd.DataFrame], directory: str | os.PathLike,
                          parquet: bool = False) -> None:
    """Write each table as CSV, and also as Parquet when ``parquet`` is true."""
    from .utils import write_csv

    csv_paths = standard_table_paths(directory)
    pq_paths = standard_table_paths(directory, "parquet")
    for name, df in tables.items():
        write_csv(df, csv_paths.get(name, os.path.join(str(directory), f"{name}.csv")))
        if parquet:
            write_parquet(df, pq_paths.get(name, os.path.join(str(directory), f"{name}.parquet")))


def read_standard_tables(directory: str | os.PathLike) -> dict[str, pd.DataFrame]:
    out = {}
    for name, path in standard_table_paths(directory).items():
        out[name] = pd.read_csv(path) if os.path.exists(path) and os.path.getsize(path) else pd.DataFrame(columns=COLUMNS[name])
    return out


def concat_standard_tables(directories) -> dict[str, pd.DataFrame]:
    """Project-level concatenation across samples."""
    per = [read_standard_tables(d) for d in directories]
    out = {}
    for name in TABLES:
        frames = [t[name] for t in per if not t[name].empty]
        out[name] = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame(columns=COLUMNS[name])
    return out
