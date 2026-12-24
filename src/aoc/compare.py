"""Compare two AOC result sets, e.g. the same samples run with two HyPhy versions.

Inputs are the project-level standardized tables (``<results>/standard/``).
Nothing is re-run. Typical use before changing the pinned HyPhy::

    aoc run --samples s.csv --outdir results_2.5.74
    aoc run --samples s.csv --outdir results_new -- --configfile candidate.yaml  # sets hyphy/hyphy_mpi
    aoc compare-hyphy --a results_2.5.74 --b results_new --out hyphy_comparison

Sites are matched on alignment coordinates, so they stay comparable when GARD
places breakpoints differently. Branch- and gene-level results are only
matched within partitions whose coordinates agree in both runs; the others
are listed as unmatched rather than compared.
"""

from __future__ import annotations

import os

import pandas as pd

from .standard import read_standard_tables
from .stats import LEGACY_ALPHA

SITE_KEY = ["sample_id", "method", "alignment_site"]
BRANCH_KEY = ["sample_id", "method", "partition_id", "branch_id"]
GENE_KEY = ["sample_id", "method", "partition_id"]
PART_KEY = ["sample_id", "partition_id"]
SITE_VALUES = ["partition_id", "partition_site", "alpha", "beta", "omega", "p_value", "q_value", "significant", "selection"]
BRANCH_VALUES = ["omega_max", "p_value", "q_value", "significant"]
GENE_VALUES = ["lrt", "p_value", "k", "selection_shift"]


def _sig(series: pd.Series) -> pd.Series:
    """Tri-state significance (True / False / <NA>) from CSV-read values."""
    return series.map(lambda v: True if str(v) == "True" else False if str(v) == "False" else pd.NA)


def _call_change(a: pd.Series, b: pd.Series) -> pd.Series:
    out = []
    for x, y in zip(_sig(a), _sig(b)):
        if pd.isna(x) or pd.isna(y):
            out.append("not_comparable")
        elif x == y:
            out.append("same")
        else:
            out.append("gained" if y else "lost")
    return pd.Series(out, index=a.index)


def matching_partitions(a: pd.DataFrame, b: pd.DataFrame) -> pd.DataFrame:
    """Partitions present in both runs with identical nucleotide spans."""
    cols = PART_KEY + ["start_nt", "end_nt"]
    m = a[cols].merge(b[cols], on=PART_KEY, how="outer", suffixes=("_a", "_b"), indicator=True)
    m["same_span"] = (m["_merge"] == "both") & (m["start_nt_a"] == m["start_nt_b"]) & (m["end_nt_a"] == m["end_nt_b"])
    return m.drop(columns="_merge")


def _decision_value(m: pd.DataFrame, side: str) -> pd.Series:
    """The value the call was made on: q when present, else p (Contrast-FEL)."""
    q = pd.to_numeric(m.get(f"q_value_{side}"), errors="coerce") if f"q_value_{side}" in m else None
    p = pd.to_numeric(m.get(f"p_value_{side}"), errors="coerce")
    return p if q is None else q.fillna(p)


def _borderline(m: pd.DataFrame, tolerance: float, alpha: float = LEGACY_ALPHA) -> pd.Series:
    """Changed calls whose deciding value lies within ``tolerance`` of ``alpha`` in either run."""
    changed = m["call_change"].isin(["gained", "lost"])
    if tolerance <= 0:
        return pd.Series(False, index=m.index)
    near = ((_decision_value(m, "a") - alpha).abs() <= tolerance) | ((_decision_value(m, "b") - alpha).abs() <= tolerance)
    return changed & near.fillna(False)


def _compare(a: pd.DataFrame, b: pd.DataFrame, key: list[str], values: list[str],
             tolerance: float = 0.0) -> pd.DataFrame:
    va = [c for c in values if c in a.columns]
    m = a[key + va].merge(b[key + va], on=key, how="outer", suffixes=("_a", "_b"), indicator="present")
    m["present"] = m["present"].map({"both": "both", "left_only": "a_only", "right_only": "b_only"})
    for c in ("p_value", "q_value", "omega", "omega_max", "k", "lrt"):
        if f"{c}_a" in m.columns:
            m[f"delta_{c}"] = pd.to_numeric(m[f"{c}_b"], errors="coerce") - pd.to_numeric(m[f"{c}_a"], errors="coerce")
    if "significant_a" in m.columns:
        m["call_change"] = _call_change(m["significant_a"], m["significant_b"])
        m.loc[m["present"] != "both", "call_change"] = "not_comparable"
        m["borderline"] = _borderline(m, tolerance)
    return m


def compare_results(dir_a: str, dir_b: str, tolerance: float = 0.0) -> dict[str, pd.DataFrame]:
    """Join the standardized tables of two result directories.

    A gained or lost call is ``borderline`` when its deciding q (or p) value is
    within ``tolerance`` of the 0.10 threshold in either run. HyPhy results vary
    slightly between identical runs, so such flips are expected noise.
    """
    ta = read_standard_tables(os.path.join(dir_a, "standard"))
    tb = read_standard_tables(os.path.join(dir_b, "standard"))
    parts = matching_partitions(ta["partition_metadata"], tb["partition_metadata"])
    same = parts.loc[parts["same_span"], PART_KEY]

    sites = _compare(ta["site_selection"], tb["site_selection"], SITE_KEY, SITE_VALUES, tolerance)

    def within_same_partitions(df):
        return df.merge(same, on=PART_KEY, how="inner")

    branches = _compare(within_same_partitions(ta["branch_selection"]),
                        within_same_partitions(tb["branch_selection"]), BRANCH_KEY, BRANCH_VALUES, tolerance)
    genes = _compare(within_same_partitions(ta["gene_selection"]),
                     within_same_partitions(tb["gene_selection"]), GENE_KEY, GENE_VALUES)

    sa, sb = ta["analysis_status"], tb["analysis_status"]
    status = sa[GENE_KEY + ["status", "hyphy_runtime"]].merge(
        sb[GENE_KEY + ["status", "hyphy_runtime"]], on=GENE_KEY, how="outer", suffixes=("_a", "_b"))
    status["status_changed"] = status["status_a"].astype(str) != status["status_b"].astype(str)

    return {"sites": sites, "branches": branches, "genes": genes,
            "partitions": parts, "status": status, "summary": summarize(sites, branches, genes, parts, status)}


#: Statuses that mean no valid result (never negatives; see ``aoc.standard.Status``).
NOT_VALID = ("failed", "invalid_output", "partial")


def new_failures(status: pd.DataFrame) -> pd.DataFrame:
    """Analyses that have no valid result in run B but did in run A (or were absent there)."""
    bad_b = status["status_b"].isin(NOT_VALID)
    bad_a = status["status_a"].isin(NOT_VALID)
    return status[bad_b & ~bad_a]


def summarize(sites, branches, genes, parts, status) -> pd.DataFrame:
    rows = []
    for level, df in (("site", sites), ("branch", branches)):
        for (sample, method), g in df.groupby(["sample_id", "method"], dropna=False):
            both = g[g["present"] == "both"]
            cc = g["call_change"].value_counts() if "call_change" in g else pd.Series(dtype=int)
            dp = both["delta_p_value"].abs() if "delta_p_value" in both else pd.Series(dtype=float)
            rows.append({
                "level": level, "sample_id": sample, "method": method,
                "matched": len(both), "a_only": int((g["present"] == "a_only").sum()),
                "b_only": int((g["present"] == "b_only").sum()),
                "same_call": int(cc.get("same", 0)), "gained": int(cc.get("gained", 0)),
                "lost": int(cc.get("lost", 0)),
                "borderline": int(g["borderline"].sum()) if "borderline" in g else 0,
                "changed": int(cc.get("gained", 0)) + int(cc.get("lost", 0))
                           - (int(g["borderline"].sum()) if "borderline" in g else 0),
                "max_abs_delta_p": float(dp.max()) if len(dp.dropna()) else None,
                "median_abs_delta_p": float(dp.median()) if len(dp.dropna()) else None,
            })
    for (sample, method), g in genes.groupby(["sample_id", "method"], dropna=False):
        both = g[g["present"] == "both"]
        dp = both["delta_p_value"].abs()
        rows.append({"level": "gene", "sample_id": sample, "method": method, "matched": len(both),
                     "a_only": int((g["present"] == "a_only").sum()), "b_only": int((g["present"] == "b_only").sum()),
                     "same_call": None, "gained": None, "lost": None, "borderline": None, "changed": None,
                     "max_abs_delta_p": float(dp.max()) if len(dp.dropna()) else None,
                     "median_abs_delta_p": float(dp.median()) if len(dp.dropna()) else None})
    out = pd.DataFrame(rows)
    out.attrs["partitions_differing"] = int((~parts["same_span"]).sum())
    out.attrs["status_changed"] = int(status["status_changed"].sum())
    return out


def write_comparison(dir_a: str, dir_b: str, out_dir: str, bundle: str | None = None,
                     tolerance: float = 0.0) -> dict[str, pd.DataFrame]:
    from .report import comparison_html, vega_bundle
    from .utils import write_csv, write_text

    res = compare_results(dir_a, dir_b, tolerance)
    for name, df in res.items():
        write_csv(df, os.path.join(out_dir, f"{name}.csv"))
    write_text(os.path.join(out_dir, "index.html"),
               comparison_html(res, dir_a, dir_b, bundle=vega_bundle() if bundle is None else bundle))
    return res
