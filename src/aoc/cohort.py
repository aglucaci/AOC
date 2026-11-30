"""Comparative (cohort) analysis across many genes / samples / result directories.

``aoc cohort --results R1 [R2 ...] --out cohort`` reads the project-level
standardized tables of each results directory, so the cohort can combine runs
made separately (e.g. one run per gene family). Rates are always computed over
analyses that produced valid output; failed/invalid/partial analyses are
counted separately and never treated as zero.
"""

from __future__ import annotations

import os
from collections.abc import Mapping

import pandas as pd

from .standard import TABLES, read_standard_tables

PROBLEM_STATUSES = {"failed", "invalid_output", "partial"}
SITE_METHODS = ("FEL", "MEME", "CFEL")


def load_cohort(results_dirs: list[str]) -> dict[str, pd.DataFrame]:
    """Concatenate standardized tables; sample ids are prefixed with the run label when they collide."""
    per = []
    for d in results_dirs:
        t = read_standard_tables(os.path.join(d, "standard"))
        label = os.path.basename(os.path.normpath(d))
        for df in t.values():
            df.insert(0, "run", label)
        per.append(t)
    seen: dict[str, str] = {}
    for t in per:
        for sample in t["analysis_status"]["sample_id"].dropna().unique():
            run = t["analysis_status"]["run"].iloc[0]
            if sample in seen and seen[sample] != run:
                for df in t.values():
                    if "sample_id" in df.columns:
                        df.loc[df["sample_id"] == sample, "sample_id"] = f"{run}:{sample}"
            else:
                seen[sample] = run
    out = {}
    for name in TABLES:
        frames = [t[name] for t in per if not t[name].empty]
        out[name] = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()
    return out


def _valid_parts(status: pd.DataFrame, method: str) -> pd.DataFrame:
    ok = status[(status["method"] == method) & status["status"].isin(["success", "no_significant"])]
    return ok[["sample_id", "partition_id"]]


def gene_summary(t: Mapping[str, pd.DataFrame]) -> pd.DataFrame:
    """One row per sample: size, per-method rates over valid analyses, and problem counts."""
    status, sites, branches, genes, parts = (t["analysis_status"], t["site_selection"], t["branch_selection"],
                                             t["gene_selection"], t["partition_metadata"])
    rows = []
    for sample, st in status.groupby("sample_id", sort=True):
        p = parts[parts["sample_id"] == sample] if not parts.empty else parts
        row = {"sample_id": sample, "run": st["run"].iloc[0], "sequence_id": st["sequence_id"].iloc[0],
               "codons": int(p["n_codons"].sum()) if not p.empty else None,
               "partitions": int(st["partition_id"].nunique()),
               "problem_analyses": int(st["status"].isin(PROBLEM_STATUSES).sum())}
        s = sites[sites["sample_id"] == sample] if not sites.empty else sites
        for m in SITE_METHODS:
            valid = _valid_parts(st, m)
            sm = s[s["method"] == m].merge(valid, on=["sample_id", "partition_id"]) if not s.empty else s
            n = len(sm)
            sig = sm["significant"].astype(str) == "True" if n else pd.Series(dtype=bool)
            row[f"{m}_sites_tested"] = n or None
            row[f"{m}_sites_significant"] = int(sig.sum()) if n else None
            row[f"{m}_fraction"] = float(sig.mean()) if n else None
            if m == "FEL" and n:
                sel = sm.loc[sig, "selection"]
                row["FEL_positive"] = int((sel == "pervasive_positive").sum())
                row["FEL_negative"] = int((sel == "pervasive_negative").sum())
                om = pd.to_numeric(sm["omega"], errors="coerce").dropna()
                row["FEL_median_omega"] = float(om.median()) if len(om) else None
        b = branches[branches["sample_id"] == sample] if not branches.empty else branches
        if not b.empty:
            bv = b.merge(_valid_parts(st, "ABSREL"), on=["sample_id", "partition_id"])
            tested = bv[bv["branch_set"].isin(["test"]) | bv["branch_set"].isna()]
            row["ABSREL_branches_tested"] = len(tested)
            row["ABSREL_branches_significant"] = int((tested["significant"].astype(str) == "True").sum())
        g = genes[genes["sample_id"] == sample] if not genes.empty else genes
        for m, col in (("BUSTEDS-MH", "BUSTEDS_MH_min_p"), ("RELAX", "RELAX_min_p")):
            v = pd.to_numeric(g.loc[g["method"] == m, "p_value"], errors="coerce").dropna() if not g.empty else []
            row[col] = float(v.min()) if len(v) else None
        if not g.empty:
            k = pd.to_numeric(g.loc[g["method"] == "RELAX", "k"], errors="coerce").dropna()
            row["RELAX_k_range"] = f"{k.min():.3g}–{k.max():.3g}" if len(k) else None
        rows.append(row)
    return pd.DataFrame(rows)


def concordance(sites: pd.DataFrame) -> pd.DataFrame:
    """Per significant (sample, alignment_site): which site methods call it."""
    if sites.empty:
        return pd.DataFrame(columns=["sample_id", "alignment_site", "methods", "n_methods"])
    sig = sites[sites["significant"].astype(str) == "True"]
    g = (sig.groupby(["sample_id", "alignment_site"])["method"]
            .apply(lambda m: "+".join(sorted(set(m)))).reset_index(name="methods"))
    g["n_methods"] = g["methods"].str.count(r"\+") + 1
    return g


def write_cohort(results_dirs: list[str], out_dir: str, bundle: str | None = None) -> dict[str, pd.DataFrame]:
    from .report import cohort_html, vega_bundle
    from .utils import write_csv, write_text

    t = load_cohort(results_dirs)
    summary = gene_summary(t)
    conc = concordance(t["site_selection"])
    write_csv(summary, os.path.join(out_dir, "gene_summary.csv"))
    write_csv(conc, os.path.join(out_dir, "site_concordance.csv"))
    for name in ("site_selection", "branch_selection", "gene_selection", "analysis_status"):
        write_csv(t[name], os.path.join(out_dir, f"{name}.csv"))
    write_text(os.path.join(out_dir, "index.html"),
               cohort_html(summary, conc, t, results_dirs, bundle=vega_bundle() if bundle is None else bundle))
    return {"gene_summary": summary, "site_concordance": conc, **t}
