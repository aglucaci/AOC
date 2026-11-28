"""Per-sample executive summary HTML."""

from __future__ import annotations

import os

import pandas as pd

from .stats import LEGACY_ALPHA


def executive_summary_html(sample: str, fel_csv: str, meme_csv: str, overview_csv: str) -> str:
    fel = pd.read_csv(fel_csv) if os.path.exists(fel_csv) else pd.DataFrame()
    meme = pd.read_csv(meme_csv) if os.path.exists(meme_csv) else pd.DataFrame()
    overview = pd.read_csv(overview_csv) if os.path.exists(overview_csv) else pd.DataFrame()
    fel_sig = int((fel.get("adjusted_p-value", pd.Series(dtype=float)) <= LEGACY_ALPHA).sum()) if not fel.empty else 0
    meme_sig = int((meme.get("adjusted_p-value", pd.Series(dtype=float)) <= LEGACY_ALPHA).sum()) if not meme.empty else 0
    overview_html = overview.to_html(index=False) if not overview.empty else "<p>No overview metrics available.</p>"
    return f"""<html><body>
            <h1>Executive Summary: {sample}</h1>
            <p>FEL significant sites (FDR <= 0.10): {fel_sig}</p>
            <p>MEME significant sites (FDR <= 0.10): {meme_sig}</p>
            <h2>Selection overview</h2>
            {overview_html}
            <h2>Plots</h2>
            <p><img src="../visualizations/{sample}.FEL.merged.png" width="1200"></p>
            <p><img src="../visualizations/{sample}.MEME.merged.png" width="1200"></p>
            </body></html>"""
