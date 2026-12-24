"""Altair figures, rendered locally with vl-convert."""

from __future__ import annotations

from pathlib import Path

import altair as alt
import pandas as pd

from .stats import LEGACY_ALPHA

# Plots are rendered locally, so allow larger in-memory datasets.
alt.data_transformers.disable_max_rows()

_SIG_EXPR = "datum.adjusted_p_value <= 0.1"
_DNDS_SCALE = dict(domain=(0, 5), clamp=True, nice=False, type="sqrt")


def save_chart(chart, *, png_path=None, svg_path=None, scale=2, ppi=None) -> None:
    """Write ``chart`` to SVG and/or PNG with vl-convert."""
    try:
        import vl_convert as vlc
    except ImportError as e:
        raise ImportError(
            "vl-convert-python is not installed. Install with: pip install vl-convert-python "
            "or conda install -c conda-forge vl-convert-python"
        ) from e

    spec = chart.to_dict(format="vega-lite")
    for out in (png_path, svg_path):
        if out:
            Path(out).parent.mkdir(parents=True, exist_ok=True)

    if svg_path:
        with open(svg_path, "w", encoding="utf-8") as f:
            f.write(vlc.vegalite_to_svg(spec))

    if png_path:
        kwargs = {"scale": scale}
        if ppi is not None:
            kwargs["ppi"] = ppi
        with open(png_path, "wb") as f:
            f.write(vlc.vegalite_to_png(spec, **kwargs))


def _message_chart(text: str):
    return alt.Chart(pd.DataFrame({"message": [text]})).mark_text(size=18).encode(text="message:N")


# ---------------------------------------------------------------------------
# Per-partition figures
# ---------------------------------------------------------------------------


def fel_partition_chart(df: pd.DataFrame, sample: str, part):
    source = df.copy().dropna().rename(columns={"p-value": "p_value", "adjusted_p-value": "adjusted_p_value"})
    points = alt.Chart(source).mark_circle(clip=True, opacity=0.9, size=70).encode(
        x=alt.X("CodonSite:Q", title="Codon site"),
        y=alt.Y("dN/dS MLE:Q", title="dN/dS estimate", scale=alt.Scale(**_DNDS_SCALE)),
        color=alt.condition(_SIG_EXPR, alt.value("red"), alt.value("lightgray")),
        tooltip=["CodonSite", "alpha", "beta", "dN/dS MLE", "p_value", "adjusted_p_value"],
    ).properties(width=900, height=450, title=f"FEL: {sample} part {part}")
    band = alt.Chart(source).mark_area(opacity=0.25).encode(x="CodonSite:Q", y="dN/dS LB:Q", y2="dN/dS UB:Q")
    return band + points


def fel_legend(df: pd.DataFrame, sample: str, part) -> str:
    sig = df[df["adjusted_p-value"] <= LEGACY_ALPHA]
    pos = sig[sig["dN/dS MLE"] > 1.0]
    neg = sig[sig["dN/dS MLE"] < 1.0]
    return (
        f"FEL identified {len(sig)} significant codon sites in {sample} partition {part} at FDR <= 0.10, "
        f"including {len(pos)} sites with dN/dS > 1 and {len(neg)} sites with dN/dS < 1.\n"
    )


def meme_partition_chart(df: pd.DataFrame, sample: str, part):
    source = df.copy().rename(columns={
        "p-value": "p_value",
        "adjusted_p-value": "adjusted_p_value",
        "beta+": "beta_plus",
    })

    tooltip_fields = [alt.Tooltip("CodonSite:Q", title="Codon site")]
    if "alpha" in source.columns:
        tooltip_fields.append(alt.Tooltip("alpha:Q", title="alpha"))
    if "beta_plus" in source.columns:
        tooltip_fields.append(alt.Tooltip("beta_plus:Q", title="beta+"))
    if "p_value" in source.columns:
        tooltip_fields.append(alt.Tooltip("p_value:Q", title="p-value"))
    tooltip_fields.append(alt.Tooltip("adjusted_p_value:Q", title="adjusted p-value"))

    return alt.Chart(source).mark_point(size=55).encode(
        x=alt.X("CodonSite:Q", title="Codon site"),
        y=alt.Y("adjusted_p_value:Q", title="Adjusted p-value"),
        color=alt.Color("adjusted_p_value:Q", scale=alt.Scale(scheme="reds", reverse=True)),
        tooltip=tooltip_fields,
    ).properties(width=900, height=450, title=f"MEME: {sample} part {part}")


def meme_legend(df: pd.DataFrame, sample: str, part) -> str:
    sig = df[df["adjusted_p-value"] <= LEGACY_ALPHA]
    return (
        f"MEME identified {len(sig)} significant codon sites in {sample} partition {part} at FDR <= 0.10, "
        f"consistent with episodic selection along a subset of branches.\n"
    )


# ---------------------------------------------------------------------------
# Merged (all-partition) figures
# ---------------------------------------------------------------------------


def fel_merged_chart(df: pd.DataFrame, sample: str):
    if df.empty:
        return _message_chart("No FEL results")
    source = df.dropna(subset=["CodonSite", "dN/dS MLE"]).copy().rename(columns={"adjusted_p-value": "adjusted_p_value"})
    return alt.Chart(source).mark_circle(size=55, opacity=0.8).encode(
        x=alt.X("CodonSite:Q", title="Codon site"),
        y=alt.Y("dN/dS MLE:Q", title="dN/dS estimate", scale=alt.Scale(**_DNDS_SCALE)),
        color=alt.condition(_SIG_EXPR, alt.value("red"), alt.value("lightgray")),
        column=alt.Column("Partition:O", title="Partition"),
        tooltip=["Partition", "CodonSite", "dN/dS MLE", "p-value", "adjusted_p_value"],
    ).properties(width=220, height=320, title=f"Merged FEL profile: {sample}")


def meme_merged_chart(df: pd.DataFrame, sample: str):
    if df.empty:
        return _message_chart("No MEME results")
    source = df.dropna(subset=["CodonSite"]).copy().rename(columns={"adjusted_p-value": "adjusted_p_value"})
    return alt.Chart(source).mark_point(size=45).encode(
        x=alt.X("CodonSite:Q", title="Codon site"),
        y=alt.Y("adjusted_p_value:Q", title="Adjusted p-value"),
        color=alt.Color("adjusted_p_value:Q", scale=alt.Scale(scheme="reds", reverse=True)),
        column=alt.Column("Partition:O", title="Partition"),
        tooltip=["Partition", "CodonSite", "p-value", "adjusted_p_value"],
    ).properties(width=220, height=320, title=f"Merged MEME profile: {sample}")
