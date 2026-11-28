"""Interactive evolutionary-atlas charts (Altair / Vega-Lite specs).

All charts take the standardized tables from :mod:`aoc.standard` and return
Altair charts; :func:`spec` turns them into Vega-Lite dicts for embedding.
"""

from __future__ import annotations

import math

import altair as alt
import pandas as pd

from .stats import LEGACY_ALPHA

#: Colour-blind-safe (Okabe-Ito) palette shared by every atlas chart.
PALETTE = {
    "pervasive_positive": "#D55E00",
    "pervasive_negative": "#0072B2",
    "episodic_positive": "#CC79A7",
    "branch_set_difference": "#009E73",
    "not significant": "#B8B8B8",
}
PARTITION_COLORS = ["#E8EEF6", "#F6EFE3"]
FONT = "system-ui, -apple-system, Segoe UI, Roboto, sans-serif"
TRACK_WIDTH = 860

SITE_TRACKS = (
    ("FEL", "FEL: pervasive selection"),
    ("MEME", "MEME: episodic diversifying selection"),
    ("CFEL", "Contrast-FEL: Test vs Background"),
)


def _theme(chart: alt.TopLevelMixin) -> alt.TopLevelMixin:
    return (chart
            .configure(font=FONT)
            .configure_view(stroke=None)
            .configure_axis(labelFontSize=11, titleFontSize=12, gridColor="#ECECEC")
            .configure_legend(labelFontSize=11, titleFontSize=12, orient="bottom"))


def neg_log10(x) -> float | None:
    try:
        v = float(x)
    except (TypeError, ValueError):
        return None
    if math.isnan(v):
        return None
    return -math.log10(max(v, 1e-300))


def landscape_data(sites: pd.DataFrame) -> pd.DataFrame:
    df = sites.copy()
    basis = df["significance_basis"].where(df["significance_basis"].notna(), "p_value")
    df["evidence"] = [row[b] for (_, row), b in zip(df.iterrows(), basis)]
    df["neg_log10"] = df["evidence"].map(neg_log10)
    df["class"] = df["selection"].where(df["selection"].notna(), "not significant")
    keep = ["method", "partition_id", "partition_site", "alignment_site", "alpha", "beta",
            "omega", "branches_under_selection", "p_value", "q_value", "significance_basis",
            "neg_log10", "class"]
    return df[[c for c in keep if c in df.columns]]


def landscape_chart(sites: pd.DataFrame, partitions: pd.DataFrame, sample: str) -> alt.TopLevelMixin:
    """Integrated codon landscape: one track per site method on alignment coordinates.

    Drag on the partition strip to zoom every track; click a codon to mark it
    in all tracks.
    """
    data = landscape_data(sites)
    n_codons = int(partitions["last_alignment_site"].max()) if not partitions.empty else int(data["alignment_site"].max())
    parts = partitions.assign(
        x0=partitions["first_alignment_site"] - 0.5,
        x1=partitions["last_alignment_site"] + 0.5,
        label="P" + partitions["partition_id"].astype(str),
        shade=partitions["partition_id"].map(lambda p: PARTITION_COLORS[(int(p) - 1) % 2]),
    )

    brush = alt.selection_interval(encodings=["x"], name="zoom")
    pick = alt.selection_point(fields=["alignment_site"], on="click", clear="dblclick",
                               empty=False, name="codon")
    x_full = alt.Scale(domain=[0.5, n_codons + 0.5], nice=False, zero=False)
    x_zoom = alt.Scale(domain={"param": "zoom"}, nice=False, zero=False)

    overview_base = alt.Chart(parts)
    overview = alt.layer(
        overview_base.mark_rect(stroke="white", strokeWidth=1).encode(
            x=alt.X("x0:Q", scale=x_full, title="Alignment codon (drag to zoom)"),
            x2="x1:Q",
            fill=alt.Fill("shade:N", scale=None),
            tooltip=[alt.Tooltip("partition_id:O", title="Partition"),
                     alt.Tooltip("first_alignment_site:Q", title="First codon"),
                     alt.Tooltip("last_alignment_site:Q", title="Last codon"),
                     alt.Tooltip("n_codons:Q", title="Codons"),
                     alt.Tooltip("start_nt:Q", title="Start (nt)"),
                     alt.Tooltip("end_nt:Q", title="End (nt)")],
        ).add_params(brush),
        overview_base.mark_text(fontSize=11, color="#555").encode(
            x=alt.X("mid:Q", scale=x_full), text="label:N",
        ).transform_calculate(mid="(datum.x0 + datum.x1) / 2"),
    ).properties(width=TRACK_WIDTH, height=34, title="GARD partitions")

    threshold = -math.log10(LEGACY_ALPHA)
    tracks = []
    first = True
    for method, title in SITE_TRACKS:
        sub = data[data["method"] == method]
        if sub.empty:
            continue
        ylab = "-log10 q" if (sub["significance_basis"] == "q_value").all() else "-log10 p"
        bands = alt.Chart(parts).mark_rect(opacity=0.55, clip=True).encode(
            x=alt.X("x0:Q", scale=x_zoom, title=None), x2="x1:Q",
            fill=alt.Fill("shade:N", scale=None),
        )
        base = alt.Chart(sub)
        stems = base.mark_rule(strokeWidth=1.2, clip=True).encode(
            x=alt.X("alignment_site:Q", scale=x_zoom, title="Alignment codon"),
            y=alt.Y("neg_log10:Q", title=ylab, scale=alt.Scale(zero=True)),
            y2=alt.datum(0),
            color=alt.Color("class:N", title="Evidence",
                            scale=alt.Scale(domain=list(PALETTE), range=list(PALETTE.values()))),
        )
        tooltip = [alt.Tooltip("alignment_site:Q", title="Alignment codon"),
                   alt.Tooltip("partition_id:O", title="Partition"),
                   alt.Tooltip("partition_site:Q", title="Partition codon"),
                   alt.Tooltip("p_value:Q", title="p", format=".3g")]
        if sub["q_value"].notna().any():
            tooltip.append(alt.Tooltip("q_value:Q", title="q (BH, partition)", format=".3g"))
        for col, ttl in (("alpha", "alpha"), ("beta", "beta"), ("omega", "dN/dS"),
                         ("branches_under_selection", "# branches (EBF>100)")):
            if sub[col].notna().any():
                tooltip.append(alt.Tooltip(f"{col}:Q", title=ttl, format=".3g"))
        tooltip.append(alt.Tooltip("class:N", title="Call"))
        dots = base.mark_circle(size=38, opacity=0.95, clip=True).encode(
            x=alt.X("alignment_site:Q", scale=x_zoom),
            y="neg_log10:Q",
            color=alt.Color("class:N", title="Evidence",
                            scale=alt.Scale(domain=list(PALETTE), range=list(PALETTE.values()))),
            tooltip=tooltip,
        )
        if first:
            dots = dots.add_params(pick)
            first = False
        rule = alt.Chart(pd.DataFrame({"y": [threshold]})).mark_rule(
            strokeDash=[4, 3], color="#777").encode(y="y:Q")
        marker = base.mark_rule(color="#222", strokeWidth=1.5, clip=True).encode(
            x=alt.X("alignment_site:Q", scale=x_zoom)).transform_filter(pick)
        tracks.append(alt.layer(bands, rule, stems, dots, marker)
                      .properties(width=TRACK_WIDTH, height=150, title=title))

    chart = alt.vconcat(overview, *tracks, spacing=14).properties(
        title=alt.Title(f"{sample}: integrated selection landscape",
                        subtitle=f"Dashed line: {LEGACY_ALPHA:g} threshold. Drag on the partition strip "
                                 "to zoom; click a point to mark that codon; double-click to clear.",
                        anchor="start"),
    ).resolve_scale(color="shared")
    return _theme(chart)


def branch_chart(branches: pd.DataFrame, sample: str) -> alt.TopLevelMixin:
    df = branches.copy()
    df["neg_log10"] = df["q_value"].map(neg_log10)
    df["call"] = df["significant"].map(lambda s: "significant" if s is True or s == "True" else "not significant")
    df["partition"] = "P" + df["partition_id"].astype(str)
    chart = alt.Chart(df).mark_circle(size=70, opacity=0.9).encode(
        x=alt.X("neg_log10:Q", title="-log10 corrected p (aBSREL)"),
        y=alt.Y("branch_id:N", title=None, sort="-x", axis=alt.Axis(labelLimit=320)),
        color=alt.Color("partition:N", title="Partition"),
        shape=alt.Shape("call:N", title="Call", scale=alt.Scale(domain=["significant", "not significant"],
                                                              range=["diamond", "circle"])),
        tooltip=["branch_id:N", "partition_id:O", "branch_set:N", "rate_classes:Q",
                 alt.Tooltip("omega_max:Q", format=".3g", title="max omega"),
                 alt.Tooltip("p_value:Q", format=".3g", title="uncorrected p"),
                 alt.Tooltip("q_value:Q", format=".3g", title="corrected p"), "call:N"],
    ).properties(width=620, height=alt.Step(16),
                 title=alt.Title(f"{sample}: branch-level episodic selection (aBSREL)", anchor="start"))
    rule = alt.Chart(pd.DataFrame({"x": [-math.log10(LEGACY_ALPHA)]})).mark_rule(
        strokeDash=[4, 3], color="#777").encode(x="x:Q")
    return _theme(alt.layer(chart, rule))


def retention_chart(retention: pd.DataFrame, sequence: str) -> alt.TopLevelMixin:
    chart = alt.Chart(retention).mark_bar(color="#56B4E9").encode(
        y=alt.Y("description:N", sort=alt.SortField("order"), title=None, axis=alt.Axis(labelLimit=320)),
        x=alt.X("n_sequences:Q", title="Sequences"),
        tooltip=["stage:N", "n_sequences:Q", "alignment_codons:Q", "file:N"],
    ).properties(width=520, height=alt.Step(26),
                 title=alt.Title(f"{sequence}: sequence retention", anchor="start"))
    text = chart.mark_text(align="left", dx=4, color="#333").encode(text="n_sequences:Q")
    return _theme(alt.layer(chart, text))


def project_heatmap(status: pd.DataFrame) -> alt.TopLevelMixin:
    """Samples x methods: significant results summed over partitions."""
    df = status.copy()
    df["n_significant"] = pd.to_numeric(df["n_significant"], errors="coerce")
    agg = (df.groupby(["sample_id", "method"])
             .agg(n_significant=("n_significant", lambda s: s.sum(min_count=1)),
                  statuses=("status", lambda s: ", ".join(sorted(set(map(str, s))))))
             .reset_index())
    problem = {"failed", "invalid_output", "partial"}
    agg["incomplete"] = agg["statuses"].map(lambda st: bool(problem & set(st.split(", "))))
    agg["label"] = [("–" if pd.isna(v) else str(int(v))) + ("*" if inc else "")
                    for v, inc in zip(agg["n_significant"], agg["incomplete"])]
    base = alt.Chart(agg).encode(
        x=alt.X("method:N", title=None, sort=["FEL", "MEME", "CFEL", "ABSREL", "BUSTEDS-MH", "RELAX"],
                axis=alt.Axis(orient="top", labelAngle=0)),
        y=alt.Y("sample_id:N", title=None),
    )
    heat = base.mark_rect(stroke="white").encode(
        color=alt.Color("n_significant:Q", title="Significant sites / branches",
                        scale=alt.Scale(scheme="oranges")),
        tooltip=["sample_id:N", "method:N", "n_significant:Q", "statuses:N"],
    )
    text = base.mark_text(fontSize=12).encode(text="label:N")
    return _theme(alt.layer(heat, text).properties(
        width=alt.Step(90), height=alt.Step(26),
        title=alt.Title("Selection evidence across samples",
                        subtitle="Site counts (FEL, MEME, CFEL) and branch counts (aBSREL) are different "
                                 "quantities; '–' means no significance call (gene-level or not run); "
                                 "'*' means at least one partition failed or is partial.",
                        anchor="start")))


def spec(chart: alt.TopLevelMixin) -> dict:
    return chart.to_dict()


# --------------------------------------------------------------------------- #
# Cohort and HyPhy-comparison charts (AOC 2.1)
# --------------------------------------------------------------------------- #

def concordance_chart(conc: pd.DataFrame) -> alt.TopLevelMixin:
    """UpSet-style bars: significant codons per combination of site methods."""
    counts = conc.groupby("methods").size().reset_index(name="sites")
    counts["n_methods"] = counts["methods"].str.count(r"\+") + 1
    bars = alt.Chart(counts).mark_bar(color="#0072B2").encode(
        x=alt.X("methods:N", sort="-y", title="Methods calling the codon", axis=alt.Axis(labelAngle=0)),
        y=alt.Y("sites:Q", title="Significant codons"),
        tooltip=["methods:N", "sites:Q", "n_methods:Q"],
    )
    text = bars.mark_text(dy=-6, color="#333").encode(text="sites:Q")
    return _theme(alt.layer(bars, text).properties(
        width=alt.Step(80), height=220,
        title=alt.Title("Method concordance (all genes)",
                        subtitle="FEL/MEME calls use partition-level BH q; Contrast-FEL uses raw p.",
                        anchor="start")))


def omega_distribution_chart(sites: pd.DataFrame) -> alt.TopLevelMixin:
    """FEL site dN/dS per gene (log scale, clipped to [1e-3, 1e2])."""
    df = sites[sites["method"] == "FEL"][["sample_id", "omega"]].copy()
    df["omega"] = pd.to_numeric(df["omega"], errors="coerce").clip(1e-3, 1e2)
    df = df.dropna()
    return _theme(alt.Chart(df).mark_boxplot(extent="min-max", color="#56B4E9").encode(
        y=alt.Y("sample_id:N", title=None),
        x=alt.X("omega:Q", scale=alt.Scale(type="log"), title="FEL site dN/dS (clipped to 0.001–100)"),
    ).properties(width=520, height=alt.Step(22),
                 title=alt.Title("Site-level constraint across genes", anchor="start")))


def cohort_rates_chart(summary: pd.DataFrame) -> alt.TopLevelMixin:
    cols = [c for c in ("FEL_fraction", "MEME_fraction", "CFEL_fraction") if c in summary.columns]
    df = summary.melt(id_vars=["sample_id"], value_vars=cols, var_name="method", value_name="fraction")
    df["method"] = df["method"].str.replace("_fraction", "", regex=False)
    df = df.dropna(subset=["fraction"])
    return _theme(alt.Chart(df).mark_bar().encode(
        y=alt.Y("sample_id:N", title=None),
        x=alt.X("fraction:Q", title="Fraction of tested codons significant", axis=alt.Axis(format="%")),
        color=alt.Color("method:N", title="Method",
                        scale=alt.Scale(domain=["FEL", "MEME", "CFEL"], range=["#0072B2", "#CC79A7", "#009E73"])),
        yOffset="method:N",
        tooltip=["sample_id:N", "method:N", alt.Tooltip("fraction:Q", format=".2%")],
    ).properties(width=520, height=alt.Step(12),
                 title=alt.Title("Selection rates per gene (valid analyses only)", anchor="start")))


def comparison_scatter(sites: pd.DataFrame) -> alt.TopLevelMixin:
    """-log10 p in run A vs run B for matched sites."""
    df = sites[sites["present"] == "both"].copy()
    df["a"] = df["p_value_a"].map(neg_log10)
    df["b"] = df["p_value_b"].map(neg_log10)
    df = df.dropna(subset=["a", "b"])
    hi = float(max(df["a"].max(), df["b"].max(), 1.0)) if not df.empty else 1.0
    pts = alt.Chart(df).mark_circle(size=30, opacity=0.7).encode(
        x=alt.X("a:Q", title="-log10 p (run A)", scale=alt.Scale(domain=[0, hi])),
        y=alt.Y("b:Q", title="-log10 p (run B)", scale=alt.Scale(domain=[0, hi])),
        color=alt.Color("call_change:N", title="Call",
                        scale=alt.Scale(domain=["same", "gained", "lost", "not_comparable"],
                                        range=["#B8B8B8", "#D55E00", "#0072B2", "#E69F00"])),
        tooltip=["sample_id:N", "method:N", "alignment_site:Q",
                 alt.Tooltip("p_value_a:Q", format=".3g"), alt.Tooltip("p_value_b:Q", format=".3g"),
                 "call_change:N"],
    )
    diag = alt.Chart(pd.DataFrame({"x": [0, hi]})).mark_line(color="#999", strokeDash=[4, 3]).encode(x="x:Q", y="x:Q")
    return _theme(alt.layer(diag, pts).properties(
        width=420, height=420, title=alt.Title("Site p-values: run A vs run B", anchor="start")))
