"""HTML reports: legacy executive summary, per-sample AOC report, project index.

Reports are single, self-contained HTML files (Vega/Vega-Lite/Vega-Embed are
inlined from ``vl-convert``), so they open offline and never upload data.
"""

from __future__ import annotations

import html
import json
import math
import os
from collections.abc import Callable, Mapping, Sequence

import pandas as pd

from . import __version__
from .stats import LEGACY_ALPHA

# --------------------------------------------------------------------------- #
# Legacy executive summary (unchanged output)
# --------------------------------------------------------------------------- #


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


# --------------------------------------------------------------------------- #
# Shared building blocks
# --------------------------------------------------------------------------- #

STATUS_CLASS = {
    "success": "ok", "no_significant": "ok", "skipped": "muted",
    "partial": "warn", "failed": "bad", "invalid_output": "bad",
}

CSS = """
:root{--fg:#1d2330;--muted:#5f6b7a;--line:#e3e7ee;--bg:#ffffff;--panel:#f6f8fb;--accent:#0072B2;
--ok:#1a7f37;--warn:#9a6700;--bad:#cf222e}
*{box-sizing:border-box}body{margin:0;font:14px/1.5 system-ui,-apple-system,"Segoe UI",Roboto,sans-serif;
color:var(--fg);background:var(--bg)}header{padding:20px 28px 12px;border-bottom:1px solid var(--line)}
h1{font-size:22px;margin:0 0 4px}h2{font-size:17px;margin:24px 0 8px}h3{font-size:14px;margin:18px 0 6px}
.sub{color:var(--muted)}nav{display:flex;gap:4px;flex-wrap:wrap;padding:8px 24px;border-bottom:1px solid var(--line);
position:sticky;top:0;background:var(--bg);z-index:5}nav button{border:0;background:none;padding:8px 12px;border-radius:6px;
font:inherit;color:var(--muted);cursor:pointer}nav button.on{background:var(--panel);color:var(--fg);font-weight:600}
main{padding:8px 28px 48px;max-width:1240px}section{display:none}section.on{display:block}
.cards{display:grid;grid-template-columns:repeat(auto-fill,minmax(170px,1fr));gap:12px;margin:16px 0}
.card{background:var(--panel);border-radius:10px;padding:12px 14px}.card b{display:block;font-size:24px}
.card b.long{font-size:13px;line-height:1.35;overflow-wrap:anywhere;display:-webkit-box;-webkit-line-clamp:3;
-webkit-box-orient:vertical;overflow:hidden;margin-bottom:2px}.card span{color:var(--muted);font-size:12px}.note{color:var(--muted);font-size:13px;max-width:900px}
.alert{border-left:4px solid var(--bad);background:#fff5f5;padding:8px 12px;margin:12px 0;border-radius:4px}
.alert.warn{border-color:var(--warn);background:#fffbeb}
table{border-collapse:collapse;font-size:12.5px;margin:6px 0 14px;width:auto;max-width:100%}
th,td{border-bottom:1px solid var(--line);padding:4px 10px;text-align:left;vertical-align:top}
th{background:var(--panel);cursor:pointer;user-select:none}td.num{text-align:right;font-variant-numeric:tabular-nums}
.tbl{overflow-x:auto}.pill{display:inline-block;padding:0 8px;border-radius:10px;font-size:12px;font-weight:600}
.pill.ok{color:var(--ok);background:#e6f4ea}.pill.warn{color:var(--warn);background:#fff4d6}
.pill.bad{color:var(--bad);background:#ffe9ea}.pill.muted{color:var(--muted);background:#eef0f3}
input.filter{padding:6px 10px;border:1px solid var(--line);border-radius:6px;font:inherit;width:280px;margin:6px 0}
.chart{margin:10px 0 18px;overflow-x:auto}code{background:var(--panel);padding:1px 4px;border-radius:4px}
a{color:var(--accent)}footer{color:var(--muted);font-size:12px;padding:16px 28px;border-top:1px solid var(--line)}
"""

JS = """
function aocTab(id){document.querySelectorAll('section').forEach(s=>s.classList.toggle('on',s.id===id));
document.querySelectorAll('nav button').forEach(b=>b.classList.toggle('on',b.dataset.t===id));
history.replaceState(null,'','#'+id);window.dispatchEvent(new Event('resize'));}
document.querySelectorAll('nav button').forEach(b=>b.addEventListener('click',()=>aocTab(b.dataset.t)));
aocTab((location.hash||'').slice(1)||document.querySelector('nav button').dataset.t);
document.querySelectorAll('table.sortable th').forEach((th,i)=>th.addEventListener('click',()=>{
const tb=th.closest('table').tBodies[0],rows=[...tb.rows],asc=th.dataset.asc!=='1';th.dataset.asc=asc?'1':'0';
const v=r=>{const t=r.cells[th.cellIndex].innerText.trim(),n=parseFloat(t);return isNaN(n)?t.toLowerCase():n};
rows.sort((a,b)=>{const x=v(a),y=v(b);return (x>y?1:x<y?-1:0)*(asc?1:-1)});rows.forEach(r=>tb.appendChild(r));}));
document.querySelectorAll('input.filter').forEach(inp=>inp.addEventListener('input',()=>{
const q=inp.value.toLowerCase(),tb=document.getElementById(inp.dataset.table).tBodies[0];
[...tb.rows].forEach(r=>r.style.display=r.innerText.toLowerCase().includes(q)?'':'none');}));
document.querySelectorAll('script[type="application/vnd.vegalite+json"]').forEach(s=>{
vegaEmbed('#'+s.dataset.target,JSON.parse(s.textContent),{actions:{export:true,source:false,compiled:false,editor:false}})
.catch(e=>{document.getElementById(s.dataset.target).textContent='Chart failed to render: '+e});});
"""


def vega_bundle() -> str:
    """Offline Vega + Vega-Lite + Vega-Embed bundle (assigns ``window.vegaEmbed``)."""
    import vl_convert as vlc

    try:
        from altair.utils._importers import vl_version_for_vl_convert
        version = vl_version_for_vl_convert()
    except Exception:  # pragma: no cover - fall back to vl-convert's default
        version = None
    return vlc.javascript_bundle(vl_version=version)


def _esc(x) -> str:
    return html.escape("" if x is None else str(x))


def _script_json(obj) -> str:
    """JSON safe to place inside a <script> element."""
    return json.dumps(obj, default=str).replace("<", "\\u003c").replace(">", "\\u003e").replace("&", "\\u0026")


def _fmt(v) -> str:
    if v is None or v is pd.NA or (isinstance(v, float) and pd.isna(v)):
        return ""
    if isinstance(v, float):
        return f"{v:.4g}"
    return str(v)


def table_html(df: pd.DataFrame, table_id: str, columns: Sequence[str] | None = None,
               filterable: bool = False, max_rows: int | None = None,
               status_col: str | None = "status",
               links: Mapping[str, Callable[[pd.Series], str | None]] | None = None) -> str:
    """Escaped, sortable HTML table. ``links`` maps column -> ``row -> href``."""
    if df is None or df.empty:
        return '<p class="note">No rows.</p>'
    cols = [c for c in (columns or df.columns) if c in df.columns]
    shown = df if max_rows is None else df.head(max_rows)
    out = []
    if filterable:
        out.append(f'<input class="filter" placeholder="Filter rows…" data-table="{_esc(table_id)}">')
    out.append(f'<div class="tbl"><table class="sortable" id="{_esc(table_id)}"><thead><tr>')
    out += [f"<th>{_esc(c)}</th>" for c in cols]
    out.append("</tr></thead><tbody>")
    for _, row in shown.iterrows():
        out.append("<tr>")
        for c in cols:
            v = row[c]
            text = _esc(_fmt(v))
            if status_col and c == status_col and text:
                text = f'<span class="pill {STATUS_CLASS.get(str(v), "muted")}">{text}</span>'
            elif links and c in links and text and (href := links[c](row)):
                text = f'<a href="{_esc(href)}">{text}</a>'
            num = isinstance(v, (int, float)) and not isinstance(v, bool)
            out.append(f'<td class="num">{text}</td>' if num else f"<td>{text}</td>")
        out.append("</tr>")
    out.append("</tbody></table></div>")
    if max_rows is not None and len(df) > max_rows:
        out.append(f'<p class="note">Showing {max_rows} of {len(df)} rows; see the CSV for all.</p>')
    return "".join(out)


def chart_html(chart_id: str, spec: dict | None, empty: str = "No data for this chart.") -> str:
    if not spec:
        return f'<p class="note">{_esc(empty)}</p>'
    chart_id = "chart-" + chart_id  # never collide with section ids
    return (f'<div class="chart" id="{_esc(chart_id)}"></div>'
            f'<script type="application/vnd.vegalite+json" data-target="{_esc(chart_id)}">'
            f"{_script_json(spec)}</script>")


def page(title: str, subtitle: str, tabs: Sequence[tuple[str, str, str]], bundle: str) -> str:
    """``tabs`` = [(id, label, html)]."""
    nav = "".join(f'<button data-t="{_esc(t)}">{_esc(label)}</button>' for t, label, _ in tabs)
    body = "".join(f'<section id="{_esc(t)}">{content}</section>' for t, _, content in tabs)
    return (
        "<!doctype html><html lang=\"en\"><head><meta charset=\"utf-8\">"
        "<meta name=\"viewport\" content=\"width=device-width, initial-scale=1\">"
        f"<title>{_esc(title)}</title><style>{CSS}</style>"
        f"<script>{bundle}</script></head><body>"
        f"<header><h1>{_esc(title)}</h1><div class=\"sub\">{subtitle}</div></header>"
        f"<nav>{nav}</nav><main>{body}</main>"
        f"<footer>Generated by AOC {_esc(__version__)}. Self-contained report: no data leaves this file.</footer>"
        f"<script>{JS}</script></body></html>"
    )


def _cards(items: Sequence[tuple[str, object]]) -> str:
    def card(k, v):
        text = _fmt(v) if v is not None else "–"
        cls = ' class="long"' if len(text) > 14 else ""
        return f'<div class="card"><b{cls} title="{_esc(text)}">{_esc(text)}</b><span>{_esc(k)}</span></div>'
    return '<div class="cards">' + "".join(card(k, v) for k, v in items) + "</div>"


def _status_alerts(status: pd.DataFrame) -> str:
    if status.empty:
        return '<div class="alert">No analysis status rows were found.</div>'
    bad = status[status["status"].isin(["failed", "invalid_output"])]
    partial = status[status["status"] == "partial"]
    out = []
    if not bad.empty:
        items = ", ".join(f"{r.method} P{r.partition_id} ({r.status})" for r in bad.itertuples())
        out.append(f'<div class="alert"><b>{len(bad)} {"analysis" if len(bad) == 1 else "analyses"} failed or produced unreadable output:</b> '
                   f"{_esc(items)}. These are <b>not</b> negative results; see the Status tab.</div>")
    if not partial.empty:
        items = ", ".join(f"{r.method} P{r.partition_id}" for r in partial.itertuples())
        out.append(f'<div class="alert warn"><b>Partial results:</b> {_esc(items)} '
                   "(some tested hypotheses have no p-value).</div>")
    if "hyphy_runtime" in status.columns:
        from .standard import TESTED_HYPHY_RUNTIMES
        rt = sorted({str(v) for v in status["hyphy_runtime"].dropna()} - set(TESTED_HYPHY_RUNTIMES))
        if rt:
            out.append(f'<div class="alert warn"><b>Untested HyPhy version:</b> results were produced by HyPhy '
                       f"{_esc(', '.join(rt))}; AOC parsers are validated against "
                       f"{_esc(', '.join(TESTED_HYPHY_RUNTIMES))}. Compare against a validated run with "
                       "<code>aoc compare-hyphy</code> before relying on them.</div>")
    return "".join(out)


def _sum_sig(status: pd.DataFrame, method: str):
    s = pd.to_numeric(status.loc[status["method"] == method, "n_significant"], errors="coerce")
    return None if s.dropna().empty else int(s.sum())


METHOD_NOTES = f"""
<p class="note">Significance threshold: <b>{LEGACY_ALPHA:g}</b>. FEL and MEME use Benjamini–Hochberg
q-values computed <b>within each GARD partition</b> (not across the gene). aBSREL uses HyPhy's
Holm–Bonferroni corrected p-values within each partition. Contrast-FEL uses raw p-values.
BUSTED-S-MH and RELAX are reported as p-values without a significance call.</p>
<p class="note">Coordinates: <code>partition_site</code> is the 1-based codon inside a partition (as
reported by HyPhy); <code>alignment_site</code> is the 1-based codon in the analysed codon alignment
(<code>*.RD.SA.codons.cln.fa</code>).</p>"""


# --------------------------------------------------------------------------- #
# Per-sample report
# --------------------------------------------------------------------------- #


def structure_tab_html(structure: Mapping) -> str:
    """``structure`` = {info: dict, evidence: DataFrame, links: {label: href}}."""
    info = dict(structure.get("info") or {})
    ev = structure.get("evidence")
    out = []
    ident = info.get("identity")
    cov = info.get("reference_coverage")
    if ident is not None and (ident < 0.9 or (cov is not None and cov < 0.5)):
        out.append('<div class="alert warn"><b>Check the structure mapping:</b> reference–structure identity '
                   f"{ident:.0%}, reference coverage {cov:.0%}. Residue correspondences may be unreliable.</div>")
    cards = [("Reference sequence", info.get("reference_sequence")), ("Reference residues", info.get("reference_residues"))]
    if "structure" in info:
        cards += [("Structure / chain", f"{info['structure']} / {info.get('chain')}"),
                  ("Aligned residues", info.get("aligned_pairs")),
                  ("Identity", f"{ident:.1%}" if ident is not None else None),
                  ("Reference coverage", f"{cov:.1%}" if cov is not None else None)]
    out.append(_cards(cards))
    links = structure.get("links") or {}
    if links:
        out.append("<ul>" + "".join(f'<li><a href="{_esc(h)}">{_esc(k)}</a></li>' for k, h in links.items()) + "</ul>")
    out.append('<p class="note"><code>reference_site</code> is the residue number in the reference sequence '
               "(alignment gaps skipped). The annotated PDB stores the maximum −log10 q (FEL, MEME) or p "
               "(Contrast-FEL) across methods in the B-factor column; residues without data have 0.</p>")
    if ev is not None and not ev.empty:
        called = ev[ev["call"].notna()]
        cols = [c for c in ("alignment_site", "reference_site", "reference_aa", "pdb_chain", "pdb_residue",
                            "pdb_aa", "call", "methods", "max_neg_log10") if c in ev.columns]
        out.append("<h3>Residues with significant calls</h3>" + table_html(called, "structure-sig", cols,
                                                                           filterable=True, status_col=None))
        out.append("<h3>All mapped residues</h3>" + table_html(ev, "structure-all", cols, filterable=True,
                                                               max_rows=3000, status_col=None))
    return "".join(out)


MOLSTAR_VERSION = "5.13.1"


def structure_viewer_html(sample: str, pdb_text: str, evidence: pd.DataFrame | None = None) -> str:
    """Standalone Mol* page. Unlike the reports it loads Mol* from a pinned CDN (needs internet)."""
    from .structure import CALL_COLORS

    cdn = f"https://cdn.jsdelivr.net/npm/molstar@{MOLSTAR_VERSION}/build/viewer"
    rows = ""
    if evidence is not None and not evidence.empty:
        called = evidence[evidence["call"].notna() & evidence["pdb_residue"].notna()]
        rows = "".join(
            f'<tr><td>{_esc(r.pdb_residue)}</td><td>{_esc(r.pdb_aa)}</td><td>{_esc(_fmt(r.reference_site))}</td>'
            f'<td><span class="sw" style="background:{CALL_COLORS.get(r.call, "#999")}"></span>{_esc(r.call)}</td>'
            f"<td>{_esc(r.methods)}</td></tr>" for r in called.itertuples())
    legend = "".join(f'<li><span class="sw" style="background:{c}"></span>{_esc(k)}</li>' for k, c in CALL_COLORS.items())
    pdb_safe = pdb_text.replace("</", "<\\/")
    return f"""<!doctype html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>AOC structure: {_esc(sample)}</title>
<link rel="stylesheet" href="{cdn}/molstar.css">
<script src="{cdn}/molstar.js"></script>
<style>body{{margin:0;font:13px/1.45 system-ui,-apple-system,"Segoe UI",Roboto,sans-serif;color:#1d2330}}
header{{height:52px;padding:8px 16px;border-bottom:1px solid #e3e7ee;box-sizing:border-box}}
header b{{font-size:16px}}#app{{position:absolute;left:0;right:360px;top:52px;bottom:0}}
aside{{position:absolute;right:0;width:360px;top:52px;bottom:0;overflow:auto;padding:10px 14px;box-sizing:border-box;
border-left:1px solid #e3e7ee}}table{{border-collapse:collapse;width:100%;font-size:12px}}
td,th{{border-bottom:1px solid #eee;padding:3px 6px;text-align:left}}.sw{{display:inline-block;width:10px;height:10px;
border-radius:2px;margin-right:6px}}ul{{list-style:none;padding:0}}.note{{color:#5f6b7a}}</style></head><body>
<header><b>AOC structure view: {_esc(sample)}</b> &nbsp;<span class="note">Mol* {MOLSTAR_VERSION} loaded from
cdn.jsdelivr.net. Your structure stays in this file and is not uploaded.</span></header>
<div id="app"></div>
<aside><p class="note">Coloured by B-factor = max −log10 q/p across site methods (blue: weak, red: strong evidence;
threshold {LEGACY_ALPHA:g} ≈ {-math.log10(LEGACY_ALPHA):.1f}). Significant calls:</p>
<ul>{legend}</ul><table><thead><tr><th>PDB</th><th>aa</th><th>ref</th><th>call</th><th>methods</th></tr></thead>
<tbody>{rows}</tbody></table></aside>
<script id="aoc-pdb" type="text/plain">{pdb_safe}</script>
<script>
molstar.Viewer.create('app', {{layoutIsExpanded:false, layoutShowControls:false, layoutShowSequence:true,
  layoutShowLog:false, layoutShowLeftPanel:false, viewportShowExpand:false}}).then(async (viewer) => {{
  const plugin = viewer.plugin;
  const data = await plugin.builders.data.rawData({{data: document.getElementById('aoc-pdb').textContent, label: 'AOC'}});
  const traj = await plugin.builders.structure.parseTrajectory(data, 'pdb');
  await plugin.builders.structure.hierarchy.applyPreset(traj, 'default',
    {{representationPresetParams: {{theme: {{globalName: 'uncertainty'}}}}}});
  plugin.managers.camera.reset();
  window.aocViewer = viewer;
}}).catch(e => {{ document.getElementById('app').textContent = 'Mol* failed to load (offline?): ' + e; }});
</script></body></html>"""


def sample_report_html(
    sample: str,
    tables: Mapping[str, pd.DataFrame],
    specs: Mapping[str, dict | None],
    retention: pd.DataFrame | None = None,
    gard_summary: Mapping | None = None,
    software: Mapping | None = None,
    downloads: Mapping[str, str] | None = None,
    bundle: str = "",
    structure: Mapping | None = None,
) -> str:
    sites = tables["site_selection"]
    branches = tables["branch_selection"]
    genes = tables["gene_selection"]
    parts = tables["partition_metadata"]
    status = tables["analysis_status"]
    sequence = parts["sequence_id"].iloc[0] if not parts.empty else None

    n_seq = None
    n_codons = int(parts["n_codons"].sum()) if not parts.empty else None
    if retention is not None and not retention.empty:
        dedup = retention[retention["stage"] == "deduplicated"]
        n_seq = int(dedup["n_sequences"].iloc[0]) if not dedup.empty else None
    methods_run = sorted(set(status.loc[~status["status"].isin(["skipped"]), "method"])) if not status.empty else []

    overview = _status_alerts(status) + _cards([
        ("Sequences analysed", n_seq), ("Codon sites", n_codons),
        ("GARD partitions", len(parts) if not parts.empty else None),
        ("Methods run", len(methods_run)),
        ("FEL sites (q ≤ %g)" % LEGACY_ALPHA, _sum_sig(status, "FEL")),
        ("MEME sites (q ≤ %g)" % LEGACY_ALPHA, _sum_sig(status, "MEME")),
        ("Contrast-FEL sites (p ≤ %g)" % LEGACY_ALPHA, _sum_sig(status, "CFEL")),
        ("aBSREL branches (corr. p ≤ %g)" % LEGACY_ALPHA, _sum_sig(status, "ABSREL")),
    ]) + '<p class="note">Site-level and branch-level counts are different quantities and are summed over partitions. “–” means the method was skipped or produced no call.</p>' + METHOD_NOTES

    sig_sites = sites[sites["significant"].astype(str) == "True"] if not sites.empty else sites
    landscape = (chart_html("landscape", specs.get("landscape"), "No site-level results.")
                 + "<h3>Significant sites</h3>"
                 + table_html(sig_sites, "sig-sites", ["method", "partition_id", "partition_site", "alignment_site",
                                                       "alpha", "beta", "omega", "branches_under_selection",
                                                       "p_value", "q_value", "selection"], filterable=True)
                 + "<h3>All sites</h3>"
                 + table_html(sites, "all-sites", ["method", "partition_id", "partition_site", "alignment_site",
                                                   "alpha", "beta", "omega", "p_value", "q_value", "significant"],
                              filterable=True, max_rows=2000))

    branch_tab = (chart_html("branches", specs.get("branches"), "No aBSREL results.")
                  + table_html(branches, "branch-table", ["partition_id", "branch_id", "branch_set", "rate_classes",
                                                          "omega_max", "p_value", "q_value", "significant"],
                               filterable=True))

    gene_tab = (table_html(genes, "gene-table", ["method", "partition_id", "lrt", "p_value", "k",
                                                 "selection_shift", "tested_branches", "background_branches"])
                + '<p class="note">RELAX k &gt; 1 indicates intensified and k &lt; 1 relaxed selection on Test '
                  "relative to Background branches.</p>")

    gard_html = ""
    if gard_summary:
        gard_html = _cards([(k, v) for k, v in gard_summary.items() if not isinstance(v, (list, dict))])
        imp = gard_summary.get("improvements")
        if imp:
            gard_html += "<h3>GARD model improvements</h3>" + table_html(pd.DataFrame(imp), "gard-imp", status_col=None)
    recomb = (gard_html + "<h3>Codon-aligned partitions</h3>"
              + table_html(parts, "parts", ["partition_id", "start_nt", "end_nt", "length_nt", "n_codons",
                                            "first_alignment_site", "last_alignment_site"])
              + '<p class="note">GARD breakpoints are trimmed to whole codons; each partition is analysed with its '
                "own tree.</p>")

    qc = (chart_html("retention", specs.get("retention"), "No retention data.")
          + (table_html(retention, "retention-table", ["order", "stage", "description", "n_sequences",
                                                       "alignment_codons", "file"], status_col=None)
             if retention is not None else ""))

    status_tab = (_status_alerts(status) + table_html(
        status, "status-table", ["method", "partition_id", "status", "message", "method_version", "n_tested",
                                 "n_significant", "significance_basis", "threshold", "correction_scope",
                                 "source_file"], filterable=True)
        + '<p class="note"><b>failed</b>: the result file is missing. <b>invalid_output</b>: the file could not '
          "be parsed. <b>skipped</b>: the method was not applicable (e.g. no Test branches). None of these "
          "are evidence of absence of selection.</p>")

    prov = ""
    if software:
        rows = [{"component": "aoc", "version": software.get("aoc")},
                {"component": "python", "version": software.get("python")}]
        rows += [{"component": f"{k} (conda)", "version": v} for k, v in (software.get("conda_packages") or {}).items()]
        rows += [{"component": f"{k} (python)", "version": v} for k, v in (software.get("python_packages") or {}).items()]
        rows += [{"component": f"{k} (path)", "version": v} for k, v in (software.get("executables") or {}).items()]
        prov += "<h3>Software</h3>" + table_html(pd.DataFrame(rows), "software", status_col=None)
    if downloads:
        prov += "<h3>Data files</h3><ul>" + "".join(
            f'<li><a href="{_esc(href)}">{_esc(name)}</a></li>' for name, href in downloads.items()) + "</ul>"
    prov += METHOD_NOTES

    tabs = [("overview", "Overview", overview), ("landscape", "Landscape", landscape),
            ("branches", "Branches", branch_tab), ("gene", "Gene-wide", gene_tab)]
    if structure:
        tabs.append(("structure", "Structure", structure_tab_html(structure)))
    tabs += [("recombination", "Recombination", recomb), ("qc", "QC", qc),
             ("status", "Status", status_tab), ("provenance", "Provenance", prov)]
    subtitle = f"Sequence set <b>{_esc(sequence)}</b> · AOC {_esc(__version__)}"
    return page(f"AOC report: {sample}", subtitle, tabs, bundle)


# --------------------------------------------------------------------------- #
# Project index
# --------------------------------------------------------------------------- #


def project_summary(status: pd.DataFrame, gene: pd.DataFrame) -> pd.DataFrame:
    """One row per sample with significance counts and problem flags."""
    rows = []
    for sample, s in status.groupby("sample_id", sort=True):
        g = gene[gene["sample_id"] == sample] if not gene.empty else gene
        def min_p(method):
            if g.empty:
                return None
            v = pd.to_numeric(g.loc[g["method"] == method, "p_value"], errors="coerce").dropna()
            return None if v.empty else float(v.min())
        rows.append({
            "sample_id": sample,
            "sequence_id": s["sequence_id"].iloc[0],
            "partitions": s["partition_id"].nunique(),
            "FEL_sites": _sum_sig(s, "FEL"),
            "MEME_sites": _sum_sig(s, "MEME"),
            "CFEL_sites": _sum_sig(s, "CFEL"),
            "ABSREL_branches": _sum_sig(s, "ABSREL"),
            "BUSTEDS_MH_min_p": min_p("BUSTEDS-MH"),
            "RELAX_min_p": min_p("RELAX"),
            "problems": int(s["status"].isin(["failed", "invalid_output", "partial"]).sum()),
        })
    return pd.DataFrame(rows)


def project_index_html(summary: pd.DataFrame, status: pd.DataFrame, heatmap: dict | None,
                       report_links: Mapping[str, str], bundle: str = "") -> str:
    df = summary.copy()
    df.insert(1, "report", df["sample_id"].map(lambda s: "open" if s in report_links else ""))
    rows_html = table_html(df, "samples", filterable=True, status_col=None,
                           links={"report": lambda r: report_links.get(r["sample_id"])})
    problems = status[status["status"].isin(["failed", "invalid_output", "partial"])]
    alerts = ""
    if not problems.empty:
        alerts = (f'<div class="alert"><b>{len(problems)} {"analysis" if len(problems) == 1 else "analyses"}</b> failed, were unreadable or partial. '
                  "They are not negative results; see each sample's Status tab.</div>")
    overview = (alerts + _cards([("Samples", len(summary)),
                                 ("Sequence sets", summary["sequence_id"].nunique() if not summary.empty else 0),
                                 ("Analyses", len(status)), ("Problems", len(problems))])
                + chart_html("heatmap", heatmap, "No results.") + rows_html + METHOD_NOTES)
    tabs = [("samples", "Samples", overview),
            ("status", "Status", table_html(status, "status-all", ["sample_id", "method", "partition_id", "status",
                                                                   "message", "n_tested", "n_significant"],
                                            filterable=True))]
    return page("AOC project index", f"{len(summary)} sample(s) · AOC {_esc(__version__)}", tabs, bundle)


# --------------------------------------------------------------------------- #
# File-level entry points used by the workflow and ``aoc report``
# --------------------------------------------------------------------------- #


def _read_json_or_none(path):
    if not path or not os.path.exists(path):
        return None
    try:
        with open(path) as fh:
            return json.load(fh)
    except (OSError, json.JSONDecodeError):
        return None


def write_sample_report(sample: str, standard_dir: str, out_html: str, out_spec: str,
                        retention_csv: str | None = None, gard_json: str | None = None,
                        software_json: str | None = None, bundle: str | None = None,
                        structure_dir: str | None = None) -> None:
    from . import atlas
    from .gard import gard_summary
    from .standard import read_standard_tables, standard_table_paths
    from .utils import write_text

    tables = read_standard_tables(standard_dir)
    retention = pd.read_csv(retention_csv) if retention_csv and os.path.exists(retention_csv) else None
    sites, parts, branches = tables["site_selection"], tables["partition_metadata"], tables["branch_selection"]

    specs: dict[str, dict | None] = {"landscape": None, "branches": None, "retention": None}
    if not sites.empty:
        specs["landscape"] = atlas.spec(atlas.landscape_chart(sites, parts, sample))
    if not branches.empty:
        specs["branches"] = atlas.spec(atlas.branch_chart(branches, sample))
    if retention is not None and not retention.empty:
        specs["retention"] = atlas.spec(atlas.retention_chart(retention, str(retention["sequence_id"].iloc[0])))

    gard = _read_json_or_none(gard_json)
    report_dir = os.path.dirname(out_html)
    downloads = {f"{name}.csv": os.path.relpath(path, report_dir)
                 for name, path in standard_table_paths(standard_dir).items()}
    downloads["landscape.vl.json (Vega-Lite spec)"] = os.path.relpath(out_spec, report_dir)

    structure = None
    if structure_dir and os.path.exists(os.path.join(structure_dir, "residue_evidence.csv")):
        ev = pd.read_csv(os.path.join(structure_dir, "residue_evidence.csv"),
                         dtype={"pdb_residue": "string", "pdb_chain": "string"})
        links = {}
        for name, label in (("residue_map.csv", "residue_map.csv (alignment → reference → PDB)"),
                            ("residue_evidence.csv", "residue_evidence.csv"),
                            ("annotated.pdb", "annotated.pdb (B-factor = evidence)"),
                            ("selection.cxc", "selection.cxc (ChimeraX)"),
                            ("selection.pml", "selection.pml (PyMOL)")):
            path = os.path.join(structure_dir, name)
            if os.path.exists(path):
                links[label] = os.path.relpath(path, report_dir)
        pdb = os.path.join(structure_dir, "annotated.pdb")
        if os.path.exists(pdb):
            viewer = os.path.join(report_dir, "structure.html")
            with open(pdb) as fh:
                write_text(viewer, structure_viewer_html(sample, fh.read(), ev))
            links = {"Interactive 3D view (Mol*, needs internet)": "structure.html", **links}
        structure = {"info": _read_json_or_none(os.path.join(structure_dir, "structure_info.json")),
                     "evidence": ev, "links": links}

    write_text(out_spec, json.dumps(specs["landscape"] or {}, indent=1, default=str))
    write_text(out_html, sample_report_html(
        sample, tables, specs, retention=retention,
        gard_summary=gard_summary(gard) if gard else None,
        software=_read_json_or_none(software_json), downloads=downloads,
        bundle=vega_bundle() if bundle is None else bundle, structure=structure))


def write_project_index(standard_dirs: Mapping[str, str], report_paths: Mapping[str, str],
                        out_html: str, out_dir: str, bundle: str | None = None) -> None:
    """Concatenate standardized tables across samples and write the index page."""
    from . import atlas
    from .standard import concat_standard_tables
    from .utils import write_csv, write_text

    tables = concat_standard_tables(standard_dirs.values())
    for name, df in tables.items():
        write_csv(df, os.path.join(out_dir, f"{name}.csv"))
    summary = project_summary(tables["analysis_status"], tables["gene_selection"])
    write_csv(summary, os.path.join(out_dir, "project_summary.csv"))
    status = tables["analysis_status"]
    heat = atlas.spec(atlas.project_heatmap(status)) if not status.empty else None
    index_dir = os.path.dirname(out_html)
    links = {s: os.path.relpath(p, index_dir) for s, p in report_paths.items()}
    write_text(out_html, project_index_html(summary, status, heat, links,
                                            bundle=vega_bundle() if bundle is None else bundle))


# --------------------------------------------------------------------------- #
# HyPhy comparison and cohort pages (AOC 2.1)
# --------------------------------------------------------------------------- #


def comparison_html(res: Mapping[str, pd.DataFrame], dir_a: str, dir_b: str, bundle: str = "") -> str:
    from . import atlas

    summary, sites, parts, status = res["summary"], res["sites"], res["partitions"], res["status"]
    runtimes = lambda col: ", ".join(sorted({str(v) for v in status[col].dropna()})) or "unknown"  # noqa: E731
    n_diff_parts = int((~parts["same_span"]).sum()) if not parts.empty else 0
    n_status = int(status["status_changed"].sum()) if not status.empty else 0
    gained = int(pd.to_numeric(summary.get("gained"), errors="coerce").fillna(0).sum()) if not summary.empty else 0
    lost = int(pd.to_numeric(summary.get("lost"), errors="coerce").fillna(0).sum()) if not summary.empty else 0
    alerts = ""
    if n_diff_parts:
        alerts += (f'<div class="alert warn"><b>{n_diff_parts} partition(s) differ</b> between runs (GARD is '
                   "stochastic). Sites are still matched on alignment codons, but q-values are partition-scoped "
                   "and branch/gene results in those partitions are not compared.</div>")
    if n_status:
        alerts += f'<div class="alert"><b>{n_status} analyses changed status</b> (see the Status tab).</div>'
    overview = (alerts + _cards([("Run A HyPhy", runtimes("hyphy_runtime_a")), ("Run B HyPhy", runtimes("hyphy_runtime_b")),
                                 ("Site/branch calls gained", gained), ("Site/branch calls lost", lost),
                                 ("Partitions differing", n_diff_parts), ("Status changes", n_status)])
                + f'<p class="note">A = <code>{_esc(dir_a)}</code>; B = <code>{_esc(dir_b)}</code>.</p>'
                + table_html(summary, "cmp-summary", status_col=None)
                + chart_html("cmp-scatter", atlas.spec(atlas.comparison_scatter(sites)) if not sites.empty else None))
    changed = sites[sites.get("call_change", pd.Series(dtype=str)).isin(["gained", "lost"])] if not sites.empty else sites
    tabs = [("overview", "Overview", overview),
            ("sites", "Changed calls", table_html(changed, "cmp-changed", status_col=None, filterable=True)),
            ("partitions", "Partitions", table_html(parts, "cmp-parts", status_col=None)),
            ("status", "Status", table_html(status, "cmp-status", status_col=None, filterable=True))]
    return page("AOC HyPhy comparison", "Same samples, two result sets", tabs, bundle)


def cohort_html(summary: pd.DataFrame, conc: pd.DataFrame, t: Mapping[str, pd.DataFrame],
                results_dirs: Sequence[str], bundle: str = "") -> str:
    from . import atlas

    status, sites = t["analysis_status"], t["site_selection"]
    problems = int(status["status"].isin(["failed", "invalid_output", "partial"]).sum()) if not status.empty else 0
    alerts = (f'<div class="alert"><b>{problems} analyses</b> failed, were unreadable or partial; they are excluded '
              "from rates, not counted as zero.</div>" if problems else "")
    overview = (alerts + _cards([("Genes / samples", len(summary)), ("Result sets", len(results_dirs)),
                                 ("Codons", int(pd.to_numeric(summary.get("codons"), errors="coerce").sum())
                                  if not summary.empty else 0),
                                 ("Significant codons (any site method)", len(conc)),
                                 ("Problem analyses", problems)])
                + chart_html("rates", atlas.spec(atlas.cohort_rates_chart(summary)) if not summary.empty else None)
                + chart_html("concordance", atlas.spec(atlas.concordance_chart(conc)) if not conc.empty else None,
                             "No significant codons.")
                + chart_html("omega", atlas.spec(atlas.omega_distribution_chart(sites))
                             if not sites.empty and (sites["method"] == "FEL").any() else None, "No FEL results.")
                + METHOD_NOTES)
    tabs = [("overview", "Overview", overview),
            ("genes", "Genes", table_html(summary, "genes", filterable=True, status_col=None)),
            ("concordance", "Concordance", table_html(conc, "conc", filterable=True, status_col=None, max_rows=5000)),
            ("status", "Status", table_html(status, "cohort-status", ["run", "sample_id", "method", "partition_id",
                                                                      "status", "message", "hyphy_runtime"],
                                            filterable=True))]
    return page("AOC cohort atlas", f"{len(summary)} gene(s) from {len(results_dirs)} result set(s) · AOC "
                f"{_esc(__version__)}", tabs, bundle)
