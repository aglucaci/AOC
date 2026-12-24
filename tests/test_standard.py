"""AOC 2.0 standardized outputs, QC, provenance and reports.

Uses the same tiny fixtures as ``test_regression_tiny.py`` (partitions 2 and
3 of the BDNF run; nucleotide starts 402 and 480 in the analysed alignment).
"""

import json
import shutil
from pathlib import Path

import pandas as pd
import pytest

from aoc import cli, provenance, qc, report, standard
from aoc.standard import Status

FIX = Path(__file__).parent / "fixtures" / "tiny"
MANIFEST = {
    "sequence": "tiny",
    "parts": [
        {"part": 2, "start0": 402, "end_excl": 480},
        {"part": 3, "start0": 480, "end_excl": 1089},
    ],
}


def _paths(root: Path) -> dict:
    return {(int(p["part"]), m): str(root / f"part{p['part']}" / f"{m}.json")
            for p in MANIFEST["parts"] for m in standard.METHODS}


@pytest.fixture
def selection(tmp_path) -> Path:
    dst = tmp_path / "selection"
    shutil.copytree(FIX / "selection", dst)
    return dst


@pytest.fixture
def tables(selection):
    return standard.build_standard_tables("tiny", MANIFEST, _paths(selection))


def _status(tables, method, part):
    s = tables["analysis_status"]
    return s[(s.method == method) & (s.partition_id == part)].iloc[0]


# --------------------------------------------------------------------------- #
# Coordinates
# --------------------------------------------------------------------------- #

def test_alignment_site_mapping():
    assert standard.alignment_site(0, 1) == 1
    assert standard.alignment_site(402, 1) == 135
    assert standard.alignment_site(480, 203) == 363


@pytest.mark.parametrize("start0,site", [(401, 1), (0, 0)])
def test_alignment_site_rejects_bad_coordinates(start0, site):
    with pytest.raises(ValueError):
        standard.alignment_site(start0, site)


def test_partition_metadata_coordinates():
    df = standard.partition_metadata(MANIFEST, "tiny")
    assert df[["partition_id", "start_nt", "end_nt", "n_codons",
               "first_alignment_site", "last_alignment_site"]].values.tolist() == [
        [2, 403, 480, 26, 135, 160],
        [3, 481, 1089, 203, 161, 363],
    ]


def test_site_coordinates_are_contiguous(tables):
    sites = tables["site_selection"]
    fel = sites[sites.method == "FEL"].sort_values("alignment_site")
    assert fel["alignment_site"].tolist() == list(range(135, 364))


# --------------------------------------------------------------------------- #
# Agreement with the legacy (1.8) tables
# --------------------------------------------------------------------------- #

@pytest.mark.parametrize("method", ["FEL", "MEME"])
@pytest.mark.parametrize("part", [2, 3])
def test_site_values_match_legacy_tables(tables, method, part):
    legacy = pd.read_csv(FIX / "expected" / f"tiny.part{part}.AOC.{method}_Results.csv")
    sites = tables["site_selection"]
    new = sites[(sites.method == method) & (sites.partition_id == part)].reset_index(drop=True)
    assert new["partition_site"].tolist() == legacy["CodonSite"].tolist()
    pd.testing.assert_series_equal(new["p_value"].astype(float), legacy["p-value"], check_names=False)
    pd.testing.assert_series_equal(new["q_value"].astype(float), legacy["adjusted_p-value"], check_names=False)


def test_significance_counts_match_legacy_overview(tables):
    legacy = pd.read_csv(FIX / "expected" / "tiny.selection_overview.part2-3.csv")
    for row in legacy.itertuples():
        method = {"ABSREL": "ABSREL"}.get(row.method, row.method)
        if row.metric.startswith("significant"):
            assert int(_status(tables, method, int(row.partition)).n_significant) == int(float(row.value))


def test_fel_selection_direction(tables):
    sites = tables["site_selection"]
    sig = sites[(sites.method == "FEL") & (sites.significant == True)]  # noqa: E712
    assert len(sig) == 9
    assert set(sig.selection) == {"pervasive_negative"}
    assert (sig.beta < sig.alpha).all()


def test_absrel_uses_uncorrected_p_value(tables):
    # Legacy absrel_table reads "P-value", which HyPhy 2.5 aBSREL does not
    # write, so its "Raw P-value" column is empty. The standardized table reads
    # "Uncorrected P-value".
    br = tables["branch_selection"]
    assert br["p_value"].notna().all()
    assert br["q_value"].notna().all()


# --------------------------------------------------------------------------- #
# Explicit analysis states: missing / unreadable is never "no significant"
# --------------------------------------------------------------------------- #

def test_status_values(tables):
    assert _status(tables, "FEL", 3).status == Status.SUCCESS.value
    assert _status(tables, "FEL", 2).status == Status.NO_SIGNIFICANT.value
    assert _status(tables, "RELAX", 2).status == Status.SKIPPED.value
    assert _status(tables, "CFEL", 3).status == Status.SKIPPED.value
    assert _status(tables, "BUSTEDS-MH", 2).status == Status.SUCCESS.value
    assert pd.isna(_status(tables, "BUSTEDS-MH", 2).n_significant)


def test_missing_file_is_failed_not_negative(selection):
    (selection / "part3" / "MEME.json").unlink()
    t = standard.build_standard_tables("tiny", MANIFEST, _paths(selection))
    st = _status(t, "MEME", 3)
    assert st.status == Status.FAILED.value
    assert pd.isna(st.n_significant)
    sites = t["site_selection"]
    assert sites[(sites.method == "MEME") & (sites.partition_id == 3)].empty


def test_partition_without_path_is_failed(selection):
    paths = _paths(selection)
    del paths[(2, "FEL")]
    t = standard.build_standard_tables("tiny", MANIFEST, paths)
    assert _status(t, "FEL", 2).status == Status.FAILED.value


@pytest.mark.parametrize("content", ["{not json", "[]", json.dumps({"MLE": {}})])
def test_unreadable_or_malformed_is_invalid_output(selection, content):
    (selection / "part3" / "FEL.json").write_text(content)
    t = standard.build_standard_tables("tiny", MANIFEST, _paths(selection))
    st = _status(t, "FEL", 3)
    assert st.status == Status.INVALID_OUTPUT.value
    assert pd.isna(st.n_significant)


def test_missing_p_value_is_partial(selection):
    path = selection / "part3" / "BUSTEDS-MH.json"
    data = json.loads(path.read_text())
    data["test results"].pop("p-value")
    path.write_text(json.dumps(data))
    t = standard.build_standard_tables("tiny", MANIFEST, _paths(selection))
    assert _status(t, "BUSTEDS-MH", 3).status == Status.PARTIAL.value


def test_relax_gene_row():
    row = standard.gene_row("RELAX", {"test results": {"LRT": 4.2, "p-value": 0.04,
                                                       standard.K_KEY: 0.5}})
    assert row["k"] == 0.5 and row["selection_shift"] == "relaxed" and row["p_value"] == 0.04


def test_tables_have_declared_columns(tables):
    for name, df in tables.items():
        assert list(df.columns) == standard.COLUMNS[name]


def test_write_and_concat_roundtrip(tables, tmp_path):
    d = tmp_path / "standard"
    for name, path in standard.standard_table_paths(d).items():
        d.mkdir(exist_ok=True)
        tables[name].to_csv(path, index=False)
    out = standard.concat_standard_tables([d, d])
    assert len(out["site_selection"]) == 2 * len(tables["site_selection"])


# --------------------------------------------------------------------------- #
# QC, provenance
# --------------------------------------------------------------------------- #

def test_sequence_retention(tmp_path):
    files = []
    for i, n in enumerate([5, 5, 5, 4, 3, 2]):
        f = tmp_path / f"s{i}.fa"
        f.write_text("".join(f">s{j}\nATGAAA\nCCC\n" for j in range(n)))
        files.append(str(f))
    df = qc.sequence_retention("x", files)
    assert df["n_sequences"].tolist() == [5, 5, 5, 4, 3, 2]
    assert pd.isna(df["alignment_codons"].iloc[0]) and df["alignment_codons"].iloc[1] == 3
    with pytest.raises(ValueError):
        qc.sequence_retention("x", files[:2])


def test_input_checksums(tmp_path):
    f = tmp_path / "a.txt"
    f.write_text("abc")
    rows = {r["path"]: r for r in provenance.input_checksums([str(f), str(tmp_path / "missing")])}
    assert rows[str(tmp_path / "missing")]["sha256"] is None
    assert rows[str(f)]["sha256"] == "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"


def test_conda_package_versions(tmp_path):
    meta = tmp_path / "conda-meta"
    meta.mkdir()
    (meta / "hyphy-2.5.74-h1_0.json").write_text(json.dumps({"name": "hyphy", "version": "2.5.74", "build": "h1_0"}))
    (meta / "hyphy-extra-1.0-0.json").write_text(json.dumps({"name": "hyphy-extra", "version": "1.0", "build": "0"}))
    v = provenance.conda_package_versions(tmp_path, ["hyphy", "tn93"])
    assert v == {"hyphy": "2.5.74=h1_0", "tn93": None}


def test_run_manifest_records_statistics():
    m = provenance.run_manifest({"outdir": "r"}, ["a"], Path(__file__).parent)
    assert m["statistics"]["alpha"] == 0.10 and m["samples"] == ["a"]


# --------------------------------------------------------------------------- #
# Reports
# --------------------------------------------------------------------------- #

def _write_tables(tables, d: Path):
    d.mkdir(parents=True, exist_ok=True)
    for name, path in standard.standard_table_paths(d).items():
        tables[name].to_csv(path, index=False)


def test_sample_report_is_self_contained_and_escaped(tables, tmp_path):
    sample = "tiny<script>alert(1)</script>"
    std = tmp_path / "s" / "standard"
    _write_tables(tables, std)
    html_path, spec_path = tmp_path / "s" / "report" / "index.html", tmp_path / "s" / "report" / "landscape.vl.json"
    report.write_sample_report(sample, str(std), str(html_path), str(spec_path), bundle="/*bundle*/")
    html = html_path.read_text()
    assert "<script>alert(1)" not in html
    assert "tiny&lt;script&gt;" in html
    for tab in ["overview", "landscape", "branches", "gene", "recombination", "qc", "status", "provenance"]:
        assert f'<section id="{tab}">' in html
    assert 'id="chart-landscape"' in html and "http://" not in html.replace("http://www.w3.org", "")
    spec = json.loads(spec_path.read_text())
    assert "vconcat" in spec and spec["$schema"].startswith("https://vega.github.io/schema/vega-lite/")


def test_report_flags_failed_analyses(selection, tmp_path):
    (selection / "part3" / "MEME.json").unlink()
    t = standard.build_standard_tables("tiny", MANIFEST, _paths(selection))
    std = tmp_path / "standard"
    _write_tables(t, std)
    out = tmp_path / "r" / "index.html"
    report.write_sample_report("tiny", str(std), str(out), str(tmp_path / "r" / "l.json"), bundle="")
    assert "not</b> negative results" in out.read_text()


def test_project_index(tables, tmp_path):
    std = tmp_path / "tiny" / "standard"
    _write_tables(tables, std)
    out = tmp_path / "index.html"
    report.write_project_index({"tiny": str(std)}, {"tiny": str(tmp_path / "tiny" / "report" / "index.html")},
                               str(out), str(tmp_path / "standard"), bundle="")
    html = out.read_text()
    assert 'href="tiny/report/index.html"' in html
    summary = pd.read_csv(tmp_path / "standard" / "project_summary.csv")
    assert summary.loc[0, "FEL_sites"] == 9 and summary.loc[0, "problems"] == 0


def test_vega_bundle_is_offline():
    js = report.vega_bundle()
    assert "vegaEmbed" in js and len(js) > 100_000


# --------------------------------------------------------------------------- #
# CLI
# --------------------------------------------------------------------------- #

def test_report_command_only_allows_report_rules():
    from types import SimpleNamespace
    args = SimpleNamespace(samples="s.csv", outdir="out", cores=None, profile=None, dry_run=False)
    cmd = cli.build_report_command(args, [])
    i = cmd.index("--allowed-rules")
    assert cmd[i - 1] == "out/index.html"  # target before nargs option
    assert cmd[i + 1: i + 1 + len(cli.REPORT_RULES)] == cli.REPORT_RULES
    f = cmd.index("--forcerun")
    assert cmd[f + 1: f + 1 + len(cli.REPORT_RULES)] == cli.REPORT_RULES
    assert cmd[cmd.index("--rerun-triggers") + 1] == "mtime"
    assert cmd.index("--rerun-triggers") < cmd.index("--config")
