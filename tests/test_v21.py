"""AOC 2.1: HyPhy version awareness, run comparison, structure mapping, cohort."""

import json
import shutil
from pathlib import Path

import pandas as pd
import pytest

from aoc import cli, cohort, compare, report, standard, structure
from aoc.samples import load_sample_sheet, structure_spec

FIX = Path(__file__).parent / "fixtures"
TINY = FIX / "tiny"
PDB = FIX / "structure" / "synthetic_tiny_ca.pdb"
MANIFEST = {"sequence": "tiny", "parts": [{"part": 2, "start0": 402, "end_excl": 480},
                                          {"part": 3, "start0": 480, "end_excl": 1089}]}


def _paths(root: Path) -> dict:
    return {(p["part"], m): str(root / f"part{p['part']}" / f"{m}.json")
            for p in MANIFEST["parts"] for m in standard.METHODS}


def _results(tmp_path: Path, name: str, mutate=None, manifest=MANIFEST) -> Path:
    """A minimal results dir (selection JSONs + project-level standard tables)."""
    res = tmp_path / name
    sel = res / "selection"
    shutil.copytree(TINY / "selection", sel)
    if mutate:
        mutate(sel)
    t = standard.build_standard_tables("tiny", manifest, _paths(sel))
    for n, p in standard.standard_table_paths(res / "standard").items():
        (res / "standard").mkdir(exist_ok=True)
        t[n].to_csv(p, index=False)
    return res


def _set_runtime(sel: Path, runtime: str):
    for f in sel.glob("part*/*.json"):
        d = json.loads(f.read_text())
        if not d.get("skipped"):
            d["runtime"] = runtime
            f.write_text(json.dumps(d))


def _fel_pvalue(sel: Path, part: int, site: int, p: float):
    f = sel / f"part{part}" / "FEL.json"
    d = json.loads(f.read_text())
    h = [x[0] for x in d["MLE"]["headers"]]
    d["MLE"]["content"]["0"][site - 1][h.index("p-value")] = p
    f.write_text(json.dumps(d))


# --------------------------------------------------------------------------- #
# HyPhy version awareness
# --------------------------------------------------------------------------- #

def test_runtime_recorded_without_warning_for_tested_version(tmp_path):
    res = _results(tmp_path, "a", lambda s: _set_runtime(s, "2.5.74"))
    st = pd.read_csv(res / "standard" / "analysis_status.csv")
    ran = st[st.status != "skipped"]
    assert set(ran.hyphy_runtime.astype(str)) == {"2.5.74"}
    assert not ran.message.fillna("").str.contains("untested").any()


def test_untested_runtime_is_flagged_not_hidden(tmp_path):
    res = _results(tmp_path, "b", lambda s: _set_runtime(s, "3.0.0"))
    st = pd.read_csv(res / "standard" / "analysis_status.csv")
    ran = st[st.status != "skipped"]
    assert ran.message.str.contains("untested HyPhy runtime 3.0.0").all()
    # Results are still parsed (flagged, not discarded).
    assert int(ran[(ran.method == "FEL") & (ran.partition_id == 3)].n_significant.iloc[0]) == 9
    html = report._status_alerts(st)
    assert "Untested HyPhy version" in html and "3.0.0" in html


# --------------------------------------------------------------------------- #
# compare-hyphy
# --------------------------------------------------------------------------- #

def test_compare_identical_runs(tmp_path):
    a, b = _results(tmp_path, "a"), _results(tmp_path, "b")
    res = compare.compare_results(str(a), str(b))
    s = res["summary"]
    assert (s.loc[s.level == "site", ["gained", "lost"]].sum() == 0).all()
    assert res["partitions"]["same_span"].all()
    assert (res["sites"]["present"] == "both").all()


def test_compare_detects_gained_and_lost_calls(tmp_path):
    a = _results(tmp_path, "a")

    def mutate(sel):
        _fel_pvalue(sel, 3, 39, 0.9)    # significant in A
        _fel_pvalue(sel, 3, 11, 1e-8)   # not significant in A
    b = _results(tmp_path, "b", mutate)
    sites = compare.compare_results(str(a), str(b))["sites"]
    fel = sites[sites.method == "FEL"].set_index("alignment_site")
    assert fel.loc[standard.alignment_site(480, 39), "call_change"] == "lost"
    assert fel.loc[standard.alignment_site(480, 11), "call_change"] == "gained"


def test_compare_does_not_match_branches_across_different_partitions(tmp_path):
    a = _results(tmp_path, "a")
    shifted = {"sequence": "tiny", "parts": [{"part": 2, "start0": 402, "end_excl": 480},
                                             {"part": 3, "start0": 483, "end_excl": 1092}]}
    b = _results(tmp_path, "b", manifest=shifted)
    res = compare.compare_results(str(a), str(b))
    parts = res["partitions"].set_index("partition_id")
    assert parts.loc[2, "same_span"] and not parts.loc[3, "same_span"]
    assert set(res["branches"]["partition_id"]) == {2}
    assert set(res["genes"]["partition_id"]) == {2}


def test_write_comparison(tmp_path):
    a, b = _results(tmp_path, "a"), _results(tmp_path, "b", lambda s: _set_runtime(s, "2.5.103"))
    compare.write_comparison(str(a), str(b), str(tmp_path / "cmp"), bundle="")
    html = (tmp_path / "cmp" / "index.html").read_text()
    assert "2.5.103" in html and (tmp_path / "cmp" / "summary.csv").exists()


# --------------------------------------------------------------------------- #
# Structure mapping
# --------------------------------------------------------------------------- #

@pytest.mark.parametrize("query", ["NM_001709.5", "NM_001709_5_Homo_sapiens", "nm 001709 5"])
def test_find_reference(query):
    ids = ["NM_001709.5 Homo sapiens BDNF", "NM_001709.50 other", "XM_1.1 Macaca"]
    if query == "nm 001709 5":
        with pytest.raises(ValueError):
            structure.find_reference(ids, query)
    else:
        assert structure.find_reference(ids, query) == "NM_001709.5 Homo sapiens BDNF"


def test_find_reference_ambiguous_and_missing():
    with pytest.raises(ValueError, match="several"):
        structure.find_reference(["A_1 x", "A_1 y"], "A_1")
    with pytest.raises(ValueError, match="not found"):
        structure.find_reference(["B"], "A")


def test_reference_map_skips_gaps_and_frameshifts():
    m = structure.reference_map("ATG---AAA!AANNNTGG")
    assert [None if pd.isna(a) else a for a in m["reference_aa"]] == ["M", None, "K", None, "X", "W"]
    assert m["reference_site"].dropna().astype(int).tolist() == [1, 2, 3, 4]
    with pytest.raises(ValueError):
        structure.reference_map("ATGA")


def _tiny_reference_fasta(tmp_path) -> Path:
    from Bio import SeqIO
    rec = next(r for r in SeqIO.parse(Path(__file__).parent / "data" / "tiny.fasta", "fasta")
               if r.id == "NM_001709.5")
    seq = str(rec.seq)[: len(rec.seq) // 3 * 3]
    f = tmp_path / "macse.fa"
    f.write_text(f">{rec.description}\n---{seq}\n>other\n{'A' * (len(seq) + 3)}\n")
    return f


def test_map_to_synthetic_structure(tmp_path):
    ref_id, ref = structure.reference_map_from_alignment(str(_tiny_reference_fasta(tmp_path)), "NM_001709.5")
    assert ref_id.startswith("NM_001709.5 ")
    mapped, stats = structure.map_to_structure(ref, structure.chain_residues(structure.load_structure(str(PDB)), "A"), "A")
    by_ref = mapped.dropna(subset=["reference_site"]).set_index(mapped["reference_site"].dropna().astype(int))
    # Synthetic model: reference 20-140 renumbered +100, 60-64 deleted, 30 -> TRP.
    assert by_ref.loc[20, "pdb_residue"] == "120" and by_ref.loc[140, "pdb_residue"] == "240"
    assert all(pd.isna(by_ref.loc[i, "pdb_residue"]) for i in range(60, 65))
    assert by_ref.loc[30, "pdb_aa"] == "W" and by_ref.loc[30, "identical"] is False
    assert pd.isna(by_ref.loc[19, "pdb_residue"])
    # alignment_site is offset by the leading gap codon.
    assert int(mapped.loc[mapped["reference_site"] == 20, "alignment_site"].iloc[0]) == 21
    assert stats["aligned_pairs"] == 116 and stats["identity"] > 0.99


def test_expected_codon_mismatch_raises(tmp_path):
    with pytest.raises(ValueError, match="cannot be mapped safely"):
        structure.reference_map_from_alignment(str(_tiny_reference_fasta(tmp_path)), "NM_001709.5",
                                               expected_codons=10)


def test_write_structure_outputs(tmp_path):
    sites = pd.DataFrame({"method": ["FEL", "MEME", "FEL"], "alignment_site": [21, 21, 31],
                          "p_value": [0.001, 0.2, 0.5], "q_value": [0.01, 0.3, 0.6],
                          "significance_basis": ["q_value"] * 3, "significant": [True, False, False],
                          "selection": ["pervasive_positive", None, None]})
    out = tmp_path / "structure"
    info = structure.write_structure_outputs(sites, str(_tiny_reference_fasta(tmp_path)), "NM_001709.5",
                                             str(out), pdb_path=str(PDB), chain_id="A")
    assert info["chain"] == "A" and (out / "structure_info.json").exists()
    ev = pd.read_csv(out / "residue_evidence.csv", dtype={"pdb_residue": "string"})
    row = ev[ev.alignment_site == 21].iloc[0]
    assert row.pdb_residue == "120" and row.call == "pervasive_positive" and abs(row.max_neg_log10 - 2) < 1e-9
    pdb_lines = [ln for ln in (out / "annotated.pdb").read_text().splitlines() if ln.startswith("ATOM")]
    bf = {int(ln[22:26]): float(ln[60:66]) for ln in pdb_lines}
    assert bf[120] == 2.0 and bf[130] == pytest.approx(0.22, abs=0.01) and bf[121] == 0.0
    assert "/A:120" in (out / "selection.cxc").read_text()
    assert "resi 120" in (out / "selection.pml").read_text()


def test_structure_requires_chain(tmp_path):
    with pytest.raises(ValueError, match="structure_chain"):
        structure.write_structure_outputs(pd.DataFrame(), str(_tiny_reference_fasta(tmp_path)),
                                          "NM_001709.5", str(tmp_path / "s"), pdb_path=str(PDB))


def test_structure_spec_from_sample_sheet(tmp_path):
    csv = tmp_path / "s.csv"
    csv.write_text("sample,codon_fasta,reference_sequence,structure_pdb,structure_chain\n"
                   "a,x.fa,NM_1,s.pdb,A\nb,x.fa,,,\nc,x.fa,NM_2,,\n")
    sheet = load_sample_sheet(str(csv), "none.csv")
    assert structure_spec(sheet, "a", "/base") == {"reference": "NM_1", "pdb": "/base/s.pdb", "chain": "A"}
    assert structure_spec(sheet, "b", "/base") is None
    assert structure_spec(sheet, "c", "/base") == {"reference": "NM_2", "pdb": None, "chain": None}


def test_samples_schema_requires_reference_and_chain_with_pdb():
    from snakemake.exceptions import WorkflowError
    from snakemake.utils import validate
    schema = str(cli.SCHEMAS / "samples.schema.yaml")
    validate(pd.DataFrame([{"sample": "a", "reference_sequence": "x", "structure_pdb": "p", "structure_chain": "A"}]), schema)
    with pytest.raises(WorkflowError):
        validate(pd.DataFrame([{"sample": "a", "structure_pdb": "p"}]), schema)


def test_structure_viewer_page_is_pinned_and_escaped():
    html = report.structure_viewer_html("s<b>", "ATOM  </script>\nEND\n", None)
    assert f"molstar@{report.MOLSTAR_VERSION}/build/viewer/molstar.js" in html
    assert "s&lt;b&gt;" in html and "ATOM  </script>" not in html


def test_report_structure_tab(tmp_path):
    res = _results(tmp_path, "a")
    sites = pd.read_csv(res / "standard" / "site_selection.csv")
    sdir = tmp_path / "a" / "structure"
    structure.write_structure_outputs(sites, str(_tiny_reference_fasta(tmp_path)), "NM_001709.5", str(sdir),
                                      pdb_path=str(PDB), chain_id="A")
    out = tmp_path / "a" / "report" / "index.html"
    report.write_sample_report("tiny", str(res / "standard"), str(out), str(out.with_name("l.json")),
                               bundle="", structure_dir=str(sdir))
    html = out.read_text()
    assert '<section id="structure">' in html and 'href="structure.html"' in html
    assert (out.parent / "structure.html").exists()


# --------------------------------------------------------------------------- #
# Cohort
# --------------------------------------------------------------------------- #

def test_cohort_prefixes_colliding_samples_and_summarizes(tmp_path):
    a, b = _results(tmp_path, "runA"), _results(tmp_path, "runB")
    res = cohort.write_cohort([str(a), str(b)], str(tmp_path / "cohort"), bundle="")
    gs = res["gene_summary"].set_index("sample_id")
    assert set(gs.index) == {"tiny", "runB:tiny"}
    row = gs.loc["tiny"]
    assert row.FEL_sites_significant == 9 and row.FEL_sites_tested == 26 + 203 and row.FEL_negative == 9
    assert (tmp_path / "cohort" / "index.html").exists()
    conc = res["site_concordance"]
    assert set(conc.methods) == {"FEL"} and len(conc) == 18


def test_cohort_rates_exclude_failed_analyses(tmp_path):
    a = _results(tmp_path, "a", lambda s: (s / "part3" / "FEL.json").unlink())
    t = cohort.load_cohort([str(a)])
    row = cohort.gene_summary(t).iloc[0]
    assert row.FEL_sites_tested == 26 and row.FEL_sites_significant == 0
    assert row.problem_analyses == 1


# --------------------------------------------------------------------------- #
# CLI
# --------------------------------------------------------------------------- #

def test_cli_compare_and_cohort_require_standard_tables(tmp_path, capsys):
    assert cli.main(["compare-hyphy", "--a", str(tmp_path / "x"), "--b", str(tmp_path / "y")]) == 1
    assert cli.main(["cohort", "--results", str(tmp_path / "x")]) == 1
    assert "run `aoc report`" in capsys.readouterr().err
