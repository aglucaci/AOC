"""Unit tests for pure helpers in the aoc package."""

import pandas as pd
import pytest

from aoc import labels, samples
from aoc.gard import codon_partitions
from aoc.parsers import cfel_table, is_skipped, relax_table
from aoc.parsers.cfel import cfel_significant_site_count
from aoc.parsers.relax import selection_shift
from aoc.stats import safe_fdrcorrection
from aoc.utils import coerce_bool, is_missing


# --- GARD -----------------------------------------------------------------

def test_codon_partitions_trim_and_carry_remainder():
    # span 1 is 10 nt -> trimmed to 9; the leftover nt starts span 2.
    assert codon_partitions([(1, 10), (11, 20)], "N" * 20) == [(0, 9), (9, 18)]


def test_codon_partitions_are_whole_codons():
    coords = codon_partitions([(1, 101), (102, 250), (251, 300)], "N" * 300)
    assert all((e - s) % 3 == 0 for s, e in coords)
    assert all(a[1] == b[0] for a, b in zip(coords, coords[1:]))


# --- labels ---------------------------------------------------------------

def test_sanitize_header():
    assert labels.sanitize_header(">NM_001709.5 Homo sapiens (BDNF), mRNA") == "NM_001709_5_Homo_sapiens_BDNF_mRNA"


def test_make_unique_suffixes_duplicates():
    assert labels.make_unique(["a", "b", "a", "a"]) == ["a", "b", "a_dup2", "a_dup3"]


def test_build_header_map_detects_test_labels(tmp_path):
    csv = tmp_path / "labels.csv"
    csv.write_text("label,header\nTest,seq.1 x\nbackground,seq.2\nforeground,seq.3\n")
    got = labels.build_header_map_and_test_list(
        str(csv), "s", str(tmp_path / "map.csv"), str(tmp_path / "test.txt"), str(tmp_path / "log"))
    assert got == ["seq_1_x", "seq_3"]
    assert (tmp_path / "test.txt").read_text() == "seq_1_x\nseq_3\n"


def test_build_header_map_requires_test_when_configured(tmp_path):
    csv = tmp_path / "labels.csv"
    csv.write_text("label,header\nbackground,seq.2\n")
    with pytest.raises(RuntimeError, match="No Test sequences"):
        labels.build_header_map_and_test_list(
            str(csv), "s", str(tmp_path / "map.csv"), str(tmp_path / "t.txt"), str(tmp_path / "log"),
            require_test_sequences=True)


# --- samples / resources --------------------------------------------------

def test_load_sample_sheet_defaults_sequence_to_sample(tmp_path):
    sheet_csv = tmp_path / "samples.csv"
    sheet_csv.write_text("sample,codon_fasta\nA,a.fa\nB,b.fa\n")
    sheet = samples.load_sample_sheet(str(sheet_csv), str(tmp_path / "none.csv"))
    assert sheet.samples == ["A", "B"]
    assert sheet.sequence_by_sample == {"A": "A", "B": "B"}
    assert samples.labels_csv_path(sheet, "A", "/base") == ""


def test_load_sample_sheet_rejects_ambiguous_sequence(tmp_path):
    sheet_csv = tmp_path / "samples.csv"
    sheet_csv.write_text("sample,sequence,codon_fasta\nA,g,a.fa\nB,g,b.fa\n")
    with pytest.raises(ValueError, match="exactly one codon_fasta"):
        samples.load_sample_sheet(str(sheet_csv), "")


def test_macse_memory_from_slurm_and_heap():
    env = {"SLURM_MEM_PER_CPU": "4000", "SLURM_CPUS_PER_TASK": "4"}
    requested = samples.macse_requested_mem_mb(None, 2048, environ=env)
    assert requested == 16000
    heap = samples.macse_heap_mb(None, requested, heap_fraction=0.875, reserve_mb=1024, min_heap_mb=2048)
    assert heap == 14000


def test_macse_explicit_values_win():
    assert samples.macse_requested_mem_mb("8000", 2048, environ={"SLURM_MEM_PER_NODE": "1"}) == 8000
    assert samples.macse_heap_mb(5000, 8000, heap_fraction=0.5, reserve_mb=0, min_heap_mb=1) == 5000


# --- parsers / stats ------------------------------------------------------

def _cfel_data(pvals):
    return {"MLE": {"headers": [["alpha", ""], ["P-value (overall)", ""]],
                    "content": {"0": [[1.0, p] for p in pvals]}}}


def test_cfel_table_flags_raw_p_threshold():
    df = cfel_table(_cfel_data([0.05, 0.2, 0.1]), "s", "1")
    assert df["significant_site_0.10"].tolist() == [1, 0, 1]
    assert cfel_significant_site_count(_cfel_data([0.05, 0.2, 0.1])) == 2


def test_cfel_malformed_raises_instead_of_zero():
    with pytest.raises(KeyError):
        cfel_significant_site_count({"MLE": {"headers": [["alpha", ""]], "content": {"0": [[1.0]]}}})


@pytest.mark.parametrize("k,shift", [(2.0, "intensified"), (0.5, "relaxed"), (1, "no_change"), (None, None), ("x", None)])
def test_relax_selection_shift(k, shift):
    assert selection_shift(k) == shift


def test_relax_table_ok_and_skipped():
    ok = relax_table({"test results": {"relaxation or intensification parameter": 0.3, "p-value": 0.01, "LRT": 6}}, "s", "2")
    assert ok.loc[0, "selection_shift"] == "relaxed" and ok.loc[0, "status"] == "ok"
    skipped = relax_table({"skipped": True}, "s", "2")
    assert skipped.loc[0, "status"] == "skipped"
    assert is_skipped({"skipped": True}) and not is_skipped({})


def test_safe_fdrcorrection():
    assert list(safe_fdrcorrection([])) == []
    adj = safe_fdrcorrection([0.01, 0.04, 0.03])
    assert pytest.approx(list(adj)) == [0.03, 0.04, 0.04]


def test_coercions():
    assert coerce_bool("Yes") and not coerce_bool("false") and not coerce_bool(None)
    assert is_missing(float("nan")) and is_missing(" ") and is_missing("NaN") and not is_missing("x")
