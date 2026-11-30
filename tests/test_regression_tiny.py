"""Scientific regression tests on the tiny BDNF dataset.

Fixtures in tests/fixtures/tiny were produced by AOC 1.8 (pre-refactor):
``selection/partN/*.json`` are HyPhy outputs trimmed to the fields AOC reads,
and ``expected/*.csv`` are the tables the legacy Snakefile wrote from them.
These tests must keep passing byte-for-byte; if a scientific change makes
them fail, regenerate the expected files deliberately and document why.

Regenerated in AOC 2.3: ``tiny.part{2,3}.AOC.ABSREL_Results.csv`` now carry the
HyPhy 2.5 uncorrected p-value, rate-class count and omega_max (previously empty
or 0 because of a key mismatch). All other columns are unchanged.
"""

import shutil
from pathlib import Path

import pandas as pd
import pytest

from aoc import parsers, tables
from aoc.gard import codon_partitions, parse_charsets
from aoc.utils import read_json, write_csv

FIX = Path(__file__).parent / "fixtures" / "tiny"
PARTS = ["2", "3"]


def _csv_bytes(df: pd.DataFrame, tmp_path: Path, name: str) -> bytes:
    out = tmp_path / name
    write_csv(df, out)
    return out.read_bytes()


def _expected(name: str) -> bytes:
    return (FIX / "expected" / name).read_bytes()


@pytest.mark.parametrize("part", PARTS)
@pytest.mark.parametrize("method,builder", [
    ("FEL", lambda d, s, p: parsers.fel_site_table(d)),
    ("MEME", lambda d, s, p: parsers.meme_site_table(d)),
    ("ABSREL", parsers.absrel_table),
    ("BUSTEDS-MH", parsers.busted_mh_table),
    ("RELAX", parsers.relax_table),
    ("CFEL", parsers.cfel_table),
])
def test_partition_tables_match_legacy(tmp_path, method, builder, part):
    data = read_json(FIX / "selection" / f"part{part}" / f"{method}.json")
    name = f"tiny.part{part}.AOC.{method}_Results.csv"
    assert _csv_bytes(builder(data, "tiny", part), tmp_path, name) == _expected(name)


def test_selection_overview_matches_legacy(tmp_path):
    sel = tmp_path / "selection"
    shutil.copytree(FIX / "selection", sel)
    merged = {}
    for method in ("FEL", "MEME"):
        files = [FIX / "expected" / f"tiny.part{p}.AOC.{method}_Results.csv" for p in PARTS]
        merged[method] = tmp_path / f"merged_{method}.csv"
        write_csv(tables.merge_site_tables([str(f) for f in files], "tiny", f".AOC.{method}_Results.csv"),
                  merged[method])
    jsons = [str(sel / f"part{p}" / f"{m}.json") for p in PARTS for m in ("ABSREL", "BUSTEDS-MH", "RELAX", "CFEL")]
    got = tables.selection_overview("tiny", str(merged["FEL"]), str(merged["MEME"]), jsons)
    expected = pd.read_csv(FIX / "expected" / "tiny.selection_overview.part2-3.csv", dtype=str)
    got = got.astype(str).reset_index(drop=True)
    pd.testing.assert_frame_equal(got, expected.reset_index(drop=True), check_dtype=False)


def test_fel_partition_three_has_nine_significant_sites():
    df = parsers.fel_site_table(read_json(FIX / "selection" / "part3" / "FEL.json"))
    assert int((df["adjusted_p-value"] <= 0.10).sum()) == 9


def test_gard_partitions_match_legacy_log():
    spans = parse_charsets((FIX / "tiny.best-gard").read_text().splitlines())
    assert spans == [(1, 403), (404, 480), (481, 1089), (1090, 1173)]
    coords = codon_partitions(spans, "N" * 1173)
    log = "".join(
        f"Partition {i}: start={s}, stop={e}, length={e - s}, remainder={(e - s) % 3}\n"
        for i, (s, e) in enumerate(coords, start=1)
    )
    assert log == (FIX / "expected" / "tiny.gard.log").read_text()
