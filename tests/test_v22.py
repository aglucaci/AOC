"""AOC 2.2: Parquet output, tree backends, tip checks, rule environments, container pinning."""

from __future__ import annotations

import io
import re
import shutil
from pathlib import Path

import pandas as pd
import pytest
import yaml
from jsonschema import Draft202012Validator

from aoc import phylo, standard

ROOT = Path(__file__).resolve().parents[1]
FIX = Path(__file__).parent / "fixtures" / "tiny"
MANIFEST = {"sequence": "tiny", "parts": [{"part": 2, "start0": 402, "end_excl": 480},
                                          {"part": 3, "start0": 480, "end_excl": 1089}]}


@pytest.fixture(scope="module")
def tables(tmp_path_factory):
    sel = tmp_path_factory.mktemp("sel") / "selection"
    shutil.copytree(FIX / "selection", sel)
    paths = {(p["part"], m): str(sel / f"part{p['part']}" / f"{m}.json")
             for p in MANIFEST["parts"] for m in standard.METHODS}
    return standard.build_standard_tables("tiny", MANIFEST, paths)


# --------------------------------------------------------------------------- #
# Parquet
# --------------------------------------------------------------------------- #

def test_parquet_matches_csv(tables, tmp_path):
    pq = pytest.importorskip("pyarrow.parquet")
    standard.write_standard_tables(tables, tmp_path, parquet=True)
    for name, csv_path in standard.standard_table_paths(tmp_path).items():
        parquet_path = standard.standard_table_paths(tmp_path, "parquet")[name]
        meta = pq.read_schema(parquet_path).metadata
        assert meta[b"aoc_schema_version"] == standard.SCHEMA_VERSION.encode()
        from_csv = pd.read_csv(csv_path)
        from_pq = pd.read_parquet(parquet_path)
        assert list(from_pq.columns) == list(from_csv.columns) == standard.COLUMNS[name]
        assert len(from_pq) == len(from_csv) == len(tables[name])
        # Same values once both are rendered the way the CSV stores them.
        if len(from_pq):
            pd.testing.assert_frame_equal(
                pd.read_csv(io.StringIO(from_pq.to_csv(index=False))), from_csv, check_dtype=False)


def test_parquet_keeps_missing_significance_as_null(tables, tmp_path):
    pytest.importorskip("pyarrow")
    df = pd.DataFrame({"significant": [True, False, None], "x": [1, "a", None]})
    t = standard.to_arrow(df)
    assert str(t.schema.field("significant").type) == "bool"
    assert t.column("significant").to_pylist() == [True, False, None]
    assert t.column("x").to_pylist() == ["1", "a", None]  # mixed column stored as text, null kept


def test_parquet_disabled_writes_csv_only(tables, tmp_path):
    standard.write_standard_tables(tables, tmp_path, parquet=False)
    assert sorted(p.suffix for p in tmp_path.iterdir()) == [".csv"] * len(standard.TABLES)


def test_parquet_output_paths():
    paths = standard.parquet_output_paths("d")
    assert paths["site_selection_parquet"] == str(Path("d") / "site_selection.parquet")
    with pytest.raises(ValueError):
        standard.standard_table_paths("d", "xlsx")


# --------------------------------------------------------------------------- #
# Tree backends and tip checks
# --------------------------------------------------------------------------- #

def test_tree_name_and_iqtree_args():
    assert phylo.tree_name("fasttree") == "FastTree"
    assert phylo.tree_name("iqtree") == "IQTREE"
    with pytest.raises(ValueError):
        phylo.tree_name("raxml")
    args = phylo.iqtree_args("a.fas", "out/IQTREE", "GTR+F+G4", seed=7, threads=2)
    assert args[args.index("-m") + 1] == "GTR+F+G4"
    assert args[args.index("--seed") + 1] == "7" and args[args.index("-T") + 1] == "2"
    assert args[args.index("--prefix") + 1] == "out/IQTREE" and "-st" in args


def _fasta(tmp_path, ids):
    p = tmp_path / "aln.fas"
    p.write_text("".join(f">{i}\nATGATG\n" for i in ids))
    return p


def test_tip_check_accepts_matching_tree(tmp_path):
    ids = ["NM_001709.5_Homo_sapiens", "XM_1.1_Pan", "seq-3|x"]
    tree = tmp_path / "t.nwk"
    tree.write_text(f"(({ids[0]}:0.1,{ids[1]}:0.2):0.05,'{ids[2]}':0.3);")
    phylo.check_tree_tips(tree, _fasta(tmp_path, ids))


def test_tip_check_rejects_renamed_sequences(tmp_path):
    tree = tmp_path / "t.nwk"
    tree.write_text("((A_1:0.1,B:0.2):0.05,C:0.3);")
    with pytest.raises(ValueError, match="renamed"):
        phylo.check_tree_tips(tree, _fasta(tmp_path, ["A/1", "B", "C"]))
    assert phylo.tip_mismatch(tree, _fasta(tmp_path, ["A/1", "B", "C"])) == (["A/1"], ["A_1"])


# --------------------------------------------------------------------------- #
# Config schema, rule environments, container
# --------------------------------------------------------------------------- #

def _config_errors(cfg):
    schema = yaml.safe_load((ROOT / "config" / "schemas" / "config.schema.yaml").read_text())
    return list(Draft202012Validator(schema).iter_errors({"samples_csv": "s.csv", "outdir": "r", **cfg}))


def test_config_schema_defaults_are_valid():
    cfg = yaml.safe_load((ROOT / "config" / "config.yaml").read_text())
    assert _config_errors(cfg) == []
    assert cfg["tree_builder"] == "fasttree"  # validated default unchanged


@pytest.mark.parametrize("cfg,ok", [
    ({"tree_builder": "iqtree"}, True),
    ({"tree_builder": "raxml"}, False),
    ({"container": "docker://ghcr.io/o/aoc@sha256:" + "a" * 64}, True),
    ({"container": "docker://ghcr.io/o/aoc:2.2.0"}, False),
    ({"container": None}, True),
])
def test_config_schema_new_keys(cfg, ok):
    assert (_config_errors(cfg) == []) is ok


def _pins(path: Path) -> dict[str, str]:
    deps = yaml.safe_load(path.read_text())["dependencies"]
    out = {}
    for d in deps:
        if isinstance(d, str):
            name, _, ver = re.split(r"\s*#", d)[0].strip().partition("=")
            out[name] = ver
    return out


def test_rule_envs_match_main_env():
    main = _pins(ROOT / "envs" / "AOC.yaml")
    envs = sorted((ROOT / "envs" / "rules").glob("*.yaml"))
    assert {e.stem for e in envs} == {"hyphy", "macse", "fasttree", "iqtree"}
    for env in envs:
        for name, ver in _pins(env).items():
            assert name in main, f"{env.name}: {name} not in envs/AOC.yaml"
            assert ver == main[name], f"{env.name}: {name}={ver} but envs/AOC.yaml has {main[name]}"
        for platform in ("linux-64", "osx-64", "osx-arm64"):
            pin = env.with_name(f"{env.stem}.{platform}.pin.txt")
            text = pin.read_text()
            assert "@EXPLICIT" in text
            for name, ver in _pins(env).items():
                if ver:
                    assert re.search(rf"/{re.escape(name)}-{re.escape(ver)}-", text), f"{pin.name} lacks {name}={ver}"


def test_shell_rules_declare_rule_envs():
    rules = "".join(p.read_text() for p in (ROOT / "workflow" / "rules").glob("*.smk"))
    for rule, env in [("fasttree_partition", "fasttree"), ("iqtree_partition", "iqtree"), ("macse", "macse"),
                      ("FEL_partition", "hyphy"), ("recombination", "hyphy")]:
        block = rules.split(f"rule {rule}:", 1)[1].split("\nrule ", 1)[0]
        assert f'envs/rules/{env}.yaml' in block, rule


def test_dockerfile_base_image_pinned_by_digest():
    text = (ROOT / "Dockerfile").read_text()
    base = re.search(r"^FROM\s+(\S+)", text, re.M).group(1)
    assert re.search(r"@sha256:[0-9a-f]{64}$", base)
    assert "AOC.conda-lock.yml" in text


def test_version_comes_from_version_file():
    from aoc import __version__
    assert __version__ == (ROOT / "VERSION").read_text().strip() != "unknown"
