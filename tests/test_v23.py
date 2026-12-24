"""AOC 2.3: legacy aBSREL columns, selection engine, per-rule resources, validation gate."""

from __future__ import annotations

import json
import re
import shlex
import shutil
from pathlib import Path

import pandas as pd
import pytest
import yaml
from jsonschema import Draft202012Validator

from aoc import cli, compare, engines, parsers, standard
from aoc.parsers.absrel import absrel_omega_max, absrel_rate_classes, absrel_raw_p
from aoc.utils import read_json

ROOT = Path(__file__).resolve().parents[1]
FIX = Path(__file__).parent / "fixtures" / "tiny"
MANIFEST = {"sequence": "tiny", "parts": [{"part": 2, "start0": 402, "end_excl": 480},
                                          {"part": 3, "start0": 480, "end_excl": 1089}]}


# --------------------------------------------------------------------------- #
# Legacy aBSREL columns (regression for the 1.x key mismatch)
# --------------------------------------------------------------------------- #

def test_absrel_helpers_read_hyphy_25_keys():
    vals = {"Uncorrected P-value": 0.031, "Corrected P-value": 0.09, "Rate classes": 2,
            "Rate Distributions": [[0.2, 0.9], [14.5, 0.1]]}
    assert absrel_raw_p(vals) == 0.031
    assert absrel_rate_classes(vals) == 2
    assert absrel_omega_max(vals) == 14.5


def test_absrel_helpers_fall_back_to_legacy_keys():
    vals = {"P-value": 0.2, "omega1": 0.5, "omega2": 3.0}
    assert absrel_raw_p(vals) == 0.2
    assert absrel_rate_classes(vals) == 2
    assert absrel_omega_max(vals) == 3.0


@pytest.mark.parametrize("part", ["2", "3"])
def test_legacy_absrel_table_matches_branch_selection(part):
    """The legacy table and branch_selection now report the same per-branch values."""
    data = read_json(FIX / "selection" / f"part{part}" / "ABSREL.json")
    legacy = parsers.absrel_table(data, "tiny", part).set_index("Branch")
    std = pd.DataFrame(standard.branch_rows("ABSREL", data)).set_index("branch_id")
    assert legacy["Raw P-value"].notna().all() and (legacy["Rate classes"] >= 1).all()
    pd.testing.assert_series_equal(pd.to_numeric(legacy["Raw P-value"]), std["p_value"],
                                   check_names=False, check_dtype=False)
    assert (legacy["Rate classes"] == std["rate_classes"]).all()
    pd.testing.assert_series_equal(legacy["omega_max"], std["omega_max"], check_names=False, check_dtype=False)
    # Significance is decided on the corrected p-value, unchanged.
    assert (legacy["significant_branch_0.10"] == std["significant"].astype(int)).all()


def test_legacy_absrel_two_rate_class_branch():
    data = read_json(FIX / "selection" / "part3" / "ABSREL.json")
    t = parsers.absrel_table(data, "tiny", "3")
    row = t[t["Rate classes"] == 2].iloc[0]
    dist = data["branch attributes"]["0"][row["Branch"]]["Rate Distributions"]
    assert row["omega_max"] == max(d[0] for d in dist)


# --------------------------------------------------------------------------- #
# Selection engine
# --------------------------------------------------------------------------- #

# The commands the AOC 2.2 rules ran, verbatim (with branch_arg filled in).
LEGACY_TEMPLATES = {
    "FEL": "{HYPHY} FEL --alignment {aln} --tree {tree} --output {out} --ci Yes {branch_arg}",
    "MEME": "{HYPHY} MEME --alignment {aln} --tree {tree} --output {out} {branch_arg} ENV='TOLERATE_NUMERICAL_ERRORS=1;'",
    "ABSREL": "{HYPHY} ABSREL --alignment {aln} --tree {tree} --output {out} {branch_arg}",
    "BUSTEDS-MH": "{HYPHY} BUSTED --alignment {aln} --tree {tree} --output {out} --srv Yes "
                  "--multiple-hits Double+Triple {branch_arg}",
    "RELAX": "{HYPHY} RELAX --alignment {aln} --tree {tree} --output {out} --test Test --reference Background",
    "CFEL": "{HYPHY} contrast-fel --alignment {aln} --tree {tree} --output {out} --branch-set Test",
}


@pytest.mark.parametrize("method", engines.SELECTION_METHODS)
@pytest.mark.parametrize("branches", [None, "Test"])
def test_hyphy25_commands_unchanged(method, branches):
    eng = engines.get_engine(executable="hyphy")
    args = dict(aln="seg/x.part1.codon.fas", tree="sel/part1/FastTree.labelled.treefile", out="sel/part1/o.json")
    old = LEGACY_TEMPLATES[method].format(HYPHY="hyphy", branch_arg="--branches Test" if branches else "", **args)
    new = engines.shell_command(eng, method, args["aln"], args["tree"], args["out"], branches=branches)
    assert shlex.split(new) == shlex.split(old)


def test_engine_thread_cap_and_errors():
    eng = engines.get_engine(executable="/opt/hyphy")
    argv = eng.argv("FEL", "a", "t", "o", threads=4)
    assert argv[:3] == ["/opt/hyphy", "CPU=4", "FEL"]
    assert "CPU=" not in " ".join(eng.argv("FEL", "a", "t", "o"))
    assert eng.tested_runtimes == standard.TESTED_HYPHY_RUNTIMES
    with pytest.raises(ValueError):
        eng.argv("SLAC", "a", "t", "o")
    with pytest.raises(ValueError):
        engines.get_engine("hyphy-3")


def _config_errors(cfg):
    schema = yaml.safe_load((ROOT / "config" / "schemas" / "config.schema.yaml").read_text())
    return list(Draft202012Validator(schema).iter_errors({"samples_csv": "s.csv", "outdir": "r", **cfg}))


@pytest.mark.parametrize("cfg,ok", [
    ({"selection_engine": "hyphy-2.5"}, True),
    ({"selection_engine": "hyphy-3"}, False),
    ({"hyphy_threads": 4}, True),
    ({"hyphy_threads": None}, True),
    ({"hyphy_threads": 0}, False),
])
def test_config_schema_engine_keys(cfg, ok):
    assert (_config_errors(cfg) == []) is ok


# --------------------------------------------------------------------------- #
# Per-rule resources
# --------------------------------------------------------------------------- #

def _rule_names() -> set[str]:
    text = "".join(p.read_text() for p in [ROOT / "workflow" / "Snakefile", *(ROOT / "workflow" / "rules").glob("*.smk")])
    return set(re.findall(r"^(?:rule|checkpoint) (\w+):", text, re.M))


def _localrules() -> set[str]:
    text = (ROOT / "workflow" / "Snakefile").read_text()
    block = text.split("localrules:", 1)[1].split("ruleorder:", 1)[0]
    return {n for n in re.findall(r"\w+", block)}


def test_every_cluster_rule_has_slurm_resources():
    rules, local = _rule_names(), _localrules()
    assert local <= rules, f"unknown localrules: {local - rules}"
    profile = yaml.safe_load((ROOT / "profiles" / "slurm" / "config.v8+.yaml").read_text())
    configured = set(profile["set-resources"])
    assert configured <= rules, f"unknown rules in profile: {configured - rules}"
    assert rules - local - configured == set(), "rules submitted to Slurm without explicit resources"


# --------------------------------------------------------------------------- #
# Validation gate (compare-hyphy --tolerance --fail-on-change)
# --------------------------------------------------------------------------- #

def _results(tmp_path: Path, name: str, mutate=None) -> Path:
    res = tmp_path / name
    sel = res / "selection"
    shutil.copytree(FIX / "selection", sel)
    if mutate:
        mutate(sel)
    paths = {(p["part"], m): str(sel / f"part{p['part']}" / f"{m}.json")
             for p in MANIFEST["parts"] for m in standard.METHODS}
    standard.write_standard_tables(standard.build_standard_tables("tiny", MANIFEST, paths), res / "standard")
    return res


def _set_fel_p(sel: Path, part: int, site: int, p: float):
    f = sel / f"part{part}" / "FEL.json"
    d = json.loads(f.read_text())
    headers = [h[0] for h in d["MLE"]["headers"]]
    d["MLE"]["content"]["0"][site - 1][headers.index("p-value")] = p
    f.write_text(json.dumps(d))


def test_borderline_changes_are_tolerated(tmp_path):
    a = _results(tmp_path, "a")
    sites = pd.read_csv(a / "standard" / "site_selection.csv")
    fel = sites[(sites.method == "FEL") & (sites.partition_id == 3)].sort_values("q_value")
    # Push the weakest significant site just over 0.10 by raising its p-value.
    sig = fel[fel.significant.astype(str) == "True"].iloc[-1]
    q, p = float(sig.q_value), float(sig.p_value)
    b = _results(tmp_path, "b", lambda s: _set_fel_p(s, 3, int(sig.partition_site), p * 0.1001 / q))
    res = compare.compare_results(str(a), str(b), tolerance=0.02)
    row = res["summary"].query("level == 'site' and method == 'FEL'").iloc[0]
    assert row["lost"] == 1 and row["borderline"] == 1 and row["changed"] == 0
    strict = compare.compare_results(str(a), str(b), tolerance=0.0)
    assert strict["summary"].query("level == 'site' and method == 'FEL'").iloc[0]["changed"] == 1


def test_fail_on_change_exit_code(tmp_path, capsys):
    a = _results(tmp_path, "a")
    b = _results(tmp_path, "b", lambda s: _set_fel_p(s, 3, 1, 1e-9))
    out = str(tmp_path / "cmp")
    assert cli.main(["compare-hyphy", "--a", str(a), "--b", str(b), "--out", out]) == 0
    assert cli.main(["compare-hyphy", "--a", str(a), "--b", str(b), "--out", out,
                     "--tolerance", "0.02", "--fail-on-change"]) == 3
    assert cli.main(["compare-hyphy", "--a", str(a), "--b", str(a), "--out", out, "--fail-on-change"]) == 0
    assert "FAIL" in capsys.readouterr().err


# --------------------------------------------------------------------------- #
# Test list for labelled samples (regression for the pre-2.3 DAG bug)
# --------------------------------------------------------------------------- #

def test_labelled_sample_depends_on_real_test_list():
    """A labelled sample must depend on its real Test list even before it exists.

    Before 2.3 the real list was used only if it already existed when Snakemake
    planned the run, so fresh runs labelled no Test branches and skipped RELAX/CFEL.
    """
    from aoc.labels import test_list_input
    assert test_list_input("BDNF", ["BDNF"], "r/BDNF/BDNF.test_sequences.txt", "") == "r/BDNF/BDNF.test_sequences.txt"
    assert test_list_input("ACE2", ["BDNF"], "r/ACE2/ACE2.test_sequences.txt", "e.txt") == "e.txt"


def test_test_list_input_does_not_depend_on_existing_files():
    text = (ROOT / "workflow" / "rules" / "common.smk").read_text()
    body = text.split("def _test_list_for_sample(wc):", 1)[1].split("\ndef ", 1)[0]
    assert "aoc_labels.test_list_input" in body and "os.path.exists" not in body


def test_fail_on_change_catches_new_failures(tmp_path, capsys):
    a = _results(tmp_path, "a")
    b = _results(tmp_path, "b", lambda s: (s / "part3" / "MEME.json").unlink())
    out = str(tmp_path / "cmp")
    assert cli.main(["compare-hyphy", "--a", str(a), "--b", str(b), "--out", out,
                     "--tolerance", "0.02", "--fail-on-change"]) == 3
    err = capsys.readouterr().err
    assert "MEME partition 3" in err and "-> failed" in err


# --------------------------------------------------------------------------- #
# Real-data validation baseline (BDNF-64, AOC 2.3, HyPhy 2.5.74)
# --------------------------------------------------------------------------- #

BASELINE = Path(__file__).parent / "fixtures" / "validation" / "baseline"


def test_validation_baseline_is_complete_and_valid():
    t = standard.read_standard_tables(BASELINE / "standard")
    status = t["analysis_status"]
    assert set(status["sample_id"]) == {"BDNF-64"}
    assert set(status["method"]) == set(standard.METHODS)
    assert not status["status"].isin(compare.NOT_VALID).any()
    # Labelled sample: branch-set methods ran on Test branches, not skipped.
    assert (status.loc[status.method.isin(["RELAX", "CFEL"]), "status"] != "skipped").all()
    assert (status["hyphy_runtime"].astype(str) == "2.5.74").all()


def test_validation_baseline_self_comparison_passes(tmp_path):
    out = str(tmp_path / "cmp")
    assert cli.main(["compare-hyphy", "--a", str(BASELINE), "--b", str(BASELINE), "--out", out,
                     "--tolerance", "0.02", "--fail-on-change"]) == 0


def test_validation_samples_are_bundled():
    for name in ("samples.csv", "samples_local.csv"):
        sheet = pd.read_csv(BASELINE.parent / name)
        for p in sheet["codon_fasta"].tolist() + sheet["sequence_labels_csv"].dropna().tolist():
            assert (ROOT / p).exists(), p
