from types import SimpleNamespace

from aoc import cli


def test_version(capsys):
    assert cli.main(["version"]) == 0
    assert capsys.readouterr().out.startswith("AOC ")


def _args(**kw):
    base = dict(samples="s.csv", outdir=None, cores=None, profile=None, dry_run=False)
    base.update(kw)
    return SimpleNamespace(**base)


def test_run_command_local_defaults():
    cmd = cli.build_run_command(_args(outdir="out", dry_run=True), ["--keep-going"])
    assert cmd[cmd.index("--cores") + 1] == "all"
    assert "--dry-run" in cmd
    assert cmd[-3:] == ["--config", "samples_csv=s.csv", "outdir=out"]
    assert cmd.index("--keep-going") < cmd.index("--config")


def test_run_command_profile_leaves_cores_to_profile():
    cmd = cli.build_run_command(_args(profile="profiles/slurm"), [])
    assert "--cores" not in cmd and cmd[cmd.index("--profile") + 1] == "profiles/slurm"


def test_validate_tiny(capsys, monkeypatch):
    monkeypatch.chdir(cli.REPO_ROOT)
    assert cli.main(["validate", "--samples", "tests/data/tiny_samples.csv"]) == 0
    assert "validate: OK" in capsys.readouterr().out
