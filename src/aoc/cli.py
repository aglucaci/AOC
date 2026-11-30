"""``aoc`` command-line interface.

    aoc version
    aoc doctor   [--config config/config.yaml]
    aoc validate --samples samples.csv [--config config/config.yaml]
    aoc run      --samples samples.csv [--outdir results] [--cores N]
                 [--profile profiles/slurm] [--dry-run] [-- <extra snakemake args>]
    aoc report   --samples samples.csv [--outdir results] [--cores N] [--dry-run]
                 (rebuild standardized tables + HTML reports from existing
                  results; never re-runs alignment, GARD or HyPhy)
    aoc compare-hyphy --a results_A --b results_B [--out hyphy_comparison] [--tolerance 0.02 --fail-on-change]
    aoc cohort   --results results1 [results2 ...] [--out cohort]

``run_AOC.sh`` remains supported; this is a thin, testable alternative.
"""

from __future__ import annotations

import argparse
import os
import shutil
import subprocess
import sys
from pathlib import Path

from . import __version__

REPO_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_CONFIG = REPO_ROOT / "config" / "config.yaml"
SCHEMAS = REPO_ROOT / "config" / "schemas"
SNAKEFILE = REPO_ROOT / "workflow" / "Snakefile"

# config key -> default executable name
EXECUTABLES = {
    "hyphy": "hyphy",
    "hyphy_mpi": "HYPHYMPI",
    "mpirun": "mpirun",
    "fasttree": "FastTree",
    "macse_launcher": "macse",
}
EXTRA_EXECUTABLES = ["tn93", "snakemake"]
BUNDLED_FILES = {
    "remove_dups_bf": "software/remove-duplicates/remove-duplicates.bf",
    "strike_ambigs_bf": "scripts/strike-ambigs.bf",
    "label_tree_bf": "software/LabelTrees/label-tree.bf",
    "tn93_cluster_py": "scripts/tn93_cluster.py",
    "macse_runner": "scripts/run_macse_with_heap.sh",
}


def _load_config(path: Path) -> dict:
    import yaml

    with open(path) as fh:
        return yaml.safe_load(fh) or {}


def cmd_version(_args) -> int:
    print(f"AOC {__version__}")
    return 0


def cmd_doctor(args) -> int:
    """Check executables and bundled files; non-zero exit if anything is missing."""
    cfg = _load_config(Path(args.config))
    problems = 0
    names = [cfg.get(k, default) for k, default in EXECUTABLES.items()] + EXTRA_EXECUTABLES
    if cfg.get("tree_builder", "fasttree") == "iqtree":
        names.append(cfg.get("iqtree", "iqtree3"))
    for name in names:
        path = shutil.which(name)
        print(f"  {'ok     ' if path else 'MISSING'}  {name}{'  -> ' + path if path else ''}")
        problems += path is None
    for key, default in BUNDLED_FILES.items():
        rel = cfg.get(key, default)
        exists = (REPO_ROOT / rel).exists()
        print(f"  {'ok     ' if exists else 'MISSING'}  {rel}")
        problems += not exists
    if shutil.which(cfg.get("hyphy", "hyphy")):
        out = subprocess.run([cfg.get("hyphy", "hyphy"), "--version"], capture_output=True, text=True)
        print(f"  hyphy version: {(out.stdout or out.stderr).strip().splitlines()[-1] if (out.stdout or out.stderr).strip() else 'unknown'}")
    print("doctor: OK" if not problems else f"doctor: {problems} problem(s) found")
    return 0 if not problems else 1


def cmd_validate(args) -> int:
    """Validate config + sample sheet against the schemas and check input files."""
    import pandas as pd
    from snakemake.utils import validate

    from .samples import labels_csv_path, load_sample_sheet

    cfg = _load_config(Path(args.config))
    cfg["samples_csv"] = args.samples
    validate(cfg, str(SCHEMAS / "config.schema.yaml"))
    validate(pd.read_csv(args.samples), str(SCHEMAS / "samples.schema.yaml"))
    sheet = load_sample_sheet(args.samples, cfg.get("sequences_csv", "sequences.csv"))

    missing = [p for p in sheet.codon_fasta_by_sequence.values() if not Path(p).exists()]
    missing += [lp for s in sheet.samples if (lp := labels_csv_path(sheet, s, os.getcwd())) and not Path(lp).exists()]
    for p in missing:
        print(f"  MISSING input: {p}")
    print(f"validate: {len(sheet.samples)} sample(s), {len(sheet.sequences)} sequence set(s)")
    if missing:
        print(f"validate: {len(missing)} missing input file(s)")
        return 1
    print("validate: OK")
    return 0


def build_run_command(args, extra) -> list[str]:
    cmd = ["snakemake", "-s", str(SNAKEFILE)]
    if args.profile:
        cmd += ["--profile", args.profile]
    if args.cores or not args.profile:
        cmd += ["--cores", str(args.cores or "all")]
    if args.dry_run:
        cmd.append("--dry-run")
    config = [f"samples_csv={args.samples}"]
    if args.outdir:
        config.append(f"outdir={args.outdir}")
    cmd += list(extra) + ["--config", *config]
    return cmd


#: Rules ``aoc report`` may execute; everything upstream must already exist.
REPORT_RULES = ["SequenceRetention", "StandardizedTables", "StructureMap", "RunProvenance", "AOCReport",
                "ProjectIndex"]


def build_report_command(args, extra) -> list[str]:
    outdir = args.outdir or "results"
    target = str(Path(outdir) / "index.html")
    # Targets must precede the nargs options and --config. Report rules are
    # cheap and always rebuilt (so a newer AOC refreshes old reports); nothing
    # upstream is allowed to run.
    report_args = [target, "--allowed-rules", *REPORT_RULES, "--forcerun", *REPORT_RULES,
                   "--rerun-triggers", "mtime"]
    return build_run_command(args, report_args + list(extra))


def _require_standard(dirs) -> list[str]:
    missing = [d for d in dirs if not (Path(d) / "standard" / "analysis_status.csv").exists()]
    for d in missing:
        print(f"  no standardized tables in {d}/standard (run `aoc report` for it first)", file=sys.stderr)
    return missing


def cmd_compare_hyphy(args) -> int:
    from .compare import new_failures, write_comparison

    if _require_standard([args.a, args.b]):
        return 1
    res = write_comparison(args.a, args.b, args.out, tolerance=args.tolerance)
    s = res["summary"]
    gained = int(pd_sum(s, "gained"))
    lost = int(pd_sum(s, "lost"))
    borderline = int(pd_sum(s, "borderline"))
    changed = int(pd_sum(s, "changed"))
    print(f"compare-hyphy: {gained} call(s) gained, {lost} lost "
          f"({borderline} within ±{args.tolerance:g} of the threshold, {changed} beyond), "
          f"{int((~res['partitions']['same_span']).sum())} partition(s) differ -> {args.out}/index.html")
    failures = new_failures(res["status"])
    for r in failures.itertuples():
        print(f"  {r.sample_id} {r.method} partition {r.partition_id}: {r.status_a} -> {r.status_b}", file=sys.stderr)
    if args.fail_on_change and (changed or len(failures)):
        print(f"compare-hyphy: FAIL: {changed} call(s) changed beyond the tolerance, "
              f"{len(failures)} analysis(es) newly without a valid result", file=sys.stderr)
        return 3
    return 0


def cmd_cohort(args) -> int:
    from .cohort import write_cohort

    if _require_standard(args.results):
        return 1
    res = write_cohort(args.results, args.out)
    print(f"cohort: {len(res['gene_summary'])} gene(s) -> {args.out}/index.html")
    return 0


def pd_sum(df, col) -> float:
    if df is None or df.empty or col not in df.columns:
        return 0
    import pandas as pd

    return float(pd.to_numeric(df[col], errors="coerce").fillna(0).sum())


def cmd_run(args, extra) -> int:
    cmd = build_run_command(args, extra)
    print("+ " + " ".join(cmd), flush=True)
    return subprocess.call(cmd)


def main(argv=None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    extra: list[str] = []
    if "--" in argv:
        i = argv.index("--")
        argv, extra = argv[:i], argv[i + 1:]

    parser = argparse.ArgumentParser(prog="aoc", description="AOC selection-analysis workflow")
    sub = parser.add_subparsers(dest="command", required=True)

    sub.add_parser("version", help="print AOC version")

    p = sub.add_parser("doctor", help="check required executables and bundled files")
    p.add_argument("--config", default=str(DEFAULT_CONFIG))

    p = sub.add_parser("validate", help="validate config and sample sheet")
    p.add_argument("--samples", required=True)
    p.add_argument("--config", default=str(DEFAULT_CONFIG))

    p = sub.add_parser("run", help="run the Snakemake workflow (extra args after --)")
    p.add_argument("--samples", required=True)
    p.add_argument("--outdir")
    p.add_argument("--cores")
    p.add_argument("--profile")
    p.add_argument("--dry-run", "-n", action="store_true")

    p = sub.add_parser("report", help="rebuild tables and HTML reports from existing results")
    p.add_argument("--samples", required=True)
    p.add_argument("--outdir")
    p.add_argument("--cores")
    p.add_argument("--profile")
    p.add_argument("--dry-run", "-n", action="store_true")

    p = sub.add_parser("compare-hyphy", help="compare two result sets (e.g. two HyPhy versions)")
    p.add_argument("--a", required=True, help="reference results directory (validated HyPhy)")
    p.add_argument("--b", required=True, help="candidate results directory")
    p.add_argument("--out", default="hyphy_comparison")
    p.add_argument("--tolerance", type=float, default=0.0,
                   help="treat call changes whose q (or p) is within this distance of 0.10 as borderline")
    p.add_argument("--fail-on-change", action="store_true",
                   help="exit 3 if any call changed beyond the tolerance (for validation runs)")

    p = sub.add_parser("cohort", help="comparative atlas across one or more results directories")
    p.add_argument("--results", nargs="+", required=True)
    p.add_argument("--out", default="cohort")

    args = parser.parse_args(argv)
    if args.command == "version":
        return cmd_version(args)
    if args.command == "doctor":
        return cmd_doctor(args)
    if args.command == "validate":
        return cmd_validate(args)
    if args.command == "compare-hyphy":
        return cmd_compare_hyphy(args)
    if args.command == "cohort":
        return cmd_cohort(args)
    if args.command == "report":
        cmd = build_report_command(args, extra)
        print("+ " + " ".join(cmd), flush=True)
        return subprocess.call(cmd)
    return cmd_run(args, extra)


if __name__ == "__main__":
    sys.exit(main())
