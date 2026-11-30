# Developer and Technical Notes

This document is for contributors who want to understand how AOC is organized,
how to make changes safely, and how the workflow fits together internally.
User-facing installation and execution instructions live in `README.md`; issue
reporting and community expectations live in `CONTRIBUTING.md`.

## Contributing

### Development setup

Start from a clean checkout and install the AOC environment:

```bash
bash install.sh AOC envs/AOC.yaml
conda activate AOC
```

Run the smoke test before making changes so you know the local environment is
healthy:

```bash
bash tests/test_installation.sh
```

For a dry run against the default sample sheet:

```bash
bash run_AOC.sh --samples samples.csv --dry-run
```

### Dependencies and lockfile

`envs/AOC.yaml` holds the version pins; `envs/AOC.conda-lock.yml` holds the
exact builds for linux-64, osx-64 and osx-arm64. After editing `envs/AOC.yaml`,
regenerate the lockfile (CI fails if they are out of sync):

```bash
conda-lock lock -f envs/AOC.yaml --lockfile envs/AOC.conda-lock.yml \
  --virtual-package-spec envs/virtual-packages.yml -p linux-64 -p osx-64 -p osx-arm64
```

`envs/virtual-packages.yml` raises the macOS minimum to 12, which
pyarrow 26 requires.

Per-rule environments (`envs/rules/*.yaml`, used with `--sdm conda`) repeat
the same pins; after changing one, regenerate its exact-build pin files:

```bash
python scripts/pin_rule_envs.py
```

The container image (`Dockerfile`) is built from the linux-64 lockfile and
published by `.github/workflows/container.yml` on `v*` tags. See
`docs/reproducibility.md`.

The scientific executables (`hyphy`, `tn93`, `fasttree`, `macse`, `iqtree`) are pinned to
validated versions. Upgrading them can change biological results, so treat it
as a separate change with before/after comparison on the BDNF/ACE2 datasets.

### Contribution workflow

1. Open an issue or discussion for substantial workflow, dependency, output
   schema, or scientific-method changes.
2. Create a topic branch from the current development branch.
3. Keep changes scoped. Avoid mixing workflow behavior, documentation updates,
   and broad refactors in one pull request unless they are tightly coupled.
4. Update tests or add a small fixture when changing parsing, path resolution,
   branch-label behavior, summarization logic, or command generation.
5. Run the relevant checks and include the commands in the pull request.
6. Document any changed input columns, config keys, output paths, or method
   behavior in `README.md` and this file as appropriate.

### Coding conventions

- Prefer explicit output paths: shared sequence artifacts under
  `results/sequences/{sequence}/` and sample-specific artifacts under
  `results/{sample}/`.
- Keep Snakemake rules deterministic: declare all important inputs and outputs,
  write logs, and avoid relying on hidden files.
- Use `config/config.yaml` for paths, executable names, and tunable parameters
  that users may need to override.
- Put Python logic in `src/aoc/` as plain, typed functions and call it from
  rules; keep `.smk` files declarative. See `AGENTS.md` for scientific
  invariants.
- Preserve backward compatibility for existing `samples.csv` files where
  possible. If compatibility cannot be preserved, update the README and include
  a migration note.
- Keep generated outputs out of version control unless they are small,
  intentional fixtures.

### Tests and validation

```bash
pytest -q                          # unit + regression tests (seconds)
aoc validate --samples tests/data/tiny_samples.csv
bash tests/test_installation.sh    # full tiny run with HyPhy (minutes)
```

`tests/test_regression_tiny.py` checks that parsers, tables, the selection
overview and GARD partitioning reproduce AOC 1.8 output byte-for-byte from the
fixtures in `tests/fixtures/tiny/`. Refactors must keep it passing unchanged;
deliberate scientific changes regenerate the expected files and explain the
difference in the pull request.

Use `tests/data/tiny_samples.csv` and `tests/data/tiny.fasta` for quick workflow
checks. Larger biological examples belong under `data/` only when they are
small enough to be practical for repository users.

`tests/test_v23.py` pins the HyPhy command lines built by `aoc.engines`
to the ones AOC 2.2 ran. The real-data validation workflow
(`.github/workflows/validation.yml`, manual, monthly, or PRs labelled
`validation`) reruns the baseline samples and compares them with
`aoc compare-hyphy --tolerance 0.02 --fail-on-change`; see
`docs/validation.md`.

When changing the workflow, validate at least one labeled and one unlabeled
sample if the change touches branch labels, RELAX, CFEL, tree labeling, or
selection-method command arguments.

### Pull request checklist

- The affected workflow path has been run or dry-run.
- New or changed outputs are documented.
- Config defaults remain sensible for local runs and Slurm runs.
- Logs are written for new rules or command wrappers.
- Tests cover changed parser or summarization behavior.
- The pull request explains any scientific assumption, statistical threshold,
  or HyPhy option that changed.

## Software Architecture

### High-level design

AOC is a Snakemake-driven analysis pipeline. Snakemake rules (split by stage
under `workflow/rules/`) handle orchestration; parsing, statistics, plotting and
validation live in the importable `aoc` package under `src/aoc/`. HyPhy batch
files and shell wrappers cover the external tools.

The core flow is:

```text
samples.csv
  -> codon-aware alignment and cleanup
  -> duplicate removal and TN93 downsampling
  -> GARD recombination analysis
  -> dynamic partition FASTA generation
  -> per-partition tree inference and optional branch labeling
  -> HyPhy selection analyses
  -> tables, plots, merged summaries, and HTML reports
```

### Repository layout

- `workflow/Snakefile`: entry point (config, includes, `rule all`).
- `workflow/rules/`: rules by stage — `common` (config, sample sheet, paths),
  `preprocessing`, `recombination`, `labels`, `selection`, `tables`, `summary`,
  `report` (standardized tables, QC, provenance, HTML reports).
- `src/aoc/`: Python package — `samples`, `gard`, `labels`, `preprocessing`,
  `parsers/` (one module per HyPhy method), `tables`, `stats`, `plots`,
  `standard` (method-independent tables + analysis status), `qc`, `provenance`,
  `atlas` (interactive Vega-Lite charts), `structure` (reference numbering,
  PDB mapping), `compare` (two result sets), `cohort` (cross-gene atlas),
  `report`, and the `aoc` CLI (`cli`).
- `docs/output-schema.md`: standardized output contract and coordinate conventions.
- `config/schemas/`: JSON Schemas for the config and `samples.csv`.
- `profiles/`: Snakemake execution profiles (`local`, `slurm`).
- `config/config.yaml`: default runtime configuration, tool paths, output root,
  GARD settings, TN93 settings, and MACSE memory settings.
- `run_AOC.sh`: local command-line wrapper around Snakemake.
- `submit_AOC.slurm`: example Slurm entry point.
- `install.sh`: environment installer and smoke-test helper.
- `envs/AOC.yaml`: conda environment specification.
- `scripts/`: standalone helper scripts and HyPhy batch files called by rules.
- `software/`: bundled HyPhy utilities such as LabelTrees and duplicate removal.
- `tests/`: smoke tests, unit tests, and tiny workflow fixtures.
- `data/`: small example datasets.
- `JOSS/`: manuscript and publication assets.

### Configuration and inputs

AOC supports two input modes. The legacy mode keeps the FASTA path directly in
`samples.csv`:

```text
sample,codon_fasta,sequence_labels_csv
```

The shared-sequence mode separates foreground test samples from reusable FASTA
inputs:

```text
sample,sequence,sequence_labels_csv
```

paired with `sequences.csv`:

```text
sequence,codon_fasta
```

The Snakefile reads this file through the `samples_csv` config key. Each row
defines a sample-specific execution branch. In shared-sequence mode, the
`sequence` value identifies the shared preprocessing/GARD/tree branch. The
`sample` value becomes the sample-specific output directory name under the
configured output root, which defaults to `results/`.

If `sequence_labels_csv` is omitted or blank, the sample is treated as
unlabeled. Labeled samples are used to build a header map and a Test-branch list
for branch-aware HyPhy methods.

Important config keys include:

- `samples_csv`: sample sheet path.
- `sequences_csv`: sequence-to-FASTA sheet path for shared-sequence mode.
- `outdir`: output root.
- `hyphy`, `hyphy_mpi`, `mpirun`, `fasttree`, `macse_launcher`: executable
  names or paths.
- `gard_processors`: MPI ranks for GARD.
- `tn93_threshold`, `tn93_max_seqs`: TN93 clustering controls.
- `preserve_test_sequences`: protects labeled Test records during duplicate
  removal and TN93 clustering.
- `require_test_sequences`: whether labeled samples must produce Test branches.
- `macse_*`: Java heap and memory tuning for MACSE.

### Workflow stages

#### 1. Preprocessing

The preprocessing rules produce a cleaned codon alignment for each sequence:

1. `macse`: runs MACSE for codon-aware alignment and amino-acid output.
2. `cln`: runs HyPhy CLN on the codon alignment.
3. `strike_ambigs_msa`: removes or masks ambiguous alignment content.
4. `remove_duplicates_msa`: removes duplicate sequences with the bundled HyPhy
   duplicate-removal utility. When `preserve_test_sequences` is enabled, any
   missing Test records are restored from the pre-deduplicated alignment.
5. `tn93_cluster`: clusters and limits retained sequences before recombination
   analysis while retaining protected Test records.

These steps write sequence-local files under `results/sequences/{sequence}/` and
logs under `results/logs/`.

#### 2. Recombination and dynamic partitions

`recombination` runs HyPhy GARD through MPI and produces both the GARD JSON and
`.best-gard` breakpoint file.

The `parse_gard` checkpoint reads the `.best-gard` file, creates codon-aligned
partition FASTA files, and writes a manifest under:

```text
results/sequences/{sequence}/gard/segments/
results/sequences/{sequence}/gard/segments.json
```

This checkpoint is what makes downstream partition fan-out dynamic. Helper
functions read the sequence manifest to discover the actual partitions for each
sample that points at that sequence.

#### 3. Branch-label preparation

For samples with a labels CSV, `build_header_map_and_test_list` sanitizes labels
and sequence headers into HyPhy-safe names. It writes:

```text
results/{sample}/{sample}.sequence_header_map.csv
results/{sample}/{sample}.test_sequences.txt
```

If a sample has no labels, helper functions create or use an empty test-list
file. RELAX and CFEL then emit skipped JSON placeholders instead of failing.

#### 4. Per-partition phylogenetics and selection analyses

For each GARD partition:

1. `fasttree_partition` builds one shared nucleotide tree per sequence partition
   with FastTree (default), or `iqtree_partition` with IQ-TREE when
   `tree_builder: iqtree`. The labelling step checks that the tree's tips
   equal the alignment ids (`aoc.phylo.check_tree_tips`).
2. `label_tree_TestForeground_partition` labels Test branches per sample when a non-empty
   test list exists.
3. Selection rules run HyPhy methods:
   - `FEL_partition`
   - `MEME_partition`
   - `ABSREL_partition`
   - `BUSTEDS_MH_partition`
   - `RELAX_partition`
   - `CFEL_partition`

Every HyPhy command line comes from `aoc.engines` (`selection_command` in
`common.smk`); rules never assemble HyPhy arguments themselves. With
`hyphy_threads` set, each job declares that many threads and passes `CPU=N`.

FEL, MEME, aBSREL, and BUSTED-S-MH can run without labels. RELAX and CFEL
require branch labels and are skipped with explicit placeholder JSON when no
Test list exists.

#### 5. Tables, plots, and summaries

Partition JSON files are converted into CSVs under:

```text
results/{sample}/tables/part{part}/
```

FEL and MEME also produce partition-level plots under:

```text
results/{sample}/visualizations/part{part}/
```

Merge rules combine partition-level tables into sample-level tables:

```text
results/{sample}/tables/{sample}.AOC.merged_*_Results.csv
```

`SelectionOverviewTable` builds a compact cross-method overview, and
`executive_summary` writes:

```text
results/{sample}/summary/executive_summary.html
```

`rules/report.smk` adds the AOC 2.0 outputs:

- `StandardizedTables` writes `results/{sample}/standard/*.csv` from the HyPhy
  JSON files and the GARD manifest.
- `SequenceRetention` writes `results/sequences/{sequence}/{sequence}.retention.csv`.
- `RunProvenance` writes `results/provenance/`.
- `AOCReport` writes `results/{sample}/report/index.html`.
- `ProjectIndex` writes `results/index.html` and `results/standard/`.

`StructureMap` writes `results/{sample}/structure/` for samples with
`reference_sequence` (and optionally `structure_pdb`/`structure_chain`).

`aoc report` runs only these rules, always rebuilding them
(`--allowed-rules`, `--forcerun`, `--rerun-triggers mtime`). Reports can
therefore be refreshed with a newer AOC without re-running HyPhy.

To validate a new HyPhy, run both versions and use
`aoc compare-hyphy --tolerance 0.02`, alongside two runs of the same version
to show the run-to-run noise. Then
add the version to `aoc.standard.TESTED_HYPHY_RUNTIMES` and document the
differences in the PR. The Mol* version used by `structure.html` is
`aoc.report.MOLSTAR_VERSION`.

### Output contract

The output layout is part of AOC's practical API. Downstream users may rely on:

- `results/{sample}/selection/part{part}/*.json`
- `results/{sample}/tables/part{part}/*.csv`
- `results/{sample}/tables/{sample}.AOC.merged_*_Results.csv`
- `results/{sample}/tables/{sample}.selection_overview.csv`
- `results/{sample}/visualizations/{sample}.FEL.merged.png`
- `results/{sample}/visualizations/{sample}.MEME.merged.png`
- `results/{sample}/summary/executive_summary.html`
- `results/sequences/{sequence}/gard/segments.json`
- `results/sequences/{sequence}/trees/part{part}/FastTree.treefile` (`IQTREE.treefile` with IQ-TREE)
- `results/{sample}/standard/*.{csv,parquet}`, `results/standard/*.{csv,parquet}` (schema in
  `docs/output-schema.md`; bump `aoc.standard.SCHEMA_VERSION` on changes)
- `results/{sample}/report/index.html`, `results/index.html`
- `results/provenance/*`

If a change renames, removes, or changes the schema of any of these files, treat
it as a user-facing change and document it.

### External tool boundary

AOC delegates scientific heavy lifting to established external tools:

- MACSE for codon-aware alignment.
- HyPhy for cleaning, GARD, branch labeling helpers, and selection analyses.
- FastTree for per-partition tree inference.
- TN93-based clustering via `scripts/tn93_cluster.py`.
- Altair and `vl-convert-python` for local plot rendering.

The Snakefile is responsible for orchestration, path conventions, branching
logic, parsing, and result aggregation. Avoid reimplementing external method
behavior in Python unless the goal is to parse, validate, or summarize outputs.

### Common extension points

To add a new selection method:

1. Add the method's command line to the engine in `src/aoc/engines.py`
   (and to `SELECTION_METHODS` there), then add a per-partition rule in
   `workflow/rules/selection.smk` that consumes `_partition_fasta` and the
   labeled tree and uses `params: cmd=selection_command("X")`. Give the rule
   Slurm resources in `profiles/slurm/config.v8+.yaml`, or add it to
   `localrules` if it is lightweight.
2. Add a parser module under `src/aoc/parsers/` (JSON dict -> DataFrame) and
   export it from `src/aoc/parsers/__init__.py`.
3. Add a table rule in `workflow/rules/tables.smk` that calls the parser.
4. Add merge and overview logic (`src/aoc/tables.py`) if the result should
   appear in sample-level summaries.
5. Add README documentation for method purpose, output files, and interpretation.
6. Add parser tests with a trimmed JSON fixture under `tests/fixtures/`.

To add a new config option:

1. Add a default and comment in `config/config.yaml`.
2. Add it to `config/schemas/config.schema.yaml`.
3. Read it through `config.get(...)` in `workflow/rules/common.smk` and pass it
   to `aoc` functions as an argument.
4. Document when users should change it.
5. Keep the default compatible with local runs.

To change input sample metadata:

1. Update `config/schemas/samples.schema.yaml` and `aoc.samples.load_sample_sheet`.
2. Update `README.md` input examples.
3. Add or update tiny fixtures in `tests/data/`.
4. Validate both labeled and unlabeled sample rows.

### Design constraints

- The workflow should remain runnable from the repository root with
  `bash run_AOC.sh --samples samples.csv`.
- Outputs should keep the sequence/sample split: shared sequence artifacts under
  `results/sequences/{sequence}/`, sample-specific artifacts under
  `results/{sample}/`, and selection outputs partition-aware.
- Dynamic partitions should continue to flow through the GARD manifest rather
  than hard-coded partition counts.
- Labeled and unlabeled samples should both be first-class modes.
- HPC support should avoid assumptions that break local execution.
- Logs should be sufficient to diagnose external-tool failures without rerunning
  with ad hoc debug flags.
