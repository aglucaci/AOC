# AOC Agent Instructions

## Project purpose

AOC is a reproducible molecular-evolution workflow for characterizing natural
selection in protein-coding genes, built on Snakemake and HyPhy.

## Architecture

- `workflow/Snakefile` — entry point: config, includes, `rule all`.
- `workflow/rules/*.smk` — declarative rules, one file per stage
  (`common`, `preprocessing`, `recombination`, `labels`, `selection`,
  `tables`, `summary`, `report`). Rules call into `src/aoc/`; keep logic out of them.
- `src/aoc/` — importable Python: `samples`, `gard`, `labels`,
  `preprocessing`, `parsers/` (one module per HyPhy method), `tables`,
  `stats`, `plots`, `standard` (standardized tables + analysis status, CSV/Parquet), `qc`,
  `provenance`, `atlas` (interactive charts), `phylo` (tree backends, tip checks),
  `engines` (HyPhy command lines; the only place selection commands are built),
  `structure`, `compare`,
  `cohort`, `report`, `cli`.
- `docs/output-schema.md` — standardized output contract and coordinates.
- `config/config.yaml` + `config/schemas/` — configuration and its JSON Schemas.
- `profiles/local`, `profiles/slurm` — Snakemake execution profiles.
- `envs/AOC.yaml` (pins) + `envs/AOC.conda-lock.yml` (exact builds);
  `envs/rules/*.yaml` + `*.pin.txt` (per-rule envs, same pins); `Dockerfile`.
- `docs/reproducibility.md` — rule envs, container, tree backend, Parquet.
- `tests/` — unit tests and byte-for-byte regression tests
  (`tests/fixtures/tiny`, produced by AOC 1.8).

## Development commands

```bash
pytest -q                                   # unit + regression tests (fast)
pytest -q tests/test_regression_tiny.py     # scientific regression only
AOC_REQUIRE_BROWSER=1 pytest -q tests/test_report_browser.py  # reports in Chromium (Playwright)
aoc validate --samples tests/data/tiny_samples.csv
aoc run --samples tests/data/tiny_samples.csv --outdir /tmp/aoc -n   # dry run
aoc doctor                                  # executables + bundled files
aoc report --samples S --outdir R          # rebuild reports, no HyPhy rerun
aoc compare-hyphy --a A --b B [--tolerance 0.02 --fail-on-change]  # diff two result sets
aoc cohort --results R1 R2                  # cross-gene atlas
bash tests/test_installation.sh             # full tiny run (~5-15 min, needs HyPhy)
```

## Scientific invariants

- Preserve original HyPhy JSON outputs; parse, never rewrite them.
- Never equate missing or unparseable results with negative results
  (`aoc.standard.Status`: failed / invalid_output / partial are not negatives).
- Preserve sequence identifiers and coordinate mappings.
- Keep GARD partitions codon-aligned (`aoc.gard.codon_partitions`).
- Do not change statistical thresholds (`aoc.stats.LEGACY_ALPHA = 0.10`) silently.
- Do not change multiple-testing scope silently: FEL/MEME FDR is currently
  per partition, not per gene.
- Do not change scientific defaults or pinned scientific executables
  (hyphy, tn93, fasttree, macse, iqtree) without documentation and validation.
- FastTree stays the default tree builder; trees must pass
  `aoc.phylo.check_tree_tips` (tip names == alignment ids).
- Rule environments in `envs/rules/` must use the same pins as `envs/AOC.yaml`;
  regenerate pin files with `scripts/pin_rule_envs.py`.
- HyPhy is not bit-reproducible between runs: compare runs with a tolerance,
  never byte-for-byte (`docs/reproducibility.md`).
- New selection backends go in `aoc.engines` and need `aoc compare-hyphy`
  validation; HyPhy 2.5 command lines are pinned by `tests/test_v23.py`.
- Add a HyPhy version to `aoc.standard.TESTED_HYPHY_RUNTIMES` only after an
  `aoc compare-hyphy` validation against 2.5.74, documented in the PR.
- Structure mapping must never shift coordinates silently: keep the
  alignment-width check and report identity/coverage.

## Coding requirements

- Typed, pure functions in `src/aoc/`; rules stay declarative.
- No duplicated parser or plotting logic.
- Do not introduce unnecessary dependencies.
- Add a regression test for every scientific bug fix.
- Update `config/schemas/` when configuration keys change.
- Update `docs/output-schema.md` (and `aoc.standard.SCHEMA_VERSION`) when
  standardized output columns or semantics change.
- `tests/test_regression_tiny.py` must pass unchanged for refactors. If a
  deliberate scientific change breaks it, regenerate the expected files and
  explain the difference in the PR.

## Dependency updates

- Use stable releases; edit `envs/AOC.yaml`, then regenerate the lockfile
  (command in `DEVELOPER_NOTES.md`). CI fails if they are out of sync.
- Run the scientific regression tests and document numerical differences.

## Completion requirements

- All tests pass and the dry run succeeds.
- Changes are documented.
- Changes to selection models, thresholds, branch-label semantics or
  coordinate transforms receive human scientific review.
- Never weaken tests or suppress errors merely to make CI pass.

## Development efficiency

- Inspect only task-relevant files.
- Use targeted repository searches.
- Make the smallest correct change.
- Reuse existing components and dependencies.
- Avoid unrelated refactoring.
- Do not inspect generated datasets or caches unless required.
- Run targeted tests first.
- Avoid repeated builds.
- Avoid redundant command execution.
- Do not install unnecessary dependencies.
- Obtain approval before expensive external API calls.
- Complete only the requested scope.
- Plan substantial architectural changes before implementing them.
- Keep responses concise.
- Stop when acceptance criteria are satisfied.
