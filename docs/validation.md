# Real-data validation (AOC 2.3)

The tiny regression fixtures check parsers and tables byte-for-byte. They do
not show that a full run on real data still gives the same scientific
answers. The validation baseline does: a complete AOC 2.3 run of a real gene
whose calls new runs must reproduce within a tolerance.

## Datasets

| Dataset | Where | Sequences | Length | Labels | Runtime (measured) |
|---|---|---|---|---|---|
| BDNF-64 | CI and local | 64 (16 after clustering) | 1.2 kb | 20 Test sequences, 6 retained | 1 h 39 min on 4 cores (Apple silicon, sharing the machine with the ACE2 run) |
| ACE2-32 | Local only | 32 (19 after clustering) | 4.8 kb | none | over 7 h; GARD alone takes most of it |

- **BDNF-64** is labelled, so all six methods run, including RELAX and
  Contrast-FEL on the Test branches. Sample sheet:
  `tests/fixtures/validation/samples.csv`.
- **ACE2-32** exercises a long alignment with strong recombination signal.
  GARD's search alone exceeds GitHub's 6-hour job limit, so it is a local
  reference, not a CI gate. Sample sheet:
  `tests/fixtures/validation/samples_local.csv`.

## Baseline

`tests/fixtures/validation/baseline/` holds the project-level standardized
tables (`standard/*.csv`) of the BDNF-64 run, and the software versions that
produced them (`provenance/software_versions.json`; HyPhy 2.5.74, AOC 2.3.0).
The HyPhy JSON files are not committed; the tables are what is compared.

`tests/test_v23.py` checks, in the normal test suite, that the baseline is
complete, that every analysis has a valid result, that RELAX and
Contrast-FEL ran rather than being skipped, and that a self-comparison passes
the gate.

## The gate

`.github/workflows/validation.yml` installs the locked environment, runs
BDNF-64 from scratch and compares it with the baseline:

```bash
aoc run --samples tests/fixtures/validation/samples.csv --outdir validation_results
aoc compare-hyphy --a tests/fixtures/validation/baseline --b validation_results \
  --out validation_comparison --tolerance 0.02 --fail-on-change
```

It runs on demand (workflow_dispatch), monthly, and on pull requests
labelled `validation`. It fails (exit 3) when:

- a site or branch call is gained or lost and its deciding q (or p) value is
  more than 0.02 away from α = 0.10 in both runs; or
- an analysis that had a valid result in the baseline is now `failed`,
  `invalid_output` or `partial`.

The comparison report is uploaded as the `validation-comparison` artifact.

To run the same check locally, with ACE2-32 as well:

```bash
aoc run --samples tests/fixtures/validation/samples.csv --outdir val_bdnf
aoc compare-hyphy --a tests/fixtures/validation/baseline --b val_bdnf --tolerance 0.02 --fail-on-change
aoc run --samples tests/fixtures/validation/samples_local.csv --outdir val_ace2   # several hours
```

## Why a tolerance of 0.02

HyPhy is not bit-reproducible (`docs/reproducibility.md`).

- Rerunning FEL on identical inputs changed site p-values by up to 0.02 on
  the tiny dataset; changing the thread count changed them by at most 0.0003.
- GARD is a stochastic search. Two BDNF-64 runs placed the breakpoints at
  nucleotides 369, 414 and 519, and 369, 417 and 513. Branch- and gene-level
  results are compared only for partitions whose spans are identical in both
  runs; the others are listed in the report.
- Site calls are compared at every alignment position. Their q-values are
  corrected per partition, so a moved breakpoint can shift q-values for sites
  near it. This is the most likely source of false alarms.

Limitations, stated plainly:

- The run-to-run noise on BDNF-64 itself has not yet been measured with two
  identical labelled runs. The first scheduled CI runs will show whether 0.02
  is enough; if they flag only flips caused by moved breakpoints, the right
  fix is to compare sites within identical partitions only, not to widen the
  tolerance.
- The GitHub runtime is an estimate from the local run; standard runners have
  4 cores.

## Updating the baseline

Regenerate the baseline only for a deliberate scientific change (a new
HyPhy version, a changed default, a bug fix that changes calls), and explain
the difference in the pull request:

```bash
aoc run --samples tests/fixtures/validation/samples.csv --outdir val_new
aoc compare-hyphy --a tests/fixtures/validation/baseline --b val_new --tolerance 0.02
cp val_new/standard/{site_selection,branch_selection,gene_selection,partition_metadata,analysis_status,project_summary}.csv \
   tests/fixtures/validation/baseline/standard/
```

Copy `val_new/provenance/software_versions.json` too, removing local paths
(`conda_prefix`, `executables`).

The 2.3 baseline was produced after the branch-label fix in 2.3. Runs of
BDNF-64 with earlier AOC versions labelled no Test branches and are not
comparable with it.
