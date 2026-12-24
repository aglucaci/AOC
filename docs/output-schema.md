# AOC standardized outputs (schema 1.1)

AOC 2.0 adds a method-independent representation of every analysis next to the
legacy per-method CSVs, which are unchanged. The new tables are built directly
from the original HyPhy JSON files (`aoc.standard`); the JSON files are never
modified.

```text
results/
  index.html                         project index (all samples)
  standard/                          all samples concatenated
    site_selection.csv
    branch_selection.csv
    gene_selection.csv
    partition_metadata.csv
    analysis_status.csv
    project_summary.csv              one row per sample
    *.parquet                        same tables as Parquet (AOC 2.2, `parquet: true`)
  provenance/
    run_manifest.json                AOC version, git commit, config, statistics
    software_versions.json           conda + Python package versions, executable paths
    input_checksums.tsv              SHA-256 of sample sheets, FASTA and label inputs
  sequences/{sequence}/{sequence}.retention.csv
  {sample}/
    standard/                        same five tables for one sample (CSV + Parquet)
    report/
      index.html                     self-contained interactive report
      landscape.vl.json              Vega-Lite spec of the selection landscape
```

Since AOC 2.2 each table is also written as Parquet with the same columns and
values, unless `parquet: false`. Each Parquet file stores `aoc_schema_version`
in its metadata. See `docs/reproducibility.md`.

## Coordinates

| Column | Meaning |
|---|---|
| `partition_site` | 1-based codon within a GARD partition, as reported by HyPhy |
| `alignment_site` | 1-based codon in the analysed codon alignment (`sequences/{sequence}/{sequence}.RD.SA.codons.cln.fa`) |
| `start_nt`, `end_nt` | 1-based, inclusive nucleotide span of a partition in that alignment |

`alignment_site = start0 / 3 + partition_site`, where `start0` is the 0-based
partition start in `gard/segments.json`. Partitions are codon-aligned, and AOC
raises an error if a start is not a multiple of 3. No reference-sequence
coordinate is reported yet.

## Statistics

The threshold is `aoc.stats.LEGACY_ALPHA = 0.10` for every call.

| Method | `significance_basis` | `correction_scope` | Call |
|---|---|---|---|
| FEL | `q_value` | `partition_bh`: Benjamini–Hochberg within each partition | `pervasive_positive` (β > α) / `pervasive_negative` (β < α) |
| MEME | `q_value` | `partition_bh` | `episodic_positive` |
| Contrast-FEL | `p_value` | `none` (raw p, as in legacy AOC) | `branch_set_difference` |
| aBSREL | `q_value` | `partition_holm_hyphy`: HyPhy's Holm–Bonferroni corrected p | `significant` per branch |
| BUSTED-S-MH, RELAX | — | `none` | No call; p-values only |

These match the legacy tables and the selection overview. q-values are not
re-corrected across a gene.

## Analysis status

Each (sample, partition, method) has exactly one row in `analysis_status`:

| `status` | Meaning |
|---|---|
| `success` | Valid output. At least one significant result, or the method makes no call (gene-level). |
| `no_significant` | Valid output, and every tested hypothesis is non-significant. |
| `skipped` | Method not applicable, e.g. RELAX or Contrast-FEL without Test branches. |
| `failed` | Expected result file is missing. |
| `invalid_output` | The file exists but cannot be parsed, or contains no results. |
| `partial` | Parsed, but some tested hypotheses have no p-value. |

`failed`, `invalid_output` and `skipped` analyses add no rows to the result
tables, and their `n_significant` is empty, not 0. Missing results are never
reported as negative results.

## Tables

### `site_selection`

`sample_id, sequence_id, method, method_version, partition_id, partition_site,
alignment_site, alpha, beta, omega, branches_under_selection, p_value, q_value,
correction_scope, significance_basis, threshold, significant, selection,
source_file`

- `alpha`, `beta`: synonymous and non-synonymous rates. For MEME, `beta` is β⁺.
- `omega`: FEL dN/dS MLE.
- `branches_under_selection`: MEME's approximate count of branches with EBF ≥ 100.

### `branch_selection` (aBSREL)

`sample_id, sequence_id, method, method_version, partition_id, branch_id,
branch_set, rate_classes, omega_max, p_value, q_value, correction_scope,
significance_basis, threshold, significant, source_file`

- `p_value`: HyPhy's uncorrected p-value.
- `q_value`: HyPhy's corrected p-value.
- `omega_max`: the largest ω among the branch's rate classes.
- `branch_set`: HyPhy's tested label.

Background branches have no p-value by design.

### `gene_selection` (BUSTED-S-MH, RELAX)

`sample_id, sequence_id, method, method_version, partition_id, lrt, p_value, k,
selection_shift, tested_branches, background_branches, source_file`

### `partition_metadata`

`sample_id, sequence_id, partition_id, start_nt, end_nt, length_nt, n_codons,
first_alignment_site, last_alignment_site`

### `analysis_status`

`sample_id, sequence_id, method, method_version, hyphy_runtime, partition_id,
status, message, n_tested, n_significant, significance_basis, threshold,
correction_scope, source_file`

- `source_file` is relative to the results directory.
- `hyphy_runtime` (added in schema 1.1) is the HyPhy version that wrote the JSON
  file, taken from its top-level `runtime` field.
- If that version is not in `aoc.standard.TESTED_HYPHY_RUNTIMES` (currently
  2.5.74), the result is still parsed. `message` then says "untested HyPhy
  runtime …" and the reports show a warning. See "Validating a HyPhy upgrade"
  below.

## Reports

`{sample}/report/index.html` is a single file containing:

- An overview, with alerts for failed or partial analyses.
- The integrated selection landscape: FEL, MEME and Contrast-FEL on alignment
  codons, with GARD partition bands, drag-to-zoom and click-to-mark-codon.
- aBSREL branches, gene-wide tests, GARD model improvements, sequence retention
  QC, analysis status and provenance.

Vega, Vega-Lite and Vega-Embed are inlined from `vl-convert`, so the report
opens offline and sends no data anywhere. `results/index.html` links every
sample report and shows a samples × methods heatmap.

To rebuild the tables and reports for an existing results directory without
re-running alignment, GARD or HyPhy:

```bash
aoc report --samples samples.csv --outdir results
```

This works for results produced by older AOC versions as long as the HyPhy JSON
files and `gard/segments.json` are present.

## Reference numbering and 3D structures (AOC 2.1)

Optional columns in `samples.csv`:

| Column | Meaning |
|---|---|
| `reference_sequence` | Sequence used for residue numbering. Give its id or accession prefix as in the input FASTA, e.g. `NM_001709.5`. |
| `structure_pdb` | PDB or mmCIF file to map results onto. Requires `reference_sequence` and `structure_chain`. |
| `structure_chain` | Chain id in `structure_pdb` |

The mapping runs in two steps (`aoc.structure`):

- **Alignment to reference.** Uses the reference row of the MACSE codon
  alignment (`{sequence}.codons.fa`), which has the same columns as the
  analysed alignment; AOC raises an error if the widths differ.
  - `reference_site` counts reference codons that are not gaps, so it is the
    residue number in the reference protein as supplied.
  - Ambiguous codons count as residues and translate to `X`.
  - Codons containing a MACSE frameshift (`!`) get no residue number.
- **Reference to structure.** A global protein alignment (BLOSUM62, gap
  open −10, extend −0.5) to the chain's standard residues in the first model.
  - `pdb_residue` is the author residue number plus insertion code.
  - Identity and coverage are reported. The report warns when identity is
    below 90% or coverage below 50%.

Outputs are written to `results/{sample}/structure/`:

| File | Content |
|---|---|
| `residue_map.csv` | `alignment_site, reference_site, reference_codon, reference_aa, pdb_chain, pdb_residue, pdb_aa, identical` |
| `residue_evidence.csv` | One row per residue: `max_neg_log10` (strongest −log10 q, or p for Contrast-FEL, across methods), the significant `call`, and which `methods` made it |
| `annotated.pdb` | A copy of the structure with `max_neg_log10` in the B-factor column (0 where there is no data). The input file is not modified. |
| `selection.cxc`, `selection.pml` | ChimeraX and PyMOL scripts that colour residues by evidence and show significant residues as spheres |
| `structure_info.json` | Resolved reference id, aligned pairs, identity and coverage |

When a residue has several calls, one is shown, in this order:
pervasive positive, episodic positive, Contrast-FEL, pervasive negative.

The sample report gains a **Structure** tab, plus `report/structure.html`, a
Mol* viewer coloured by B-factor.

- Mol* is pinned to `aoc.report.MOLSTAR_VERSION` and loaded from
  `cdn.jsdelivr.net`, so this one page needs internet access. The structure
  itself is embedded in the page and is not uploaded.
- Every other report page still works offline.

## Validating a HyPhy upgrade (AOC 2.1)

HyPhy 3 has not been released; the pinned version is 2.5.74. To evaluate any
other HyPhy build, run the same samples twice and compare:

```bash
aoc run --samples samples.csv --outdir results_2.5.74
printf 'hyphy: /path/to/hyphy\nhyphy_mpi: /path/to/HYPHYMPI\n' > candidate.yaml
aoc run --samples samples.csv --outdir results_candidate -- --configfile candidate.yaml
aoc compare-hyphy --a results_2.5.74 --b results_candidate --out hyphy_comparison
```

`compare-hyphy` writes `sites.csv`, `branches.csv`, `genes.csv`,
`partitions.csv`, `status.csv`, `summary.csv` and an `index.html` with:

- p-value deltas;
- calls gained or lost;
- status changes;
- an A-vs-B scatter plot.

Matching rules:

- Sites are matched on `alignment_site`, so they stay comparable when GARD
  places breakpoints differently. Their q-values are still partition-scoped,
  so a moved breakpoint can change q without any change in the method.
- Branch- and gene-level results are compared only within partitions whose
  spans are identical in both runs.

GARD is stochastic, so two runs of the same version can differ. Compare
against a repeat run of the validated version to see the baseline noise.

## Cohort atlas (AOC 2.1)

```bash
aoc cohort --results results_geneset1 results_geneset2 --out cohort
```

This combines the project-level standardized tables of any number of results
directories. If two runs contain the same sample name, the later one is
prefixed with its directory name as `run:sample`.

It writes:

- `gene_summary.csv`: per gene, site rates per method, FEL
  positive/negative counts and median dN/dS, aBSREL branch counts, the
  minimum BUSTED-S-MH/RELAX p-value, and the number of problem analyses.
- `site_concordance.csv`: which methods call each significant codon.
- The concatenated tables.
- `index.html`, with selection rates, an UpSet-style method-concordance
  chart and the distribution of FEL dN/dS per gene.

Rates use only analyses with valid output. Failed, invalid and partial
analyses are counted in `problem_analyses` and are never treated as zero.

## Legacy aBSREL columns (fixed in AOC 2.3)

Up to AOC 2.2, three columns of the legacy aBSREL table
(`*.AOC.ABSREL_Results.csv`) read keys that HyPhy 2.5 does not write:

- `Raw P-value` was always empty (it read `P-value`).
- `Rate classes` was always 0 (it counted `omega*` keys).
- `omega_max` was always empty.

Since 2.3 they read `Uncorrected P-value`, `Rate classes` and
`Rate Distributions`. These are the same values as in `branch_selection`;
both tables use `aoc.parsers.absrel`.

- The older keys are still used as fallbacks.
- Significance calls are unchanged, because they were, and still are, based
  on `Corrected P-value`.
- `omega_max` can be 1e10. That is HyPhy's upper bound for ω, reported for
  branches with essentially no synonymous change.

The legacy aBSREL tables are not part of the default targets. They are built
only when requested, for example:

```bash
snakemake -s workflow/Snakefile results/{sample}/tables/{sample}.AOC.merged_ABSREL_Results.csv \
  --forcerun TableABSREL_partition MergeABSRELCSVs \
  --cores 4 --rerun-triggers mtime --config samples_csv=samples.csv outdir=results
```

`--forcerun` also refreshes tables written by earlier versions. `--rerun-triggers mtime`
keeps the existing HyPhy JSON files from being recomputed.
