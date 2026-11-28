# AOC standardized outputs (schema 1.0)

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
  provenance/
    run_manifest.json                AOC version, git commit, config, statistics
    software_versions.json           conda + Python package versions, executable paths
    input_checksums.tsv              SHA-256 of sample sheets, FASTA and label inputs
  sequences/{sequence}/{sequence}.retention.csv
  {sample}/
    standard/                        same five tables for one sample
    report/
      index.html                     self-contained interactive report
      landscape.vl.json              Vega-Lite spec of the selection landscape
```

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

`sample_id, sequence_id, method, method_version, partition_id, status, message,
n_tested, n_significant, significance_basis, threshold, correction_scope,
source_file`

`source_file` is relative to the results directory.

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

## Known legacy discrepancy (not changed)

The legacy aBSREL table (`*.AOC.ABSREL_Results.csv`) has two columns that read
keys HyPhy 2.5 does not write:

- `Raw P-value` is always empty. It reads `P-value`; HyPhy writes `Uncorrected P-value`.
- `Rate classes` is always 0. It counts `omega*` keys; HyPhy writes `Rate classes` and `Rate Distributions`.

`branch_selection` reads the correct keys. Significance calls are unaffected
because both tables use `Corrected P-value`. The legacy columns are left as they
are so `tests/test_regression_tiny.py` stays byte-identical. Fixing them is a
scientific change and needs review.
