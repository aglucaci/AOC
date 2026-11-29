#!/usr/bin/env bash
set -euo pipefail

echo "Running AOC installation test..."

# Clean previous test
rm -rf tests/tmp_output

# Run minimal workflow
snakemake \
  --cores 1 \
  --snakefile workflow/Snakefile \
  --config samples_csv=tests/data/tiny_samples.csv outdir=tests/tmp_output

# Basic checks
for EXPECTED in \
  tests/tmp_output/tiny/tables/tiny.selection_overview.csv \
  tests/tmp_output/tiny/standard/analysis_status.csv \
  tests/tmp_output/tiny/standard/site_selection.parquet \
  tests/tmp_output/standard/project_summary.parquet \
  tests/tmp_output/tiny/report/index.html \
  tests/tmp_output/index.html; do
  if [ ! -s "${EXPECTED}" ]; then
    echo "Installation test failed: missing or empty ${EXPECTED}" >&2
    exit 1
  fi
done

# A failed or unreadable HyPhy result must not pass silently.
if grep -qE ',(failed|invalid_output),' tests/tmp_output/tiny/standard/analysis_status.csv; then
  echo "Installation test failed: some analyses failed (see analysis_status.csv)" >&2
  exit 1
fi

echo "Installation test passed."
