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
EXPECTED=tests/tmp_output/tiny/tables/tiny.selection_overview.csv
if [ ! -s "${EXPECTED}" ]; then
  echo "Installation test failed: missing or empty ${EXPECTED}" >&2
  exit 1
fi

echo "Installation test passed."
