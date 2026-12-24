#!/usr/bin/env bash
set -euo pipefail

# ------------------------------------------------------------------------------
# AOC one-shot local runner (samples.csv-driven)
#
# What it does:
#   1) Runs the AOC workflow(s) using a samples.csv file (no yq config editing)
#
# Expected:
#   - Your Snakefile(s) read the samples sheet via config key: samples_csv
#   - You run from the repo root (or pass --workdir)
#
# Usage:
#   bash run_AOC.sh --samples samples.csv
#
# Optional:
#   --cores 8
#   --jobs 4
#   --snakefile workflow/Snakefile
#   --latency-wait 60
#   --rerun-incomplete
#   --dry-run
# ------------------------------------------------------------------------------

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)"
VERSION_FILE="${SCRIPT_DIR}/VERSION"

# Pretty banner
if [[ -t 1 && -z "${SLURM_JOB_ID:-}" ]]; then
clear || true
echo ""
cat <<'EOF'
     █████╗   ██████╗   ██████╗
    ██╔══██╗ ██╔═══██╗ ██╔════╝
    ███████║ ██║   ██║ ██║
    ██╔══██║ ██║   ██║ ██║
    ██║  ██║ ╚██████╔╝ ╚██████╔╝
    ╚═╝  ╚═╝  ╚═════╝   ╚═════╝
EOF
echo ""
fi

if [[ -f "${VERSION_FILE}" ]]; then
  AOC_VERSION="$(<"${VERSION_FILE}")"
else
  AOC_VERSION="unknown"
fi
echo "AOC version: ${AOC_VERSION}"
echo ""

# -----------------------------
# Defaults
# -----------------------------
SAMPLES_CSV="samples.csv"
CORES="all"
JOBS="4"
LATENCY_WAIT="60"
KEEP_GOING="--keep-going"
REASON="--reason"
RERUN_INCOMPLETE="--rerun-incomplete"
DRYRUN=""

SNAKEFILE_MAIN="workflow/Snakefile"
PROFILE=""
CORES_SET=0
JOBS_SET=0

WORKDIR=""

export GRPC_VERBOSITY=NONE
export GRPC_TRACE=
export GLOG_minloglevel=3

# -----------------------------
# Args
# -----------------------------
while [[ $# -gt 0 ]]; do
  case "$1" in
    --samples|-s)
      SAMPLES_CSV="$2"; shift 2;;
    --cores|-c)
      CORES="$2"; CORES_SET=1; shift 2;;
    --jobs|-j)
      JOBS="$2"; JOBS_SET=1; shift 2;;
    --latency-wait)
      LATENCY_WAIT="$2"; shift 2;;
    --snakefile)
      SNAKEFILE_MAIN="$2"; shift 2;;
    --profile)
      PROFILE="$2"; shift 2;;
    --workdir)
      WORKDIR="$2"; shift 2;;
    --no-rerun-incomplete)
      RERUN_INCOMPLETE=""; shift 1;;
    --dry-run|-n)
      DRYRUN="--dry-run"; shift 1;;
    --help|-h)
      cat <<EOF
Usage: bash run_AOC.sh --samples samples.csv [options]

Required:
  --samples, -s          Path to samples.csv

Options:
  --cores, -c            Snakemake --cores value (default: all)
  --jobs, -j             Snakemake --jobs value (default: 4)
  --latency-wait         Snakemake --latency-wait (default: 60)
  --snakefile            Main Snakefile path (default: workflow/Snakefile)
  --profile              Snakemake profile dir (e.g. profiles/local, profiles/slurm)
  --workdir              Change into this directory before running
  --no-rerun-incomplete  Disable --rerun-incomplete
  --dry-run, -n          Snakemake dry run
  --help, -h             Show this help

Examples:
  bash run_AOC.sh --samples samples.csv --cores 8 --jobs 4
  bash run_AOC.sh -s config/samples.csv
  bash run_AOC.sh -s samples.csv --profile profiles/slurm
EOF
      exit 0;;
    *)
      echo "[ERROR] Unknown arg: $1" >&2
      echo "        Run with --help" >&2
      exit 2;;
  esac
done

if [[ -z "${SAMPLES_CSV}" ]]; then
  echo "[ERROR] --samples is required. Example: --samples samples.csv" >&2
  exit 2
fi

if [[ -n "${WORKDIR}" ]]; then
  cd "${WORKDIR}"
fi

if [[ ! -f "${SAMPLES_CSV}" ]]; then
  echo "[ERROR] samples.csv not found: ${SAMPLES_CSV}" >&2
  exit 2
fi

# -----------------------------
# Snakemake wrapper
# -----------------------------
run_smk () {
  local snakefile="$1"
  local title="$2"

  if [[ ! -f "${snakefile}" ]]; then
    echo "[WARN] Snakefile not found: ${snakefile} (skipping: ${title})"
    return 0
  fi

  #echo "###############################################################################"
  #echo "# ${title}"
  #echo "###############################################################################"

  # Always pass samples_csv into config for the Snakefile(s) to consume.
  local smk_args=(
    -s "${snakefile}"
    --latency-wait "${LATENCY_WAIT}"
    --printshellcmds
    --config "samples_csv=${SAMPLES_CSV}"
  )

  # With a profile, let it control --jobs/--cores unless given explicitly.
  if [[ -n "${PROFILE}" ]]; then
    smk_args+=(--profile "${PROFILE}")
  fi
  if [[ -z "${PROFILE}" || "${JOBS_SET}" == 1 ]]; then
    smk_args+=(--jobs "${JOBS}")
  fi
  if [[ -z "${PROFILE}" || "${CORES_SET}" == 1 ]]; then
    smk_args+=(--cores "${CORES}")
  fi
  if [[ -n "${KEEP_GOING}" ]]; then
    smk_args+=("${KEEP_GOING}")
  fi
  if [[ -n "${RERUN_INCOMPLETE}" ]]; then
    smk_args+=("${RERUN_INCOMPLETE}")
  fi
  if [[ -n "${DRYRUN}" ]]; then
    smk_args+=("${DRYRUN}")
  fi

  snakemake "${smk_args[@]}"
  echo ""
}

# -----------------------------
# Run pipeline phases
# -----------------------------
run_smk "${SNAKEFILE_MAIN}"      "Running the AOC Snakemake workflow"

echo "[DONE] All requested phases finished."
