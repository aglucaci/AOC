###############################################################################
# Shared setup: imports, configuration, sample sheet and path helpers.
# Scientific/parsing logic lives in src/aoc/ — keep this file declarative.
###############################################################################

import json
import os
import sys
from pathlib import Path

_SRC = str(Path(workflow.basedir).parent / "src")
if _SRC not in sys.path:
    sys.path.insert(0, _SRC)

import pandas as pd
from snakemake.utils import validate

from aoc import engines as aoc_engines
from aoc import gard as aoc_gard
from aoc import labels as aoc_labels
from aoc import parsers as aoc_parsers
from aoc import phylo as aoc_phylo
from aoc import plots as aoc_plots
from aoc import preprocessing as aoc_pre
from aoc import provenance as aoc_provenance
from aoc import qc as aoc_qc
from aoc import report as aoc_report
from aoc import samples as aoc_samples
from aoc import standard as aoc_standard
from aoc import structure as aoc_structure
from aoc import tables as aoc_tables
from aoc.utils import coerce_bool, log_file, read_json, write_csv, write_text

_SCHEMAS = Path(workflow.basedir).parent / "config" / "schemas"
validate(config, str(_SCHEMAS / "config.schema.yaml"))

###############################################################################
# Configuration
###############################################################################

BASEDIR = os.getcwd()
OUTROOT = Path(config.get("outdir", "results"))
SAMPLES_CSV = config.get("samples_csv", "samples.csv")
SEQUENCES_CSV = config.get("sequences_csv", "sequences.csv")

# External executables
HYPHY     = config.get("hyphy", "hyphy")
HYPHY_MPI = config.get("hyphy_mpi", "HYPHYMPI")
MPIRUN    = config.get("mpirun", "mpirun")
FASTTREE  = config.get("fasttree", "FastTree")
IQTREE    = config.get("iqtree", "iqtree3")

# Per-partition tree backend (FastTree is the validated default)
TREE_BUILDER = config.get("tree_builder", aoc_phylo.DEFAULT_TREE_BUILDER)
TREE_NAME = aoc_phylo.tree_name(TREE_BUILDER)
IQTREE_MODEL = config.get("iqtree_model", aoc_phylo.DEFAULT_IQTREE_MODEL)
IQTREE_SEED = int(config.get("iqtree_seed", aoc_phylo.DEFAULT_IQTREE_SEED))
IQTREE_THREADS = int(config.get("iqtree_threads", 1))

# Selection engine (HyPhy 2.5 is the only one) and optional HyPhy thread cap.
# hyphy_threads unset: HyPhy picks its own thread count, as before.
ENGINE = aoc_engines.get_engine(config.get("selection_engine", aoc_engines.DEFAULT_ENGINE), executable=HYPHY)
HYPHY_THREADS = config.get("hyphy_threads")
HYPHY_THREADS = int(HYPHY_THREADS) if HYPHY_THREADS not in (None, "", "null") else None

# Standardized tables are also written as Parquet unless disabled
WRITE_PARQUET = coerce_bool(config.get("parquet", True))

# Bundled HyPhy batch files / helper scripts
REMOVE_DUPS_BF   = config.get("remove_dups_bf", "software/remove-duplicates/remove-duplicates.bf")
STRIKE_AMBIGS_BF = config.get("strike_ambigs_bf", "scripts/strike-ambigs.bf")
LABEL_TREE_BF    = config.get("label_tree_bf", "software/LabelTrees/label-tree.bf")
TN93_CLUSTER_PY  = config.get("tn93_cluster_py", "scripts/tn93_cluster.py")

GARD_PROCESSORS = int(config.get("gard_processors", 4))
PRESERVE_TEST_SEQUENCES = coerce_bool(config.get("preserve_test_sequences", False))

LOGDIR = os.path.join(str(OUTROOT), "logs")
os.makedirs(LOGDIR, exist_ok=True)

# MACSE
MACSE_LAUNCHER = config.get("macse_launcher", "macse")
MACSE_RUNNER = config.get("macse_runner", "scripts/run_macse_with_heap.sh")
MACSE_XMS_MB = int(config.get("macse_xms_mb", 512))
MACSE_MIN_HEAP_MB = int(config.get("macse_min_heap_mb", 2048))
MACSE_MEM_MB = aoc_samples.macse_requested_mem_mb(config.get("macse_mem_mb"), MACSE_MIN_HEAP_MB)
MACSE_HEAP_MB = aoc_samples.macse_heap_mb(
    config.get("macse_heap_mb"),
    MACSE_MEM_MB,
    heap_fraction=float(config.get("macse_heap_fraction", 0.875)),
    reserve_mb=int(config.get("macse_heap_reserve_mb", 1024)),
    min_heap_mb=MACSE_MIN_HEAP_MB,
)

###############################################################################
# Sample sheet
###############################################################################

validate(pd.read_csv(SAMPLES_CSV), str(_SCHEMAS / "samples.schema.yaml"))
SHEET = aoc_samples.load_sample_sheet(SAMPLES_CSV, SEQUENCES_CSV)
SAMPLES = SHEET.samples
SEQUENCES = SHEET.sequences


def sequence_for_sample(sample):
    return SHEET.sequence_by_sample[sample]


def codon_fasta_path(sequence):
    return os.path.join(BASEDIR, SHEET.codon_fasta_by_sequence[sequence])


def labels_csv_path(sample):
    return aoc_samples.labels_csv_path(SHEET, sample, BASEDIR)


SAMPLES_WITH_LABELS = [s for s in SAMPLES if labels_csv_path(s) and os.path.exists(labels_csv_path(s))]
SAMPLES_WITH_LABELS_BY_SEQUENCE = {
    sequence: [s for s in SAMPLES_WITH_LABELS if sequence_for_sample(s) == sequence]
    for sequence in SEQUENCES
}

###############################################################################
# Path helpers
###############################################################################

def sample_dir(sample):
    return os.path.join(str(OUTROOT), sample)


def selection_part_dir(sample, part):
    return os.path.join(sample_dir(sample), "selection", f"part{part}")


def test_list_file(sample):
    return os.path.join(sample_dir(sample), f"{sample}.test_sequences.txt")


def empty_test_list_file(sample):
    return os.path.join(sample_dir(sample), f"{sample}.test_sequences.EMPTY.txt")


def gard_segments_dir(sequence):
    return os.path.join(str(OUTROOT), "sequences", sequence, "gard", "segments")


def partition_tree_file(sequence, part):
    return os.path.join(str(OUTROOT), "sequences", sequence, "trees", f"part{part}", f"{TREE_NAME}.treefile")


def partition_table(sample, part, method):
    """Per-partition table, e.g. method='FEL' -> ...AOC.FEL_Results.csv"""
    return os.path.join(str(OUTROOT), sample, "tables", f"part{part}", f"{sample}.part{part}.AOC.{method}_Results.csv")


def merged_table(sample, method):
    return os.path.join(str(OUTROOT), sample, "tables", f"{sample}.AOC.merged_{method}_Results.csv")

###############################################################################
# Branch-label (Test list) helpers
###############################################################################

def _ensure_empty_test_list(sample):
    p = empty_test_list_file(sample)
    if not os.path.exists(p):
        os.makedirs(os.path.dirname(p), exist_ok=True)
        with open(p, "w") as fh:
            fh.write("")
    return p


def _test_list_for_sample(wc):
    """Labelled samples depend on (and so build) their Test list; others get an empty one."""
    empty = "" if wc.sample in SAMPLES_WITH_LABELS else _ensure_empty_test_list(wc.sample)
    return aoc_labels.test_list_input(wc.sample, SAMPLES_WITH_LABELS, test_list_file(wc.sample), empty)


def _has_test_list(path):
    return os.path.exists(path) and os.path.getsize(path) > 0


def _tested_branches(sample):
    """Branch label passed to FEL/MEME/aBSREL/BUSTED-S-MH, or None for all branches."""
    return "Test" if _has_test_list(test_list_file(sample)) else None


def selection_command(method):
    """Snakemake params function: the engine's shell command for ``method``."""
    def command(wildcards, input, output, threads):
        return aoc_engines.shell_command(
            ENGINE, method, input.aln, input.tree, output.json,
            branches=_tested_branches(wildcards.sample),
            threads=threads if HYPHY_THREADS else None)
    return command


def _preserve_test_list_input(wc):
    if PRESERVE_TEST_SEQUENCES:
        return [test_list_file(s) for s in SAMPLES_WITH_LABELS_BY_SEQUENCE.get(wc.sequence, [])]
    return []

###############################################################################
# Partition fan-out (resolved after the parse_gard checkpoint)
###############################################################################

def _parts_for_sequence(sequence):
    ck = checkpoints.parse_gard.get(sequence=sequence)
    return aoc_gard.parts_from_manifest(ck.output.manifest)


def _parts_for_sample(wc):
    return _parts_for_sequence(sequence_for_sample(wc.sample))


def _partition_fasta_by_sequence(sequence, part):
    return os.path.join(gard_segments_dir(sequence), f"{sequence}.part{part}.codon.fas")


def _partition_fasta(wc):
    return _partition_fasta_by_sequence(sequence_for_sample(wc.sample), wc.part)
