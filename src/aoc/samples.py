"""Sample-sheet loading and resource helpers."""

from __future__ import annotations

import os
from collections.abc import Mapping
from dataclasses import dataclass, field

import pandas as pd

from .utils import coerce_int, is_missing


@dataclass
class SampleSheet:
    """Resolved view of ``samples.csv`` (and optional ``sequences.csv``)."""

    samples: list[str]
    sequences: list[str]
    sequence_by_sample: dict[str, str]
    codon_fasta_by_sequence: dict[str, str]
    labels_csv_by_sample: dict[str, str]
    frame: pd.DataFrame = field(repr=False)


def load_sample_sheet(samples_csv: str, sequences_csv: str) -> SampleSheet:
    """Read and cross-check the sample sheet.

    A sample maps to one ``sequence`` (default: its own name); each sequence
    maps to exactly one ``codon_fasta``, either inline in ``samples.csv`` or
    via ``sequences.csv``.
    """
    samples_df = pd.read_csv(samples_csv).copy()
    if "sample" not in samples_df.columns:
        raise ValueError("samples.csv missing required column ['sample']")
    if "sequence_labels_csv" not in samples_df.columns:
        samples_df["sequence_labels_csv"] = ""

    samples_df["sample"] = samples_df["sample"].astype(str)

    if "sequence" in samples_df.columns:
        samples_df["sequence"] = samples_df["sequence"].astype(str)
    else:
        samples_df["sequence"] = samples_df["sample"].astype(str)

    if "codon_fasta" in samples_df.columns:
        sequence_fasta_df = (
            samples_df[["sequence", "codon_fasta"]]
            .dropna(subset=["codon_fasta"])
            .drop_duplicates()
            .copy()
        )
    else:
        if not os.path.exists(sequences_csv):
            raise ValueError(
                "samples.csv must include either a 'codon_fasta' column or a 'sequence' column "
                f"paired with sequences_csv={sequences_csv!r}"
            )
        sequence_fasta_df = pd.read_csv(sequences_csv).copy()
        required_sequences = {"sequence", "codon_fasta"}
        missing_sequences = required_sequences.difference(sequence_fasta_df.columns)
        if missing_sequences:
            raise ValueError(f"sequences.csv missing required columns {sorted(missing_sequences)}")

    sequence_fasta_df["sequence"] = sequence_fasta_df["sequence"].astype(str)
    sequence_fasta_df["codon_fasta"] = sequence_fasta_df["codon_fasta"].astype(str)
    duplicate_sequence_paths = sequence_fasta_df.groupby("sequence")["codon_fasta"].nunique()
    ambiguous_sequences = duplicate_sequence_paths[duplicate_sequence_paths > 1].index.tolist()
    if ambiguous_sequences:
        raise ValueError(
            f"Each sequence must map to exactly one codon_fasta; ambiguous sequences: {ambiguous_sequences}"
        )

    samples = samples_df["sample"].tolist()
    sequences = list(dict.fromkeys(samples_df["sequence"].tolist()))
    codon_fasta_by_sequence = dict(zip(sequence_fasta_df["sequence"], sequence_fasta_df["codon_fasta"]))
    missing_sequence_paths = [seq for seq in sequences if seq not in codon_fasta_by_sequence]
    if missing_sequence_paths:
        raise ValueError(f"No codon_fasta entry found for sequences: {missing_sequence_paths}")

    return SampleSheet(
        samples=samples,
        sequences=sequences,
        sequence_by_sample=dict(zip(samples_df["sample"], samples_df["sequence"])),
        codon_fasta_by_sequence=codon_fasta_by_sequence,
        labels_csv_by_sample=dict(
            zip(samples_df["sample"], samples_df["sequence_labels_csv"].astype(str))
        ),
        frame=samples_df,
    )


def labels_csv_path(sheet: SampleSheet, sample: str, basedir: str) -> str:
    """Absolute labels CSV path for ``sample``, or ``""`` when none is given."""
    v = sheet.labels_csv_by_sample.get(sample, None)
    if is_missing(v):
        return ""
    return os.path.join(basedir, str(v))


def structure_spec(sheet: SampleSheet, sample: str, basedir: str) -> dict | None:
    """Optional reference/structure settings for ``sample`` (``None`` when unset).

    Returns ``{"reference": id, "pdb": abs path or None, "chain": id or None}``.
    """
    df = sheet.frame
    if "reference_sequence" not in df.columns:
        return None
    row = df[df["sample"] == sample]
    if row.empty:
        return None
    r = row.iloc[0]

    def get(col):
        v = r.get(col) if col in df.columns else None
        return None if is_missing(v) else str(v).strip()

    ref = get("reference_sequence")
    if ref is None:
        return None
    pdb = get("structure_pdb")
    chain = get("structure_chain")
    if pdb and not chain:
        raise ValueError(f"sample {sample!r}: structure_chain is required with structure_pdb")
    return {"reference": ref, "pdb": os.path.join(basedir, pdb) if pdb else None, "chain": chain}


# ---------------------------------------------------------------------------
# MACSE memory
# ---------------------------------------------------------------------------


def slurm_mem_mb(environ: Mapping[str, str] = os.environ) -> int | None:
    """Memory (MB) of the current Slurm allocation, if detectable."""
    per_node = coerce_int(environ.get("SLURM_MEM_PER_NODE"))
    if per_node:
        return per_node

    per_cpu = coerce_int(environ.get("SLURM_MEM_PER_CPU"))
    cpus = coerce_int(environ.get("SLURM_CPUS_PER_TASK"))
    if per_cpu and cpus:
        return per_cpu * cpus

    return None


def macse_requested_mem_mb(
    explicit_mem_mb, min_heap_mb: int, environ: Mapping[str, str] = os.environ
) -> int:
    explicit = coerce_int(explicit_mem_mb)
    if explicit:
        return explicit
    return slurm_mem_mb(environ) or min_heap_mb


def macse_heap_mb(
    explicit_heap_mb,
    requested_mb: int,
    *,
    heap_fraction: float,
    reserve_mb: int,
    min_heap_mb: int,
) -> int:
    """Java heap for MACSE: a fraction of requested memory, keeping a reserve."""
    explicit_heap = coerce_int(explicit_heap_mb)
    if explicit_heap:
        return explicit_heap

    baseline = min(min_heap_mb, requested_mb)
    heap_from_fraction = int(requested_mb * heap_fraction)
    heap_after_reserve = requested_mb - reserve_mb
    usable = (
        min(heap_from_fraction, heap_after_reserve) if heap_after_reserve > 0 else heap_from_fraction
    )
    return max(baseline, min(requested_mb, usable))
