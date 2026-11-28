"""Sequence-level helpers used during alignment preprocessing."""

from __future__ import annotations

import os

from Bio import SeqIO


def read_preserve_names(path) -> list[str]:
    """Read one-name-per-line list(s); missing files contribute nothing."""
    if not path:
        return []
    if isinstance(path, (list, tuple)):
        names: list[str] = []
        for p in path:
            names.extend(read_preserve_names(p))
        return list(dict.fromkeys(names))
    if not os.path.exists(str(path)):
        return []
    with open(str(path)) as fh:
        return [line.strip() for line in fh if line.strip()]


def fasta_ids(path) -> set[str]:
    return {record.id for record in SeqIO.parse(str(path), "fasta")}


def restore_missing_preserved_sequences(source_fasta, output_fasta, preserve_names, log_file) -> None:
    """Append preserved sequences that duplicate removal dropped."""
    if not preserve_names:
        return

    present = fasta_ids(output_fasta)
    missing = [name for name in preserve_names if name not in present]
    if not missing:
        return

    records_by_id = {record.id: record for record in SeqIO.parse(str(source_fasta), "fasta")}
    unavailable = [name for name in missing if name not in records_by_id]
    if unavailable:
        raise RuntimeError(
            f"Could not preserve requested Test sequences because they were not found in {source_fasta}: {unavailable}"
        )

    with open(str(output_fasta), "a") as out:
        SeqIO.write([records_by_id[name] for name in missing], out, "fasta")

    with open(str(log_file), "a") as L:
        L.write(f"\n[INFO] Restored {len(missing)} preserved Test sequences after duplicate removal: {missing}\n")


def assert_preserved_sequences(output_fasta, preserve_names) -> None:
    if not preserve_names:
        return

    present = fasta_ids(output_fasta)
    missing = [name for name in preserve_names if name not in present]
    if missing:
        raise RuntimeError(f"Preserved Test sequences are missing from {output_fasta}: {missing}")
