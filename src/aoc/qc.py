"""Preprocessing QC: sequence retention through the alignment pipeline."""

from __future__ import annotations

import os
from collections.abc import Sequence

import pandas as pd

#: (stage key, description) in pipeline order.
RETENTION_STAGES = (
    ("input", "Input sequences"),
    ("macse", "MACSE codon alignment"),
    ("cln", "Cleaned headers / stop codons"),
    ("strike_ambigs", "Ambiguous codons struck"),
    ("deduplicated", "Duplicates removed (selection input)"),
    ("tn93_clustered", "TN93 clustered (GARD input)"),
)
RETENTION_COLUMNS = ["sequence_id", "order", "stage", "description", "n_sequences",
                     "alignment_codons", "file"]


def fasta_stats(path: str | os.PathLike) -> tuple[int, int | None]:
    """(record count, aligned codon length of the first record or None)."""
    n, first_len, cur = 0, None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if n == 1 and first_len is None:
                    first_len = len("".join(cur))
                n += 1
                cur = []
            elif n == 1:
                cur.append(line.strip())
    if n == 1 and first_len is None:
        first_len = len("".join(cur))
    return n, (first_len // 3 if first_len is not None else None)


def sequence_retention(sequence: str, files: Sequence[str]) -> pd.DataFrame:
    """One row per stage; ``files`` follow :data:`RETENTION_STAGES` order."""
    if len(files) != len(RETENTION_STAGES):
        raise ValueError(f"expected {len(RETENTION_STAGES)} files, got {len(files)}")
    rows = []
    for i, ((key, desc), path) in enumerate(zip(RETENTION_STAGES, files), start=1):
        n, codons = fasta_stats(path)
        rows.append({"sequence_id": sequence, "order": i, "stage": key, "description": desc,
                     "n_sequences": n, "alignment_codons": None if key == "input" else codons,
                     "file": os.path.basename(path)})
    return pd.DataFrame(rows, columns=RETENTION_COLUMNS)
