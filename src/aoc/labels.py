"""Branch labels: map user FASTA headers to HyPhy-safe IDs and a Test list."""

from __future__ import annotations

import os
import re
from collections import Counter

import pandas as pd

LABEL_CANDIDATES = ["label", "group", "set", "class", "foreground", "branchset"]
HEADER_CANDIDATES = [
    "fasta_sequence_header", "header", "sequence_header", "seq_header",
    "id", "name", "taxon", "tip", "sequence",
]
TEST_LABELS = {"test", "foreground", "fg", "case"}


def sanitize_header(h: str) -> str:
    """Convert NCBI-ish headers into single-token HyPhy-safe IDs.

    >>> sanitize_header("NM_001709.5 Homo sapiens brain derived")
    'NM_001709_5_Homo_sapiens_brain_derived'
    """
    h = (h or "").strip().lstrip(">")
    h = re.sub(r"[^A-Za-z0-9]+", "_", h)
    h = re.sub(r"_+", "_", h)
    return h.strip("_")


def make_unique(names) -> list[str]:
    """Suffix repeated names with ``_dup2``, ``_dup3``, ... (first is unchanged)."""
    counts: Counter = Counter()
    out = []
    for m in names:
        counts[m] += 1
        out.append(m if counts[m] == 1 else f"{m}_dup{counts[m]}")
    return out


def test_list_input(sample: str, labelled_samples, test_list: str, empty_list: str) -> str:
    """The Test-list file a labelling or branch-set rule depends on.

    A sample with a labels CSV always depends on its real Test list, so
    Snakemake builds it. Before AOC 2.3 the real list was used only if it
    already existed when the DAG was planned, which on a fresh run (with
    ``preserve_test_sequences: false``) meant never: labelled samples silently
    ran with no Test branches.
    """
    return test_list if sample in set(labelled_samples) else empty_list


def build_header_map_and_test_list(labels_csv: str, sample: str, map_csv: str,
                                   test_txt: str, log_path: str,
                                   require_test_sequences=False) -> list[str]:
    """Write the header map CSV and Test list; return the mapped Test headers."""
    os.makedirs(os.path.dirname(map_csv), exist_ok=True)
    os.makedirs(os.path.dirname(log_path), exist_ok=True)

    with open(log_path, "w") as L:
        L.write(f"[INFO] sample={sample}\n")
        L.write(f"[INFO] labels={labels_csv}\n")

    if (not labels_csv) or (str(labels_csv).strip() == ""):
        raise ValueError(f"[build_header_map_and_test_list] labels path is empty for sample={sample}")
    if not os.path.exists(labels_csv):
        raise FileNotFoundError(f"[build_header_map_and_test_list] labels CSV not found: {labels_csv}")

    df = pd.read_csv(labels_csv)

    df.columns = [c.strip().lower() for c in df.columns]
    sample_col = "sample" if "sample" in df.columns else None
    if sample_col is not None:
        df = df[df[sample_col].astype(str).str.strip() == str(sample)].copy()

    label_col = next((c for c in LABEL_CANDIDATES if c in df.columns), None)
    header_col = next((c for c in HEADER_CANDIDATES if c in df.columns), None)

    if header_col is None:
        if sample_col is not None and df.shape[1] == 2:
            header_col = next(c for c in df.columns if c != sample_col)
        elif df.shape[1] == 2:
            label_col = df.columns[0]
            header_col = df.columns[1]
        else:
            raise ValueError(
                f"[build_header_map_and_test_list] Could not infer label/header columns.\n"
                f"Columns found: {list(df.columns)}\n"
                f"Expected something like LABEL + HEADER, SAMPLE + FASTA_SEQUENCE_HEADER, or a 2-column CSV."
            )

    if label_col is None:
        # No label column: every listed sequence is a Test sequence.
        labels_raw = pd.Series(["Test"] * len(df), index=df.index)
    else:
        labels_raw = df[label_col].astype(str).str.strip()
    headers_raw = df[header_col].astype(str).str.strip().str.lstrip(">")

    mapped_unique = pd.Series(make_unique(headers_raw.map(sanitize_header).tolist()), index=df.index)

    labels_norm = labels_raw.str.lower()
    is_test = labels_norm.isin(TEST_LABELS) | labels_norm.str.contains(r"\btest\b", regex=True)
    test_headers_mapped = mapped_unique[is_test].dropna().tolist()

    map_df = pd.DataFrame({"original_header": headers_raw, "mapped_header": mapped_unique})
    map_df.to_csv(map_csv, index=False)

    with open(test_txt, "w") as out:
        out.write("\n".join(test_headers_mapped) + ("\n" if test_headers_mapped else ""))

    with open(log_path, "a") as L:
        L.write(f"[INFO] sample_col={sample_col}, label_col={label_col}, header_col={header_col}\n")
        L.write(f"[INFO] total_rows={len(df)}\n")
        L.write(f"[INFO] test_rows={len(test_headers_mapped)}\n")
        L.write("[INFO] first_mappings:\n")
        for i in range(min(5, len(map_df))):
            L.write(f"  - {map_df.iloc[i]['original_header']} -> {map_df.iloc[i]['mapped_header']}\n")

    if os.path.getsize(map_csv) == 0:
        raise RuntimeError(f"[build_header_map_and_test_list] map_csv empty: {map_csv}")
    if require_test_sequences and len(test_headers_mapped) == 0:
        raise RuntimeError(
            f"[build_header_map_and_test_list] No Test sequences found for sample={sample} "
            f"but require_test_sequences=True. See log: {log_path}"
        )
    return test_headers_mapped
