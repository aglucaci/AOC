"""GARD breakpoint parsing and codon-aware partitioning."""

from __future__ import annotations

import json
import os

from Bio import SeqIO


def parse_charsets(lines) -> list[tuple[int, int]]:
    """1-based inclusive ``(start, end)`` spans from NEXUS ``CHARSET`` lines.

    >>> parse_charsets(["CHARSET span_1 = 1-403;", "CHARSET span_2 = 404-480;"])
    [(1, 403), (404, 480)]
    """
    spans = []
    for line in lines:
        if "CHARSET" not in line:
            continue
        start, end = (int(x) for x in line.strip().split("=")[1].strip(" ;").split("-"))
        spans.append((start, end))
    return spans


def codon_partitions(spans, reference_seq: str) -> list[tuple[int, int]]:
    """0-based, end-exclusive partition coordinates trimmed to whole codons.

    Each span's trailing remainder (length % 3) is trimmed and carried over to
    the start of the next span, so partitions stay in frame. Lengths are
    measured on ``reference_seq`` (the first aligned sequence), matching the
    legacy AOC behaviour.
    """
    coords = []
    carry_over = 0
    for start, end in ((s - 1, e) for s, e in spans):
        start = start - carry_over
        seg_len = len(reference_seq[int(start): int(end)])
        remainder = seg_len % 3
        coords.append((start, end - remainder))
        carry_over = remainder
    return coords


def write_partitions(bestgard: str, msa: str, segments_dir: str, sequence: str,
                     manifest_path: str, log_path: str) -> dict:
    """Split ``msa`` at GARD breakpoints; write per-partition FASTA + manifest."""
    os.makedirs(os.path.dirname(log_path), exist_ok=True)

    if not os.path.exists(bestgard):
        raise FileNotFoundError(f"[ERROR] GARD results file does not exist: {bestgard}")

    with open(bestgard) as fh:
        spans = parse_charsets(fh)
    if not spans:
        raise ValueError("[ERROR] GARD results file is empty or improperly formatted (no CHARSET lines).")

    records = list(SeqIO.parse(msa, "fasta"))
    if not records:
        raise ValueError(f"[ERROR] Empty MSA: {msa}")

    coords = codon_partitions(spans, str(records[0].seq))

    os.makedirs(segments_dir, exist_ok=True)

    manifest = {
        "sequence": sequence,
        "msa": str(msa),
        "bestgard": str(bestgard),
        "n_parts": len(coords),
        "parts": [],
    }

    with open(log_path, "w") as log_file:
        for i, (start, stop) in enumerate(coords, start=1):
            out_fa = os.path.join(segments_dir, f"{sequence}.part{i}.codon.fas")
            with open(out_fa, "w") as out_f:
                for record in records:
                    partition = record[int(start):int(stop)]
                    out_f.write(f">{record.id}\n{partition.seq}\n")

            adjusted_len = len(records[0][int(start):int(stop)].seq)
            log_file.write(
                f"Partition {i}: start={start}, stop={stop}, length={adjusted_len}, remainder={adjusted_len % 3}\n"
            )

            manifest["parts"].append({
                "part": i,
                "start0": int(start),
                "end_excl": int(stop),
                "fasta": out_fa,
                "length": int(adjusted_len),
            })

    with open(manifest_path, "w") as fh:
        json.dump(manifest, fh, indent=2)
    return manifest


def parts_from_manifest(manifest_path: str) -> list[str]:
    with open(manifest_path) as fh:
        m = json.load(fh)
    return [str(p["part"]) for p in m["parts"]]


def gard_summary(data: dict) -> dict:
    """Headline GARD numbers for reports (values as HyPhy reports them)."""
    def num(key):
        v = data.get(key)
        return v if isinstance(v, (int, float)) else None

    improvements = []
    for step, rec in sorted((data.get("improvements") or {}).items(), key=lambda kv: int(kv[0])):
        if not isinstance(rec, dict):
            continue
        bps = [b[0] if isinstance(b, list) and b else b for b in rec.get("breakpoints", [])]
        improvements.append({"breakpoints_in_model": len(bps),
                             "breakpoints_nt": ", ".join(str(b) for b in bps),
                             "delta_AICc": rec.get("deltaAICc")})
    bp_data = data.get("breakpointData")
    return {
        "Segments in best model": len(bp_data) if isinstance(bp_data, dict) else None,
        "Potential breakpoints": num("potentialBreakpoints"),
        "Models evaluated": num("totalModelCount"),
        "Single-tree c-AIC": num("singleTreeAICc"),
        "Best-model c-AIC": num("bestModelAICc"),
        "improvements": improvements,
    }
