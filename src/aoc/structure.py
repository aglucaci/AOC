"""Reference-sequence numbering and mapping of selection results onto a 3D structure.

Coordinate chain (all 1-based)::

    alignment_site --(reference row of the MACSE codon alignment)--> reference_site
    reference_site --(global protein alignment to the PDB chain)----> pdb_residue

``reference_site`` counts codons of the reference sequence that are not
alignment gaps, so it is the residue number in the reference protein as
supplied (ambiguous codons count as residues, translated as ``X``). The
structure is never modified on disk; an annotated copy is written with
per-residue selection evidence in the B-factor column.
"""

from __future__ import annotations

import io
import json
import math
import os
import re
from collections.abc import Mapping, Sequence

import pandas as pd
from Bio import SeqIO
from Bio.Align import PairwiseAligner, substitution_matrices
from Bio.Data.CodonTable import TranslationError
from Bio.PDB import MMCIFParser, PDBIO, PDBParser
from Bio.Seq import Seq
from Bio.SeqUtils import seq1

from .stats import LEGACY_ALPHA

GAP_CHARS = set("-!?.~")
REFERENCE_COLUMNS = ["alignment_site", "reference_site", "reference_codon", "reference_aa"]
STRUCTURE_COLUMNS = REFERENCE_COLUMNS + ["pdb_chain", "pdb_residue", "pdb_aa", "identical"]
#: Colour per call (Okabe-Ito), shared with aoc.atlas.
CALL_COLORS = {
    "pervasive_positive": "#D55E00",
    "episodic_positive": "#CC79A7",
    "branch_set_difference": "#009E73",
    "pervasive_negative": "#0072B2",
}
#: When a residue has several calls, the first one in this order is shown.
CALL_PRIORITY = tuple(CALL_COLORS)


# --------------------------------------------------------------------------- #
# Reference sequence
# --------------------------------------------------------------------------- #

def normalize_id(s: str) -> str:
    return re.sub(r"[^A-Za-z0-9]+", "_", str(s)).strip("_")


def find_reference(ids: Sequence[str], query: str) -> str:
    """Resolve ``query`` to one alignment id: exact, normalized, then unique prefix.

    Headers are rewritten by the cleaning step (e.g. ``NM_001709.5 Homo ...``
    becomes ``NM_001709_5_Homo_...``), so ``NM_001709.5`` matches.
    """
    if query in ids:
        return query
    nq = normalize_id(query)
    exact = [i for i in ids if normalize_id(i) == nq]
    if len(exact) == 1:
        return exact[0]
    prefix = [i for i in ids if normalize_id(i).startswith(nq + "_")]
    if len(prefix) == 1:
        return prefix[0]
    if len(exact) + len(prefix) > 1:
        raise ValueError(f"reference_sequence {query!r} matches several sequences: {sorted(set(exact + prefix))}")
    raise ValueError(f"reference_sequence {query!r} not found in the alignment ({len(ids)} sequences)")


def translate_codon(codon: str) -> str:
    c = codon.upper()
    if any(ch not in "ACGT" for ch in c):
        return "X"
    try:
        return str(Seq(c).translate())
    except TranslationError:  # pragma: no cover - ACGT codons always translate
        return "X"


def reference_map(aligned: str) -> pd.DataFrame:
    """Alignment codon -> reference residue for one aligned (codon) sequence."""
    if len(aligned) % 3:
        raise ValueError(f"aligned reference length {len(aligned)} is not a multiple of 3")
    rows, ref = [], 0
    for i in range(0, len(aligned), 3):
        codon = aligned[i:i + 3]
        if set(codon) <= GAP_CHARS or any(ch in "!" for ch in codon):
            rows.append({"alignment_site": i // 3 + 1, "reference_site": None,
                         "reference_codon": codon, "reference_aa": None})
            continue
        ref += 1
        rows.append({"alignment_site": i // 3 + 1, "reference_site": ref,
                     "reference_codon": codon, "reference_aa": translate_codon(codon)})
    return pd.DataFrame(rows, columns=REFERENCE_COLUMNS)


def reference_map_from_alignment(alignment_fasta: str, query: str,
                                 expected_codons: int | None = None) -> tuple[str, pd.DataFrame]:
    """(resolved id, map) from the MACSE codon alignment.

    ``expected_codons`` is the analysed alignment's width; the MACSE alignment
    must have the same columns or coordinates would silently shift.
    """
    # Full header lines: MACSE keeps the original headers, cleaning rewrites them later.
    records = {r.description: str(r.seq) for r in SeqIO.parse(alignment_fasta, "fasta")}
    ref_id = find_reference(list(records), query)
    m = reference_map(records[ref_id])
    if expected_codons is not None and len(m) != expected_codons:
        raise ValueError(f"reference alignment has {len(m)} codons but the analysed alignment has "
                         f"{expected_codons}; coordinates cannot be mapped safely")
    return ref_id, m


# --------------------------------------------------------------------------- #
# Structure
# --------------------------------------------------------------------------- #

def load_structure(path: str):
    parser = MMCIFParser(QUIET=True) if path.lower().endswith((".cif", ".mmcif")) else PDBParser(QUIET=True)
    return parser.get_structure("aoc", path)


def chain_residues(structure, chain_id: str) -> list[tuple[str, str]]:
    """[(residue label e.g. '45' or '45A', one-letter aa)] for standard residues of the first model."""
    model = next(iter(structure))
    if chain_id not in model:
        raise ValueError(f"chain {chain_id!r} not in structure (chains: {[c.id for c in model]})")
    out = []
    for res in model[chain_id]:
        het, num, icode = res.id
        if het.strip():
            continue
        out.append((f"{num}{icode.strip()}", seq1(res.get_resname(), custom_map={"MSE": "M"}) or "X"))
    return out


def _aligner() -> PairwiseAligner:
    al = PairwiseAligner()
    al.mode = "global"
    al.substitution_matrix = substitution_matrices.load("BLOSUM62")
    al.open_gap_score = -10
    al.extend_gap_score = -0.5
    return al


def map_to_structure(ref: pd.DataFrame, residues: Sequence[tuple[str, str]], chain_id: str) -> tuple[pd.DataFrame, dict]:
    """Add PDB residue columns to a reference map via a global protein alignment."""
    out = ref.copy()
    for c in ("pdb_chain", "pdb_residue", "pdb_aa", "identical"):
        out[c] = None
    coded = out[out["reference_site"].notna()]
    ref_seq = "".join(a if a and a != "*" else "X" for a in coded["reference_aa"])
    pdb_seq = "".join(a for _, a in residues)
    if not ref_seq or not pdb_seq:
        raise ValueError("empty reference or structure sequence")
    aln = _aligner().align(ref_seq, pdb_seq)[0]
    pairs = {}
    for (r0, r1), (p0, p1) in zip(*aln.aligned):
        for k in range(r1 - r0):
            pairs[r0 + k] = p0 + k
    idx = list(coded.index)
    same = 0
    for ri, pi in pairs.items():
        row = idx[ri]
        label, aa = residues[pi]
        ident = ref_seq[ri] == aa
        same += ident
        out.loc[row, ["pdb_chain", "pdb_residue", "pdb_aa", "identical"]] = [chain_id, label, aa, ident]
    stats = {"reference_length": len(ref_seq), "structure_length": len(pdb_seq),
             "aligned_pairs": len(pairs), "identity": same / len(pairs) if pairs else 0.0,
             "reference_coverage": len(pairs) / len(ref_seq)}
    return out[STRUCTURE_COLUMNS], stats


# --------------------------------------------------------------------------- #
# Per-residue evidence
# --------------------------------------------------------------------------- #

def _neg_log10(v) -> float | None:
    try:
        x = float(v)
    except (TypeError, ValueError):
        return None
    return None if math.isnan(x) else -math.log10(max(x, 1e-300))


def residue_evidence(sites: pd.DataFrame, mapping: pd.DataFrame) -> pd.DataFrame:
    """One row per mapped residue: strongest evidence and significant calls across site methods."""
    if sites.empty:
        return pd.DataFrame(columns=["alignment_site", "reference_site", "pdb_residue", "max_neg_log10",
                                     "call", "methods"])
    s = sites.copy()
    basis = s["significance_basis"].where(s["significance_basis"].notna(), "p_value")
    s["evidence"] = [_neg_log10(r[b]) for (_, r), b in zip(s.iterrows(), basis)]
    s["is_sig"] = s["significant"].astype(str) == "True"
    rows = []
    for site, g in s.groupby("alignment_site"):
        calls = [c for c in CALL_PRIORITY if c in set(g.loc[g["is_sig"], "selection"].dropna())]
        ev = pd.to_numeric(g["evidence"], errors="coerce")
        rows.append({"alignment_site": int(site),
                     "max_neg_log10": float(ev.max()) if ev.notna().any() else None,
                     "call": calls[0] if calls else None,
                     "methods": ",".join(sorted(g.loc[g["is_sig"], "method"])) or None})
    ev = pd.DataFrame(rows)
    cols = [c for c in ("alignment_site", "reference_site", "reference_aa", "pdb_chain", "pdb_residue", "pdb_aa")
            if c in mapping.columns]
    return mapping[cols].merge(ev, on="alignment_site", how="left")


def annotated_pdb(structure, chain_id: str, evidence: pd.DataFrame) -> str:
    """PDB text with B-factor = -log10 evidence for mapped residues of ``chain_id`` (0 elsewhere)."""
    score = {str(r.pdb_residue): float(r.max_neg_log10)
             for r in evidence.itertuples() if pd.notna(r.pdb_residue) and pd.notna(r.max_neg_log10)}
    for model in structure:
        for chain in model:
            for res in chain:
                label = f"{res.id[1]}{res.id[2].strip()}"
                b = score.get(label, 0.0) if chain.id == chain_id else 0.0
                for atom in res.get_atoms():
                    atom.set_bfactor(round(min(b, 999.0), 2))
    buf = io.StringIO()
    io_ = PDBIO()
    io_.set_structure(structure)
    io_.save(buf)
    return buf.getvalue()


def _residues_by_call(evidence: pd.DataFrame) -> dict[str, list[str]]:
    out: dict[str, list[str]] = {}
    for r in evidence.itertuples():
        if pd.notna(r.call) and pd.notna(r.pdb_residue):
            out.setdefault(r.call, []).append(str(r.pdb_residue))
    return out


def chimerax_script(pdb_name: str, chain_id: str, evidence: pd.DataFrame) -> str:
    lines = [f"# AOC selection mapping (threshold {LEGACY_ALPHA:g}); open next to {pdb_name}",
             f"open {pdb_name}", "cartoon", "color #1 lightgray", "hide atoms",
             "# B-factor holds max -log10(q or p) across FEL/MEME/Contrast-FEL",
             f"color byattribute bfactor /{chain_id} palette lightgray:orange:red range 0,3 key true"]
    for call, res in _residues_by_call(evidence).items():
        spec = ",".join(res)
        lines += [f"name aoc_{call} /{chain_id}:{spec}",
                  f"color aoc_{call} {CALL_COLORS[call]}", f"show aoc_{call} atoms", f"style aoc_{call} sphere"]
    return "\n".join(lines) + "\n"


def pymol_script(pdb_name: str, chain_id: str, evidence: pd.DataFrame) -> str:
    lines = [f"# AOC selection mapping (threshold {LEGACY_ALPHA:g}); run next to {pdb_name}",
             f"load {pdb_name}, aoc", "hide everything", "show cartoon", "color grey80",
             "# B-factor holds max -log10(q or p) across FEL/MEME/Contrast-FEL",
             f"spectrum b, grey80_orange_red, chain {chain_id}, minimum=0, maximum=3"]
    for call, res in _residues_by_call(evidence).items():
        sel = "+".join(r.replace("-", "\\-") for r in res)
        hexc = CALL_COLORS[call].lstrip("#")
        lines += [f"set_color aoc_{call}_col, [{int(hexc[0:2], 16)}, {int(hexc[2:4], 16)}, {int(hexc[4:6], 16)}]",
                  f"select aoc_{call}, chain {chain_id} and resi {sel}",
                  f"show spheres, aoc_{call} and name CA", f"color aoc_{call}_col, aoc_{call}"]
    lines.append("deselect")
    return "\n".join(lines) + "\n"


def write_structure_outputs(sites: pd.DataFrame, macse_fasta: str, reference: str, out_dir: str,
                            pdb_path: str | None = None, chain_id: str | None = None,
                            expected_codons: int | None = None) -> dict:
    """Write reference (and optional structure) mapping files for one sample."""
    from .utils import write_csv, write_text

    os.makedirs(out_dir, exist_ok=True)
    ref_id, ref = reference_map_from_alignment(macse_fasta, reference, expected_codons)
    info: dict = {"reference_sequence": ref_id, "reference_residues": int(ref["reference_site"].notna().sum())}
    mapping = ref
    if pdb_path:
        if not chain_id:
            raise ValueError("structure_chain is required when structure_pdb is set")
        structure = load_structure(pdb_path)
        mapping, stats = map_to_structure(ref, chain_residues(structure, chain_id), chain_id)
        info.update(stats, structure=os.path.basename(pdb_path), chain=chain_id)
    write_csv(mapping, os.path.join(out_dir, "residue_map.csv"))
    evidence = residue_evidence(sites, mapping)
    write_csv(evidence, os.path.join(out_dir, "residue_evidence.csv"))
    if pdb_path:
        pdb_name = "annotated.pdb"
        write_text(os.path.join(out_dir, pdb_name), annotated_pdb(structure, chain_id, evidence))
        write_text(os.path.join(out_dir, "selection.cxc"), chimerax_script(pdb_name, chain_id, evidence))
        write_text(os.path.join(out_dir, "selection.pml"), pymol_script(pdb_name, chain_id, evidence))
    write_text(os.path.join(out_dir, "structure_info.json"), json.dumps(info, indent=2, default=str))
    return info


def mapped_site_table(sites: pd.DataFrame, mapping: pd.DataFrame) -> pd.DataFrame:
    """``site_selection`` with reference/PDB columns joined on ``alignment_site``."""
    cols = [c for c in ("alignment_site", "reference_site", "reference_aa", "pdb_residue", "pdb_aa")
            if c in mapping.columns]
    return sites.merge(mapping[cols], on="alignment_site", how="left")


def info_rows(info: Mapping) -> pd.DataFrame:
    return pd.DataFrame([{"field": k, "value": v} for k, v in info.items()])
