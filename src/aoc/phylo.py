"""Per-partition tree building: backend choice and tip-name checks.

FastTree (``-nt -gtr``) is the validated default. IQ-TREE is an optional
backend selected with ``tree_builder: iqtree`` in the config. Either way the
tree's tip names must equal the alignment's sequence ids, because HyPhy and the
branch labels match sequences by name. :func:`check_tree_tips` enforces that.
"""

from __future__ import annotations

import os

from Bio import Phylo, SeqIO

TREE_BUILDERS = {"fasttree": "FastTree", "iqtree": "IQTREE"}
DEFAULT_TREE_BUILDER = "fasttree"
DEFAULT_IQTREE_MODEL = "GTR+F+G4"
DEFAULT_IQTREE_SEED = 1


def tree_name(builder: str) -> str:
    """File stem for a backend, e.g. ``FastTree`` -> ``FastTree.treefile``."""
    try:
        return TREE_BUILDERS[builder]
    except KeyError:
        raise ValueError(f"tree_builder must be one of {sorted(TREE_BUILDERS)}, got {builder!r}") from None


def iqtree_args(alignment: str, prefix: str, model: str = DEFAULT_IQTREE_MODEL,
                seed: int = DEFAULT_IQTREE_SEED, threads: int = 1) -> list[str]:
    """IQ-TREE arguments (after the executable). A fixed seed keeps reruns identical."""
    return ["-s", alignment, "-st", "DNA", "-m", model, "-T", str(threads),
            "--seed", str(seed), "--prefix", prefix, "-redo", "--quiet"]


def tree_tips(tree_path: str | os.PathLike) -> list[str]:
    tree = Phylo.read(str(tree_path), "newick")
    return [t.name for t in tree.get_terminals()]


def alignment_ids(fasta_path: str | os.PathLike) -> list[str]:
    return [r.id for r in SeqIO.parse(str(fasta_path), "fasta")]


def tip_mismatch(tree_path: str | os.PathLike, fasta_path: str | os.PathLike) -> tuple[list[str], list[str]]:
    """(alignment ids missing from the tree, tree tips not in the alignment)."""
    tips, ids = set(tree_tips(tree_path)), set(alignment_ids(fasta_path))
    return sorted(ids - tips), sorted(tips - ids)


def check_tree_tips(tree_path: str | os.PathLike, fasta_path: str | os.PathLike) -> None:
    """Raise if the tree's tips are not exactly the alignment's sequence ids."""
    missing, extra = tip_mismatch(tree_path, fasta_path)
    if missing or extra:
        raise ValueError(
            f"Tree {tree_path} does not match alignment {fasta_path}: "
            f"{len(missing)} sequence(s) missing from the tree {missing[:5]}, "
            f"{len(extra)} unexpected tip(s) {extra[:5]}. The tree builder may have renamed sequences."
        )
