"""Run provenance: software versions, input checksums and a run manifest."""

from __future__ import annotations

import datetime as _dt
import hashlib
import json
import os
import platform
import shutil
import subprocess
import sys
from collections.abc import Iterable, Mapping
from importlib import metadata
from pathlib import Path

from . import __version__
from .stats import LEGACY_ALPHA

#: Conda packages whose versions are recorded (scientific executables first).
CONDA_PACKAGES = ("hyphy", "tn93", "fasttree", "macse", "openjdk", "python",
                  "snakemake-minimal", "snakemake-executor-plugin-slurm")
PYTHON_PACKAGES = ("snakemake", "biopython", "pandas", "statsmodels", "altair",
                   "vl-convert-python", "numpy")


def sha256(path: str | os.PathLike, chunk: int = 1 << 20) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(chunk), b""):
            h.update(block)
    return h.hexdigest()


def input_checksums(paths: Iterable[str | os.PathLike]) -> list[dict]:
    rows = []
    for p in sorted({str(p) for p in paths}):
        exists = os.path.exists(p)
        rows.append({"path": p, "bytes": os.path.getsize(p) if exists else None,
                     "sha256": sha256(p) if exists else None})
    return rows


def conda_package_versions(prefix: str | os.PathLike | None = None,
                           names: Iterable[str] = CONDA_PACKAGES) -> dict[str, str | None]:
    """Versions from ``<prefix>/conda-meta`` (``None`` if not installed there)."""
    meta = Path(prefix or sys.prefix) / "conda-meta"
    found: dict[str, str | None] = {n: None for n in names}
    if meta.is_dir():
        for f in meta.glob("*.json"):
            for n in found:
                if f.name.startswith(n + "-"):
                    try:
                        rec = json.loads(f.read_text())
                    except (OSError, json.JSONDecodeError):
                        continue
                    if rec.get("name") == n:
                        found[n] = f"{rec.get('version')}={rec.get('build')}"
    return found


def python_package_versions(names: Iterable[str] = PYTHON_PACKAGES) -> dict[str, str | None]:
    out: dict[str, str | None] = {}
    for n in names:
        try:
            out[n] = metadata.version(n)
        except metadata.PackageNotFoundError:
            out[n] = None
    return out


def executable_paths(executables: Mapping[str, str]) -> dict[str, str | None]:
    """Configured executable -> resolved path (as the workflow will call it)."""
    return {key: shutil.which(name) for key, name in executables.items()}


def git_commit(repo: str | os.PathLike) -> str | None:
    try:
        out = subprocess.run(["git", "-C", str(repo), "rev-parse", "HEAD"],
                             capture_output=True, text=True, timeout=10)
    except (OSError, subprocess.SubprocessError):
        return None
    return out.stdout.strip() or None if out.returncode == 0 else None


def software_versions(executables: Mapping[str, str]) -> dict:
    """Versions of the environment the workflow runs in.

    Conda versions describe the active environment; ``executables`` records
    what the configured names resolve to, which may lie outside it.
    """
    return {
        "aoc": __version__,
        "python": platform.python_version(),
        "conda_prefix": sys.prefix,
        "conda_packages": conda_package_versions(),
        "python_packages": python_package_versions(),
        "executables": executable_paths(executables),
    }


def run_manifest(config: Mapping, samples: Iterable[str], repo: str | os.PathLike,
                 now: _dt.datetime | None = None) -> dict:
    return {
        "aoc_version": __version__,
        "git_commit": git_commit(repo),
        "created_utc": (now or _dt.datetime.now(_dt.timezone.utc)).isoformat(timespec="seconds"),
        "platform": platform.platform(),
        "samples": list(samples),
        "statistics": {
            "alpha": LEGACY_ALPHA,
            "site_fdr": "Benjamini-Hochberg within each GARD partition (FEL, MEME)",
            "absrel": "HyPhy Holm-Bonferroni corrected p-values within each partition",
            "cfel": "raw p-values",
        },
        "coordinates": "partition_site: 1-based codon within a GARD partition; "
                       "alignment_site: 1-based codon in the analysed alignment (*.RD.SA.codons.cln.fa)",
        "config": dict(config),
    }
