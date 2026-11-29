"""AOC: reusable Python logic for the AOC Snakemake workflow.

The workflow (``workflow/``) orchestrates; this package does the parsing,
statistics, plotting and validation so it can be unit tested.
"""

from pathlib import Path

_VERSION_FILE = Path(__file__).resolve().parents[2] / "VERSION"


def _read_version() -> str:
    """VERSION in a source checkout; package metadata for a regular install."""
    try:
        return _VERSION_FILE.read_text().strip()
    except OSError:
        pass
    try:
        from importlib.metadata import version

        return version("aoc")
    except Exception:
        return "unknown"


__version__ = _read_version()
