import sys
from pathlib import Path

# Make the repository root importable so tests can import ``scripts.*``.
ROOT = str(Path(__file__).resolve().parent.parent)
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)
