# Shared helpers for the AOC workflow.
# Python logic lives in importable modules under scripts/ so it can be unit tested.

import sys as _sys
from pathlib import Path as _Path

_REPO_ROOT = str(_Path(workflow.basedir).parent)
if _REPO_ROOT not in _sys.path:
    _sys.path.insert(0, _REPO_ROOT)

from scripts.busteds_mh import count_busteds_mh_branches  # noqa: E402
