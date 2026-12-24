"""Selection-inference engines: how each selection method is invoked.

The workflow asks an engine for the command that runs one method on one
partition. HyPhy 2.5 is the only engine, and its commands are exactly the ones
AOC has always run (``tests/test_v23.py`` pins them). The interface leaves room
for an experimental backend, such as HyPhy 3 or WALRUS, once one is released.
Such a backend must write the same JSON fields the parsers read, or ship its
own parsers. It must also be validated with ``aoc compare-hyphy`` before
anyone relies on it. Statistically different methods are not interchangeable
just because they share this interface.
"""

from __future__ import annotations

import shlex
from dataclasses import dataclass
from typing import Protocol

from .standard import TESTED_HYPHY_RUNTIMES

SELECTION_METHODS = ("FEL", "MEME", "ABSREL", "BUSTEDS-MH", "RELAX", "CFEL")

#: HyPhy's own switch; quoted as one shell word.
TOLERATE_NUMERICAL_ERRORS = "ENV=TOLERATE_NUMERICAL_ERRORS=1;"


class SelectionEngine(Protocol):
    name: str
    tested_runtimes: tuple[str, ...]

    def argv(self, method: str, alignment: str, tree: str, output: str, *,
             branches: str | None = None, threads: int | None = None) -> list[str]:
        """Arguments that run ``method``; ``branches`` is the tested branch label, if any."""
        ...


@dataclass(frozen=True)
class HyPhy25:
    """HyPhy 2.5 command-line interface (validated runtime: 2.5.74)."""

    executable: str = "hyphy"
    name: str = "hyphy-2.5"
    tested_runtimes: tuple[str, ...] = TESTED_HYPHY_RUNTIMES

    def argv(self, method: str, alignment: str, tree: str, output: str, *,
             branches: str | None = None, threads: int | None = None) -> list[str]:
        io = ["--alignment", alignment, "--tree", tree, "--output", output]
        branch = ["--branches", branches] if branches else []
        if method == "FEL":
            args = ["FEL", *io, "--ci", "Yes", *branch]
        elif method == "MEME":
            args = ["MEME", *io, *branch, TOLERATE_NUMERICAL_ERRORS]
        elif method == "ABSREL":
            args = ["ABSREL", *io, *branch]
        elif method == "BUSTEDS-MH":
            args = ["BUSTED", *io, "--srv", "Yes", "--multiple-hits", "Double+Triple", *branch]
        elif method == "RELAX":
            args = ["RELAX", *io, "--test", "Test", "--reference", "Background"]
        elif method == "CFEL":
            args = ["contrast-fel", *io, "--branch-set", "Test"]
        else:
            raise ValueError(f"{self.name} does not run {method!r}; known: {', '.join(SELECTION_METHODS)}")
        # HyPhy uses every core unless told otherwise; CPU=N caps it at the job's threads.
        cpu = [f"CPU={int(threads)}"] if threads else []
        return [self.executable, *cpu, *args]


ENGINES = {"hyphy-2.5": HyPhy25}
DEFAULT_ENGINE = "hyphy-2.5"


def get_engine(name: str = DEFAULT_ENGINE, **kwargs) -> SelectionEngine:
    try:
        return ENGINES[name](**kwargs)
    except KeyError:
        raise ValueError(f"selection_engine must be one of {sorted(ENGINES)}, got {name!r}") from None


def shell_command(engine: SelectionEngine, method: str, alignment: str, tree: str, output: str, *,
                  branches: str | None = None, threads: int | None = None) -> str:
    """The engine's command as one shell-quoted string."""
    return shlex.join(engine.argv(method, alignment, tree, output, branches=branches, threads=threads))
