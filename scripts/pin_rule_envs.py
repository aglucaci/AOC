#!/usr/bin/env python3
"""Write Snakemake pin files (exact builds) for the per-rule conda environments.

For every envs/rules/<name>.yaml this runs conda-lock and writes
envs/rules/<name>.<platform>.pin.txt, an @EXPLICIT list of package URLs with
hashes. Snakemake installs from the pin file for the running platform when one
exists (--software-deployment-method conda), so rule environments are exact.

Run after changing a rule environment (needs conda-lock):

    python scripts/pin_rule_envs.py [--platform linux-64 ...]
"""

from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path

ENV_DIR = Path(__file__).resolve().parents[1] / "envs" / "rules"
PLATFORMS = ("linux-64", "osx-64", "osx-arm64")


def pin(env: Path, platforms: list[str], conda_lock: str = "conda-lock") -> None:
    cmd = [conda_lock, "lock", "-f", str(env), "--kind", "explicit",
           "--filename-template", str(env.with_name(f"{env.stem}.{{platform}}.pin.txt"))]
    for p in platforms:
        cmd += ["-p", p]
    subprocess.run(cmd, check=True)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--platform", nargs="+", default=list(PLATFORMS))
    ap.add_argument("--conda-lock", default="conda-lock")
    args = ap.parse_args(argv)
    for env in sorted(ENV_DIR.glob("*.yaml")):
        pin(env, args.platform, args.conda_lock)
    return 0


if __name__ == "__main__":
    sys.exit(main())
