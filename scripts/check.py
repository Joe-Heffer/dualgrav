"""Run the repository's checks and report every failure, not only the first.

The default run takes under a minute, and is what the coding agent's Stop hook
uses. ``--full`` runs what CI runs, apart from Lean and the reference lookup.
"""

import argparse
import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
UV = ["uv", "run", "--locked"]

STATIC = [
    [*UV, "ruff", "check", "."],
    [*UV, "ruff", "format", "--check", "."],
    [*UV, "mypy"],
    [*UV, "lint-imports"],
    [*UV, "deptry", "."],
    ["uv", "lock", "--check"],
    [*UV, "actionlint"],
    [*UV, "zizmor", "--offline", ".github/workflows"],
]
QUICK_TESTS = [
    "tests/test_repo_checks.py",
    "tests/test_references.py",
    "tests/test_agent_hooks.py",
]
FULL = [
    [*UV, "pytest", "-n", "auto", "--dist=loadscope", "--cov"],
    [*UV, "--group", "docs", "mkdocs", "build", "--strict"],
]


def main() -> int:
    """Run the checks and return 1 if any failed."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true", help="all tests and the site")
    args = parser.parse_args()
    commands = STATIC + (FULL if args.full else [[*UV, "pytest", "-q", *QUICK_TESTS]])
    failed = []
    test_env = {**os.environ, "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1"}
    for command in commands:
        env = test_env if "pytest" in command else None
        run = subprocess.run(
            command, cwd=ROOT, env=env, capture_output=True, text=True, check=False
        )
        if run.returncode != 0:
            failed.append(" ".join(command))
            print(f"FAILED: {failed[-1]}\n{run.stdout}{run.stderr}")
    print(f"{len(commands) - len(failed)} of {len(commands)} checks passed")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
