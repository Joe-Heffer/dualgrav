"""Claude Code Stop hook: run the quick checks before the agent finishes.

It runs when the branch differs from origin/main. It blocks once: if the agent
stops again without fixing the failure, it is let through, and CI reports it.
"""

import json
import os
import subprocess
import sys


def _git(root: str, *args: str) -> str:
    run = subprocess.run(
        ["git", *args], cwd=root, capture_output=True, text=True, check=False
    )
    return run.stdout.strip() if run.returncode == 0 else "unknown"


def main() -> int:
    """Return 2, with the failures on stderr, if a check fails."""
    event = json.load(sys.stdin)
    root = os.environ.get("CLAUDE_PROJECT_DIR", ".")
    changed = _git(root, "status", "--porcelain") or _git(
        root, "diff", "--name-only", "origin/main...HEAD"
    )
    if event.get("stop_hook_active") or not changed:
        return 0
    run = subprocess.run(
        ["uv", "run", "--locked", "python", "scripts/check.py"],
        cwd=root,
        capture_output=True,
        text=True,
        check=False,
    )
    if run.returncode == 0:
        return 0
    print(
        "Checks fail. Fix the cause. Do not loosen a tolerance, change a reference "
        "value or silence a check.\n" + (run.stdout + run.stderr)[-6000:],
        file=sys.stderr,
    )
    return 2


if __name__ == "__main__":
    sys.exit(main())
