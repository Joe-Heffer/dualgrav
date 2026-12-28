"""Claude Code PostToolUse hook: format an edited Python file and report lint.

Exit status 2 sends stderr back to the agent. Lint is reported and not fixed,
because a fix can remove an import that the next edit is about to use.
"""

import json
import subprocess
import sys


def main() -> int:
    """Format and lint the edited file."""
    path = json.load(sys.stdin).get("tool_input", {}).get("file_path", "")
    if not path.endswith(".py"):
        return 0
    for action in (["format"], ["check"]):
        run = subprocess.run(
            ["uv", "run", "--locked", "ruff", *action, "--force-exclude", path],
            capture_output=True,
            text=True,
            check=False,
        )
        if run.returncode != 0:
            print(run.stdout + run.stderr, file=sys.stderr)
            return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
