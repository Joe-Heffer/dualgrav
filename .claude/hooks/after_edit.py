"""Claude Code PostToolUse hook: check an edited Python or workflow file.

Exit status 2 sends stderr back to the agent. Lint is reported and not fixed,
because a fix can remove an import that the next edit is about to use.
"""

import json
import subprocess
import sys
from pathlib import Path


def _run_commands(commands: list[list[str]]) -> int:
    for command in commands:
        run = subprocess.run(command, capture_output=True, text=True, check=False)
        if run.returncode != 0:
            print(run.stdout + run.stderr, file=sys.stderr)
            return 2
    return 0


def _is_workflow(path: str) -> bool:
    parts = Path(path).parts
    return (
        path.endswith((".yml", ".yaml"))
        and len(parts) >= 3
        and parts[-3:-1] == (".github", "workflows")
    )


def main() -> int:
    """Format and lint Python files, and check GitHub workflow files."""
    path = json.load(sys.stdin).get("tool_input", {}).get("file_path", "")
    if path.endswith(".py"):
        return _run_commands(
            [
                ["uv", "run", "--locked", "ruff", "format", "--force-exclude", path],
                ["uv", "run", "--locked", "ruff", "check", "--force-exclude", path],
            ]
        )
    if _is_workflow(path):
        return _run_commands(
            [
                ["uv", "run", "--locked", "actionlint"],
                ["uv", "run", "--locked", "zizmor", "--offline", path],
            ]
        )
    return 0


if __name__ == "__main__":
    sys.exit(main())
