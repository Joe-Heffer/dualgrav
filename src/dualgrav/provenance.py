"""Records of how a result was made."""

import platform
import subprocess
from datetime import UTC, datetime
from importlib.metadata import version
from pathlib import Path
from typing import Any


def _git(*args: str) -> str | None:
    """Run git in the source folder, or return None if that is not possible."""
    try:
        result = subprocess.run(
            ["git", *args],
            cwd=Path(__file__).parent,
            capture_output=True,
            text=True,
            check=True,
        )
    except (OSError, subprocess.CalledProcessError):
        return None
    return result.stdout.strip()


def run_metadata(parameters: dict[str, Any], seed: int | None) -> dict[str, Any]:
    """Describe a run, so that it can be repeated.

    Args:
        parameters: Everything that affects the result. Must be JSON-compatible.
        seed: Random seed, or None if the run uses no random numbers.
    """
    status = _git("status", "--porcelain")
    return {
        "created_utc": datetime.now(UTC).isoformat(timespec="seconds"),
        "git_commit": _git("rev-parse", "HEAD"),
        "git_uncommitted_changes": None if status is None else bool(status),
        "random_seed": seed,
        "parameters": parameters,
        "versions": {
            "python": platform.python_version(),
            **{name: version(name) for name in ("dualgrav", "numpy", "matplotlib")},
        },
    }
