"""Records of how a result was made."""

import platform
import subprocess
from datetime import UTC, datetime
from importlib.metadata import version
from pathlib import Path
from typing import Any


def _git(*args: str, cwd: Path | None = None) -> str | None:
    """Run git, by default in the source folder. Return None if it fails."""
    try:
        result = subprocess.run(
            ["git", *args],
            cwd=Path(__file__).parent if cwd is None else cwd,
            capture_output=True,
            text=True,
            check=True,
        )
    except (OSError, subprocess.CalledProcessError):
        return None
    return result.stdout.strip()


def lock_reasons(tag: str, frozen_paths: tuple[str, ...], root: Path) -> list[str]:
    """Return why a run locked to a release tag may not start.

    It may start only if ``tag`` is in the history of HEAD, ``frozen_paths``
    are unchanged since the tag, and the working tree is clean. An empty list
    means that it may.

    Args:
        tag: Name of the git tag.
        frozen_paths: Paths that must not have changed, relative to ``root``.
        root: Top folder of the repository.
    """
    if _git("rev-parse", "--verify", f"refs/tags/{tag}", cwd=root) is None:
        return [f"The tag {tag} does not exist."]
    reasons = []
    if _git("merge-base", "--is-ancestor", tag, "HEAD", cwd=root) is None:
        reasons.append(f"The tag {tag} is not in the history of HEAD.")
    if _git("diff", "--quiet", tag, "--", *frozen_paths, cwd=root) is None:
        reasons.append(f"Code or study pages have changed since {tag}.")
    if _git("status", "--porcelain", cwd=root) != "":
        reasons.append("The working tree is not clean.")
    return reasons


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
