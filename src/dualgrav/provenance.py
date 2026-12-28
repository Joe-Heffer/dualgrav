"""Records of how a result was made."""

import hashlib
import platform
import subprocess
import sys
from datetime import UTC, datetime
from importlib.metadata import version
from pathlib import Path
from typing import Any

import numpy as np

# Files that this process has read with load_input, and their hashes.
_inputs: dict[str, str] = {}


def file_sha256(path: Path) -> str:
    """Return the SHA-256 hash of a file, as hexadecimal text."""
    with path.open("rb") as file:
        return hashlib.file_digest(file, "sha256").hexdigest()


def load_input(path: Path) -> Any:
    """Load a ``.npy`` or ``.npz`` data file, and record its hash.

    Every later ``run_metadata`` in this process lists the file, so that a
    result can be traced to the exact data that made it. The archives that the
    data come from can change, and the data are not committed.
    """
    _inputs[path.name] = file_sha256(path)
    return np.load(path)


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
    lockfile = Path(__file__).parents[2] / "uv.lock"
    packages = ("dualgrav", "numpy", "scipy", "matplotlib", "gaiadr3-zeropoint")
    return {
        "created_utc": datetime.now(UTC).isoformat(timespec="seconds"),
        "git_commit": _git("rev-parse", "HEAD"),
        "git_uncommitted_changes": None if status is None else bool(status),
        # The script's name without its folder, which could name the user.
        "command": [Path(sys.argv[0]).name, *sys.argv[1:]],
        "random_seed": seed,
        "parameters": parameters,
        "input_sha256": dict(sorted(_inputs.items())),
        "lockfile_sha256": file_sha256(lockfile) if lockfile.is_file() else None,
        "platform": {"system": platform.system(), "machine": platform.machine()},
        "versions": {
            "python": platform.python_version(),
            **{name: version(name) for name in packages},
        },
    }
