"""Tests for the held-out lock and the proposed Stage 1 decision rules."""

import os
import subprocess
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

from stage1_held_out import FROZEN_PATHS, TAG

from dualgrav.calibration import (
    detection_metrics,
    detection_verdict,
    error_reduction,
    fit_correction,
)
from dualgrav.provenance import lock_reasons


def _git(root: Path, *args: str) -> None:
    identity = ["-c", "user.name=test", "-c", "user.email=test@example.invalid"]
    signing = ["-c", "commit.gpgsign=false", "-c", "tag.gpgsign=false"]
    subprocess.run(
        ["git", "-C", str(root), *identity, *signing, *args],
        check=True,
        capture_output=True,
    )


def test_lock_opens_only_at_an_unchanged_tag(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
):
    # A git hook sets these, and they would point git at the project itself.
    for name in [name for name in os.environ if name.startswith("GIT_")]:
        monkeypatch.delenv(name)
    _git(tmp_path, "init")
    (tmp_path / "src").mkdir()
    code = tmp_path / "src" / "a.py"
    code.write_text("A = 1\n")
    _git(tmp_path, "add", ".")
    _git(tmp_path, "commit", "-m", "first")
    assert lock_reasons(TAG, FROZEN_PATHS, tmp_path) == [
        "The tag v0.2.0 does not exist."
    ]

    _git(tmp_path, "tag", "v0.2.0")
    assert lock_reasons(TAG, FROZEN_PATHS, tmp_path) == []

    code.write_text("A = 2\n")
    assert "The working tree is not clean." in lock_reasons(TAG, FROZEN_PATHS, tmp_path)
    _git(tmp_path, "commit", "-am", "changed")
    assert lock_reasons(TAG, FROZEN_PATHS, tmp_path) == [
        "Code or study pages have changed since v0.2.0."
    ]


def test_correction_of_a_known_error():
    difference = [0.1, -0.2, 0.3]
    error = [0.05, -0.1, 0.15]
    k = fit_correction(difference, error)
    assert k == pytest.approx(0.5)
    assert error_reduction(difference, error, k) == pytest.approx(1.0)
    assert error_reduction(difference, error, 0.0) == 0.0
    with pytest.raises(ValueError, match="zero everywhere"):
        fit_correction([0.0], [1.0])
    with pytest.raises(ValueError, match="same shape"):
        fit_correction([1.0], [1.0, 2.0])
    with pytest.raises(ValueError, match="same shape"):
        error_reduction([1.0], [1.0, 2.0], 1.0)
    with pytest.raises(ValueError, match="zero RMS"):
        error_reduction([1.0], [0.0], 1.0)


def test_detection_verdict():
    caught = detection_metrics([0.2] * 30 + [0.0] * 30, [0.2] * 30 + [0.0] * 30, 0.05)
    assert detection_verdict(caught, 5, 0.0) == "pass"
    assert detection_verdict(caught, 4, 0.0) == "inconclusive"
    assert detection_verdict(caught, 5, 0.06) == "fail"
    few = detection_metrics([0.2] * 29, [0.2] * 29, 0.05)
    assert detection_verdict(few, 5, 0.0) == "inconclusive"
    missed = detection_metrics([0.0] * 30, [0.2] * 30, 0.05)
    assert detection_verdict(missed, 5, 0.0) == "fail"
