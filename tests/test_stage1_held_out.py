"""Tests for the held-out lock, the Stage 1 decision rules and their reports."""

import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

from stage1_held_out import FROZEN_PATHS, TAG
from stage1_training_design import (
    ALL_SIGMAS_KMS,
    DECISION_REPORTS,
    MODEL8_VERSIONS,
    PREDICTORS,
    RunSettings,
    _window_centres,
    decision_reports,
    decision_scores,
    envelope_scores,
    extract_records,
    gain_scores,
    model8_scores,
    population_scores,
    run_configs,
    window_signals,
)

from dualgrav.calibration import (
    DECISION_STARS,
    build_stage1_1d_design,
    detection_metrics,
    detection_verdict,
    error_reduction,
    filter_runs_by_split,
    fit_correction,
)
from dualgrav.disturbances import no_kick
from dualgrav.potentials import DiscHaloPotential
from dualgrav.provenance import lock_reasons
from dualgrav.simulation import Grid, simulate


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


def test_window_signals_of_a_steady_disc():
    grid = Grid(n_v=481, dz=20.0, dt=0.5, t_max=20.0, t_output=20.0)
    snaps = {
        sigma: simulate(sigma, no_kick, DiscHaloPotential(), _window_centres(), grid)
        for sigma in ALL_SIGMAS_KMS
    }
    signals = window_signals(snaps)
    pull = -DiscHaloPotential().acceleration(400.0)
    for pair in ("12v25", "16v21", "19v37"):
        # One population alone gives no signal. Two have different mean heights in
        # the window, so their difference is a small offset that does not change.
        for name in ("model8_cold", "model8_hot"):
            assert np.abs(signals[f"{pair}/{name}"]).max() < 1e-3 * pull
        for name in PREDICTORS:
            values = signals[f"{pair}/{name}"]
            assert values[1] == pytest.approx(values[0], abs=1e-3 * pull)
            assert np.all(signals[f"{pair}/{name}/variance"] > 0)


def test_reports_from_training_runs():
    grid = Grid(n_v=481, dt=0.5, t_max=200.0, t_output=20.0)
    settings = RunSettings(grid, grid, grid, n_particles=1_000, window_n_v=481)
    specs = [
        s
        for s in filter_runs_by_split(build_stage1_1d_design(), "train")
        if s.gravity_model == "fixed" and s.disturbance_kind in ("steady", "mixed")
    ]
    records, _ = extract_records(specs, run_configs(specs, settings))
    # With no disturbance every signal is zero once the offset is taken away.
    for r in records:
        if r["kind"] == "steady":
            for name in PREDICTORS:
                assert abs(float(r[f"window_{name}"])) < 2e-3

    # Three standard errors of noise flag 0.27% of steady discs. Where 5% is higher
    # than that, fewer are flagged. Noise can only make the correction worse.
    for row in decision_scores(records).values():
        assert row["steady_false_alarm_rate"] == pytest.approx(0.0027, abs=1e-4)
        assert row["error_reduction_with_noise"] < row["error_reduction"]
        assert row["median_threshold"] > 0.05

    result = model8_scores(records)["16v21"]
    assert result["n_stars"] == DECISION_STARS
    scores = result["scores"]
    assert isinstance(scores, dict)
    assert set(scores) == {"difference", *MODEL8_VERSIONS}

    envelope = envelope_scores(records)["16v21"]
    assert set(envelope) == {"all", "mixed"}
    assert envelope["all"] == envelope["mixed"]


def _made_up_records() -> list[dict[str, float | str]]:
    """Return records with known errors: the difference is twice each error."""
    rows: list[dict[str, float | str]] = []
    for kind, error in (("steady", 0.0), ("uniform", 0.1), ("breathing", -0.2)):
        for height in ("400", "800"):
            row: dict[str, float | str] = {
                "gravity": "fixed",
                "kind": kind,
                "pair": "16v21",
                "height_pc": height,
                "time_myr": 200.0,
                "grad_kms_kpc": 1.0,
                "disturbance": kind,
                "err_cold": abs(error),
                "err_hot": abs(error),
            }
            for suffix in ("", "_raw", "_smooth"):
                row[f"signed_difference{suffix}"] = 2 * error
                row[f"signed_err_model9{suffix}"] = error
            for sigma in ALL_SIGMAS_KMS:
                row[f"err_two_sided_{int(sigma)}"] = error / 2
                row[f"err_north_{int(sigma)}"] = 3 * error
                row[f"err_south_{int(sigma)}"] = -4 * error
            for name in PREDICTORS:
                # Model 8 sees only half of the breathing error.
                seen = 0.5 if name != "difference" and kind == "breathing" else 1.0
                row[f"window_{name}"] = seen * error
                row[f"window_{name}_error"] = 0.01
            rows.append(row)
    return rows


def test_reports_of_known_errors():
    records = _made_up_records()
    reports = decision_reports(records)
    assert tuple(reports) == DECISION_REPORTS
    main = reports["decision"]["16v21"]
    assert main["coefficient"] == pytest.approx(0.5)
    by_kind = main["error_reduction_by_kind"]
    assert isinstance(by_kind, dict)
    assert set(by_kind) == {"uniform", "breathing"}
    for kind, size in (("uniform", 0.1), ("breathing", 0.2)):
        assert by_kind[kind]["rms_error"] == pytest.approx(size)
        assert by_kind[kind]["error_reduction"] == pytest.approx(1.0)
        # Only the noise is left, which is 0.5 x 0.01.
        assert by_kind[kind]["error_reduction_with_noise"] == pytest.approx(
            1 - 0.005 / size
        )
    # The 25 km/s errors are half as large, so the fitted factor is too.
    assert reports["reference_25kms"]["16v21"]["coefficient"] == pytest.approx(0.25)
    # Factors from training runs are used as given.
    fixed = decision_reports(records, {n: {"16v21": 0.0} for n in DECISION_REPORTS})
    assert all(r["16v21"]["error_reduction"] == 0.0 for r in fixed.values())

    row = population_scores(records)["25"]["400"]["uniform"]
    assert row["n_cases"] == 1
    assert row["two_sided_rms"] == pytest.approx(0.05)
    assert row["one_sided_rms"] == pytest.approx(0.1 * np.sqrt((9 + 16) / 2))
    assert row["one_sided_max"] == pytest.approx(0.4)

    gain = gain_scores(records)["16v21"]
    reduction, over = gain["error_reduction"], gain["gain_over_model8"]
    assert isinstance(reduction, dict)
    assert isinstance(over, dict)
    assert reduction["difference"] == pytest.approx(1.0)
    # Least squares by hand: factor 1.5, and residuals of 0.05 and 0.05.
    assert over["model8_cold"] == pytest.approx(np.sqrt(0.1))
    assert gain_scores(records, gain_scores(records)) == gain_scores(records)


def test_one_sided_and_spiral_force_errors():
    grid = Grid(n_v=481, dt=0.5, t_max=200.0, t_output=100.0)
    settings = RunSettings(grid, grid, grid, n_particles=1_000, window_n_v=481)
    specs = [
        s
        for s in filter_runs_by_split(build_stage1_1d_design(), "train")
        if s.gravity_model == "fixed"
        and s.pair_sigmas_kms == (16.0, 21.0)
        and (s.disturbance_kind in ("steady", "breathing", "uniform"))
        | (s.forcing_period_myr == 150.0)
    ]
    records, _ = extract_records(specs, run_configs(specs, settings))
    kinds = {r["kind"] for r in records}
    assert kinds == {"steady", "breathing", "uniform", "forcing"}
    for r in records:
        two, north, south = (
            float(r[f"err_{side}_19"]) for side in ("two_sided", "north", "south")
        )
        assert two == pytest.approx(float(r["signed_err_model9"]), abs=1e-12)
        if r["kind"] != "forcing":
            # The fixed pull is the same on both sides, so the errors average.
            assert two == pytest.approx((north + south) / 2, abs=1e-9)
            assert r["signed_err_model9_smooth"] == r["signed_err_model9"]
        if r["kind"] == "breathing":
            assert north == pytest.approx(south, abs=1e-6)
    uniform = [r for r in records if r["kind"] == "uniform"]
    assert max(abs(float(r["err_north_19"])) for r in uniform) > 2 * max(
        abs(float(r["signed_err_model9"])) for r in uniform
    )
    # The spiral's own force is up to a tenth of the disc's pull.
    gaps = [
        abs(float(r["signed_err_model9_smooth"]) - float(r["signed_err_model9"]))
        for r in records
        if r["kind"] == "forcing"
    ]
    assert 0.0 < max(gaps) < 0.15
