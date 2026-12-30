"""Tests for the held-out lock, the Stage 1 decision rules and their reports."""

import json
import os
import subprocess
import sys
from dataclasses import asdict
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

import stage1_settings_comparison
from results_manifest import compare as compare_results
from stage1_held_out import FROZEN_PATHS, TAG, training_reasons
from stage1_settings_comparison import compare, shared_records
from stage1_training_design import (
    ALL_SIGMAS_KMS,
    DECISION_REPORTS,
    MODEL8_VERSIONS,
    PREDICTORS,
    SETTINGS,
    RunSettings,
    _raw_window_estimate,
    _window_centres,
    _window_errors,
    decision_reports,
    decision_scores,
    envelope_scores,
    extract_records,
    gain_scores,
    model8_scores,
    population_choice,
    population_scores,
    run_configs,
    window_envelope_scores,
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
from dualgrav.units import KMS_TO_PC_PER_MYR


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


def test_factors_must_come_from_training_runs_at_the_held_out_settings():
    def written(split: str, name: str) -> dict[str, dict[str, object]]:
        parameters = {"split": split, "settings": asdict(SETTINGS[name])}
        return json.loads(json.dumps({"provenance": {"parameters": parameters}}))

    assert training_reasons(written("train", "held_out")) == []
    assert len(training_reasons(written("train", "coarse"))) == 1
    assert len(training_reasons(written("held_out", "held_out"))) == 1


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
    for sigma in ALL_SIGMAS_KMS:
        # With no mean motion the two forms are the same, and near the true pull.
        jeans = signals[f"{int(sigma)}/jeans"]
        assert signals[f"{int(sigma)}/raw"] == pytest.approx(jeans, abs=1e-6 * pull)
        assert -jeans[:, 0] == pytest.approx(pull, rel=0.1)


def test_raw_window_estimate_keeps_the_mean_velocity():
    """Stars that all drift at u read ⟨v²⟩ = s² + u², for a density exp(-z/h)."""
    z, v = np.linspace(380.0, 420.0, 21), np.linspace(-100.0, 100.0, 401)
    s, u, h = 10.0, 6.0, 300.0
    density = np.exp(-z / h)[:, None] * np.exp(-((v - u) ** 2) / (2 * s**2))
    # Integrating by parts, the estimate is exact for an exponential.
    assert _raw_window_estimate(density, z, v) == pytest.approx(
        -(s**2 + u**2) / h, rel=1e-4
    )


def test_window_errors_take_away_the_calm_offset():
    """An estimate off by a constant has no error, even if the true pull moves."""
    calm_truth = np.full((3, 2), -2.0)
    truth = np.array([[-2.0, -2.0], [-2.5, -2.0], [-1.6, -2.0]])
    calm = {
        f"{int(s)}/{f}": calm_truth + 0.3
        for s in ALL_SIGMAS_KMS
        for f in ("jeans", "raw")
    }
    signals = dict.fromkeys(calm, truth + 0.3)
    signals["16/jeans"] = signals["16/jeans"] + 0.1 * truth
    # Model 9 is 21 km/s at 800 pc only, so this must show there and not at 400 pc.
    hotter = signals | {"21/jeans": signals["21/jeans"] + 0.2 * truth}
    out = _window_errors(hotter, calm, truth, calm_truth, truth, (16.0, 37.0))
    assert out["window_err_model9"][:, 0] == pytest.approx(0.0, abs=1e-12)
    assert out["window_err_model9"][:, 1] == pytest.approx(0.2)
    out = _window_errors(signals, calm, truth, calm_truth, truth / 2, (16.0, 21.0))
    assert out["window_err_model9"] == pytest.approx(0.0, abs=1e-12)
    assert out["window_err_model9_raw"] == pytest.approx(0.0, abs=1e-12)
    assert out["window_err_16"] == pytest.approx(0.1)
    assert out["window_difference_smooth"] == pytest.approx(0.2)
    # The true pull is twice the smooth one here, so the error is 100%.
    assert out["window_err_model9_smooth"] == pytest.approx(1.0)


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

    for r in records:
        if r["kind"] == "steady":
            assert abs(float(r["window_err_model9"])) < 2e-3
        # The windowed errors and differences must agree with each other.
        cold, hot = str(r["pair"]).split("v")
        gap = float(r[f"window_err_{cold}"]) - float(r[f"window_err_{hot}"])
        assert gap == pytest.approx(float(r["window_difference"]), abs=1e-12)

    # The fixed potential's pull does not change, and is 1.54 km/s/Myr at 400 pc.
    for r in records:
        true = -DiscHaloPotential().acceleration(float(r["height_pc"]))
        assert float(r["true_pull_kms_myr"]) == pytest.approx(
            float(true) / KMS_TO_PC_PER_MYR, rel=1e-9
        )
        # At 800 pc model 9 is the hot half of the pair. With all of the stars, its
        # variance is half of what it adds to the variance of the difference.
        if r["pair"] == "16v21" and r["height_pc"] == "800":
            share = 2 * float(r["window_model9_error"]) ** 2
            assert 0 < share < float(r["window_difference_error"]) ** 2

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
            for suffix in ("_raw", "_smooth"):
                row[f"window_difference{suffix}"] = error
                row[f"window_err_model9{suffix}"] = error / 4
            row["window_err_model9"] = error / 4
            for sigma in ALL_SIGMAS_KMS:
                row[f"window_err_{int(sigma)}"] = error / 8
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
    # Only the reduction moves to the window. Its factor there is 1/4, and 1/2 at
    # a single height.
    main = reports["decision"]["16v21"]
    assert main["coefficient"] == pytest.approx(0.25)
    single = reports["single_height"]["16v21"]
    assert single["coefficient"] == pytest.approx(0.5)
    assert single["detection"] == main["detection"]
    assert main["detection"]["all"]["n_high"] == 2
    # Windowed errors are 2.5% and 5%, so none is above 10%.
    assert reports["in_window"]["16v21"]["detection"]["all"]["n_high"] == 0
    by_kind = main["error_reduction_by_kind"]
    assert isinstance(by_kind, dict)
    assert set(by_kind) == {"uniform", "breathing"}
    for kind, size in (("uniform", 0.1), ("breathing", 0.2)):
        assert by_kind[kind]["rms_error"] == pytest.approx(size / 4)
        assert by_kind[kind]["error_reduction"] == pytest.approx(1.0)
        # Only the noise is left, which is 0.25 x 0.01.
        assert by_kind[kind]["error_reduction_with_noise"] == pytest.approx(
            1 - 0.01 / size
        )
    # The 25 km/s errors are half as large, so the fitted factor is too.
    assert reports["reference_25kms"]["16v21"]["coefficient"] == pytest.approx(0.125)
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

    envelope = window_envelope_scores(records)["16v21"]
    assert set(envelope) == {"no_noise", "35000", "200000"}
    clean = envelope["no_noise"]
    assert isinstance(clean, dict)
    assert set(clean) == {"all", "uniform", "breathing", "400", "800"}
    # Within 10%, only the uniform case agrees. Its windowed error is 2.5%.
    within = {row["cap"]: row for row in clean["400"]["model9"]}
    assert within[0.10]["agreeing_fraction"] == pytest.approx(0.5)
    assert within[0.10]["max_error"] == pytest.approx(0.025)


def test_comparison_of_settings_separates_accuracy_from_extra_records():
    coarse = _made_up_records()
    # The fine runs find a windowed error 0.01 larger, and save one more time.
    fine = [
        row | {"window_err_model9": float(row["window_err_model9"]) + 0.01}
        for row in coarse
    ]
    extra = [row | {"time_myr": 1400.0} for row in fine]
    old, new = shared_records(coarse, fine + extra)
    assert old == coarse
    assert new == fine

    result = compare(coarse, fine + extra)
    assert result["n_records"] == {
        "coarse": 6,
        "coarse_shared": 6,
        "fine_shared": 6,
        "fine": 12,
    }
    # A made-up record is at 200 Myr, so only the first window has shared ones.
    assert {tuple(row["window_myr"]) for row in result["largest_changes"]} == {
        (100.0, 600.0)
    }
    for row in result["largest_changes"]:
        assert row["window_err_model9"]["largest_change"] == pytest.approx(0.01)
        assert row["window_difference"]["largest_change"] == 0.0
    scores = result["scores"]
    assert scores["coarse"] == scores["coarse_shared"]
    assert scores["coarse"]["decision"]["16v21"]["reduction_passes"]
    # Every error and difference is in proportion, until the shift of 0.01.
    assert scores["coarse"]["decision"]["16v21"]["error_reduction"] == pytest.approx(1)
    assert scores["fine_shared"]["decision"]["16v21"]["error_reduction"] < 0.9
    with pytest.raises(ValueError, match="same disturbance"):
        shared_records(coarse + coarse, fine)


def test_reproductions_of_the_comparison_agree(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
):
    """Times and paths in the input files must not count as a difference."""
    for run, created in (("first", "Monday"), ("second", "Tuesday")):
        folder = tmp_path / run
        folder.mkdir()
        source = folder / "training.json"
        payload = {
            "records": _made_up_records(),
            "provenance": {"created_utc": created},
        }
        source.write_text(json.dumps(payload), encoding="utf-8")
        argv = ["compare", "--coarse", str(source), "--fine", str(source)]
        monkeypatch.setattr(sys, "argv", [*argv, "--output-dir", str(folder)])
        stage1_settings_comparison.main()
        source.unlink()
    assert compare_results(tmp_path / "first", tmp_path / "second") == []


def test_population_choice_balances_the_errors():
    def errors(cold: float) -> dict[str, dict[str, dict[str, dict[str, float | int]]]]:
        """Return errors that fall as the dispersion rises."""
        return {
            str(int(s)): {
                h: {
                    "all": {
                        "two_sided_rms": cold * 12 / s,
                        "one_sided_rms": 2 * cold * 12 / s,
                    }
                }
                for h in ("400", "800")
            }
            for s in ALL_SIGMAS_KMS
        }

    # With no disequilibrium the coldest population is best, because every other
    # error grows with the dispersion. With a huge one the hottest is best.
    assert {r["chosen_sigma_kms"] for r in population_choice(errors(0.0))} == {12.0}
    assert {r["chosen_sigma_kms"] for r in population_choice(errors(9.0))} == {37.0}
    rows = population_choice(errors(0.0))
    assert [(r["model"], r["height_pc"], r["n_stars"]) for r in rows] == [
        ("9", 400.0, 35_000),
        ("3", 400.0, 17_500),
        ("9", 800.0, 29_000),
        ("3", 800.0, 14_500),
    ]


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
        sigma = {"400": 19, "800": 21}[str(r["height_pc"])]
        two, north, south = (
            float(r[f"err_{side}_{sigma}"]) for side in ("two_sided", "north", "south")
        )
        assert two == pytest.approx(float(r["signed_err_model9"]), abs=1e-12)
        assert r["window_err_model9"] == r[f"window_err_{sigma}"]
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
