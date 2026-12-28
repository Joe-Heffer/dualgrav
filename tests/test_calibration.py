"""Tests for Stage 1 calibration metrics, selection rule, and run design."""

import math
import sys
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest
from hypothesis import given, settings
from hypothesis import strategies as st

from dualgrav.calibration import (
    FLAG_NOISE_SIGMA,
    FLAG_THRESHOLD,
    MIN_HIGH_DISTURBANCES,
    MODEL8_FIXED_FPR,
    MODEL8_MIN_AUC_GAIN,
    MODEL8_MIN_DETECTION_GAIN,
    STAGE1_PAIRS,
    NoisyScore,
    beats_model8,
    breathing_gradient_kms_kpc,
    build_stage1_1d_design,
    choose_baseline_population,
    conditional_upper_envelope,
    detection_metrics,
    filter_runs_by_split,
    flag_threshold,
    noisy_score,
    noisy_upper_envelope,
    population_error_budget,
    rms_error_recovered,
    roc_curve_and_auc,
    wilson_interval,
)
from dualgrav.units import KMS_TO_PC_PER_MYR

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

from stage1_held_out import HELD_OUT_SETTINGS
from stage1_training_design import TRAINING_SETTINGS, without_late_self_gravity


def test_breathing_gradient_recovers_linear_flow():
    z = np.array([-800.0, -400.0, 0.0, 400.0, 800.0])
    v = np.linspace(-80.0, 80.0, 321)
    gamma_kms_kpc = 3.5
    u_pc_myr = (gamma_kms_kpc * (z / 1000.0)) * KMS_TO_PC_PER_MYR
    sigma = 15.0 * KMS_TO_PC_PER_MYR
    f = np.exp(-0.5 * ((v[None, :] - u_pc_myr[:, None]) / sigma) ** 2)
    measured = breathing_gradient_kms_kpc(f, z, v, z_max_pc=800.0)
    assert math.isclose(measured, gamma_kms_kpc, rel_tol=1e-4)

    with pytest.raises(ValueError, match="shape"):
        breathing_gradient_kms_kpc(np.ones((2, 2)), z, v)
    with pytest.raises(ValueError, match="No non-zero heights"):
        breathing_gradient_kms_kpc(f, np.zeros_like(z), v)
    with pytest.raises(ValueError, match="zero"):
        breathing_gradient_kms_kpc(np.zeros_like(f), z, v)


def test_rms_error_recovered():
    assert math.isclose(rms_error_recovered([1.0, -1.0], [2.0, -2.0]), 0.5)
    with pytest.raises(ValueError, match="same shape"):
        rms_error_recovered([1.0], [1.0, 2.0])
    with pytest.raises(ValueError, match="zero RMS"):
        rms_error_recovered([1.0, 2.0], [0.0, 0.0])


def test_wilson_interval_and_detection_metrics():
    assert wilson_interval(0, 0) == (0.0, 1.0)
    lo0, hi0 = wilson_interval(0, 10)
    assert lo0 == 0.0
    assert 0.0 < hi0 < 0.4
    lo1, hi1 = wilson_interval(10, 10)
    assert 0.6 < lo1 < 1.0
    assert hi1 == 1.0
    with pytest.raises(ValueError, match="0 <= k <= n"):
        wilson_interval(5, 3)
    with pytest.raises(ValueError, match="confidence"):
        wilson_interval(1, 2, confidence=1.0)

    ind = np.array([0.01, 0.04, 0.08, 0.12])
    err = np.array([0.02, 0.05, 0.15, 0.20])
    dm = detection_metrics(ind, err, threshold=0.05, error_cutoff=0.10)
    assert dm.n_high == 2
    assert dm.n_low == 2
    assert dm.detection_rate == 1.0
    assert dm.false_positive_rate == 0.0

    # All-low subset reports nan detection rate cleanly.
    dm_low = detection_metrics([0.01, 0.06], [0.02, 0.03], threshold=0.05)
    assert math.isnan(dm_low.detection_rate)
    assert dm_low.false_positive_rate == 0.5

    # All-high subset reports nan FPR cleanly.
    dm_high = detection_metrics([0.01, 0.06], [0.20, 0.30], threshold=0.05)
    assert dm_high.detection_rate == 0.5
    assert math.isnan(dm_high.false_positive_rate)

    with pytest.raises(ValueError, match="same shape"):
        detection_metrics([0.1], [0.1, 0.2], 0.05)


def test_roc_curve_and_auc():
    _, _, auc_perfect = roc_curve_and_auc([0.1, 0.2, 0.8, 0.9], [0, 0, 1, 1])
    assert math.isclose(auc_perfect, 1.0, abs_tol=1e-12)
    _, _, auc_inv = roc_curve_and_auc([0.9, 0.8, 0.2, 0.1], [0, 0, 1, 1])
    assert math.isclose(auc_inv, 0.0, abs_tol=1e-12)
    _, _, auc_tied = roc_curve_and_auc([0.5, 0.5, 0.5, 0.5], [0, 1, 0, 1])
    assert math.isclose(auc_tied, 0.5, abs_tol=1e-12)

    with pytest.raises(ValueError, match="same shape"):
        roc_curve_and_auc([0.1], [True, False])
    with pytest.raises(ValueError, match="non-empty"):
        roc_curve_and_auc([0.1, 0.2], [True, True])


def test_conditional_upper_envelope():
    ind = np.array([0.01, 0.02, 0.08, 0.20])
    err = np.array([0.03, 0.05, 0.12, 0.30])
    rows = conditional_upper_envelope(ind, err, caps=(0.005, 0.05, 0.10))
    assert rows[0].n_below == 0
    assert math.isnan(rows[0].max_error)
    assert rows[1].n_below == 2
    assert rows[1].max_error == 0.05
    assert rows[2].n_below == 3
    assert rows[2].p90_error <= rows[2].p95_error <= 0.12

    with pytest.raises(ValueError, match="same shape"):
        conditional_upper_envelope([0.1], [0.1, 0.2], [0.1])


def test_population_error_budget_and_selection():
    # Pure disequilibrium favours hottest population.
    pure = [
        population_error_budget(12.0, 0.12, 400.0, 100_000),
        population_error_budget(25.0, 0.04, 400.0, 100_000),
        population_error_budget(37.0, 0.02, 400.0, 100_000),
    ]
    assert choose_baseline_population(pure).sigma_kms == 37.0

    # Large selection slope and tilt pull optimum toward an intermediate dispersion.
    penalised = [
        population_error_budget(
            12.0,
            0.10,
            400.0,
            100_000,
            selection_slope_per_10kms=0.05,
            tilt_fraction=0.30,
        ),
        population_error_budget(
            19.0,
            0.05,
            400.0,
            100_000,
            selection_slope_per_10kms=0.05,
            tilt_fraction=0.30,
        ),
        population_error_budget(
            37.0,
            0.02,
            400.0,
            100_000,
            selection_slope_per_10kms=0.05,
            tilt_fraction=0.30,
        ),
    ]
    assert choose_baseline_population(penalised).sigma_kms == 19.0

    with pytest.raises(ValueError, match="positive"):
        population_error_budget(0.0, 0.05, 400.0, 1000)
    with pytest.raises(ValueError, match="non-negative"):
        population_error_budget(12.0, -0.01, 400.0, 1000)
    with pytest.raises(ValueError, match="non-negative"):
        population_error_budget(12.0, 0.01, 400.0, 1000, tilt_fraction=-0.1)
    with pytest.raises(ValueError, match="non-empty"):
        choose_baseline_population([])


def test_stage1_1d_design_disjoint_and_guarded():
    specs = build_stage1_1d_design()
    run_ids = [s.run_id for s in specs]
    assert len(run_ids) == len(set(run_ids))

    train = filter_runs_by_split(specs, "train")
    assert train
    assert all(s.split == "train" for s in train)

    # Hard guard blocks held-out runs by default.
    with pytest.raises(RuntimeError, match="locked"):
        filter_runs_by_split(specs, "held_out")

    held = filter_runs_by_split(specs, "held_out", allow_held_out=True)
    assert held
    assert all(s.split == "held_out" for s in held)

    # Self-gravity with a continuing force has no accuracy check after 600 Myr.
    for spec in specs:
        unchecked = spec.gravity_model == "self_gravity" and (
            spec.disturbance_kind == "forcing"
        )
        assert spec.duration_myr == (600.0 if unchecked else 1500.0)

    train_seeds = {s.seed for s in train}
    held_seeds = {s.seed for s in held}
    assert train_seeds.isdisjoint(held_seeds)
    assert all(1000 <= s < 2000 for s in train_seeds)
    assert all(2000 <= s < 3000 for s in held_seeds)

    expected_kinds = {"steady", "uniform", "breathing", "mixed", "forcing"}
    assert {s.disturbance_kind for s in train} == expected_kinds
    assert {s.disturbance_kind for s in held} == expected_kinds


def test_held_out_has_enough_strong_kicks():
    # In training, model 9 errors above 10% came only from breathing kicks of at
    # least 5 km/s and mixed kicks of at least 8 km/s (docs/methods/stage1-design.md).
    weakest = {"breathing": 5.0, "mixed": 8.0}
    specs = build_stage1_1d_design()
    for pair in STAGE1_PAIRS:
        strong = {
            (s.disturbance_kind, s.amplitude)
            for s in specs
            if s.split == "held_out"
            and s.gravity_model == "fixed"
            and s.pair_sigmas_kms == pair
            and s.amplitude >= weakest.get(s.disturbance_kind, math.inf)
        }
        assert len(strong) >= MIN_HIGH_DISTURBANCES
        assert max(amplitude for _, amplitude in strong) <= 10.0


@settings(derandomize=True, max_examples=50)
@given(
    k=st.integers(min_value=0, max_value=50),
    n=st.integers(min_value=1, max_value=50),
)
def test_wilson_interval_bounds_property(k: int, n: int):
    kk = min(k, n)
    lo, hi = wilson_interval(kk, n)
    assert 0.0 <= lo <= kk / n <= hi <= 1.0


@settings(derandomize=True, max_examples=50)
@given(
    scores=st.lists(
        st.floats(min_value=-10.0, max_value=10.0, allow_nan=False),
        min_size=2,
        max_size=20,
    ),
    labels=st.lists(st.booleans(), min_size=2, max_size=20),
)
def test_auc_and_envelope_ordering_property(scores: list[float], labels: list[bool]):
    m = min(len(scores), len(labels))
    sc = scores[:m]
    lb = labels[:m]
    if any(lb) and not all(lb):
        _, _, auc = roc_curve_and_auc(sc, lb)
        assert -1e-12 <= auc <= 1.0 + 1e-12

    ind = np.abs(sc)
    err = np.abs(sc) + 0.01
    rows = conditional_upper_envelope(ind, err, caps=(float(np.max(ind)),))
    assert rows[0].p90_error <= rows[0].p95_error <= rows[0].max_error


def test_only_late_self_gravity_is_left_out():
    records: list[dict[str, float | str]] = [
        {"gravity": "fixed", "time_myr": 1400.0},
        {"gravity": "self_gravity", "time_myr": 1160.0},
        {"gravity": "self_gravity", "time_myr": 1200.0},
    ]
    assert without_late_self_gravity(records) == records[:2]


def test_run_settings_cover_every_duration():
    """No run in the catalogue may stop early, or miss its last snapshot."""
    for settings_used in (TRAINING_SETTINGS, HELD_OUT_SETTINGS):
        for spec in build_stage1_1d_design():
            if spec.gravity_model == "self_gravity":
                grid = settings_used.self_gravity
            elif spec.disturbance_kind == "forcing":
                grid = settings_used.forced
            else:
                grid = settings_used.fixed
            assert grid.t_max >= spec.duration_myr
            # Raises if the snapshots do not divide the duration.
            replace(grid, t_max=spec.duration_myr)


def test_flag_threshold_and_fixed_constants():
    assert math.isclose(FLAG_THRESHOLD, 0.05)
    assert math.isclose(FLAG_NOISE_SIGMA, 3.0)
    assert math.isclose(MODEL8_MIN_AUC_GAIN, 0.05)
    assert math.isclose(MODEL8_MIN_DETECTION_GAIN, 0.10)
    assert math.isclose(MODEL8_FIXED_FPR, 0.05)


def test_flag_threshold_follows_the_noise():
    assert flag_threshold(0.0) == FLAG_THRESHOLD
    assert flag_threshold(0.01) == FLAG_THRESHOLD
    assert flag_threshold(0.04) == pytest.approx(0.12)
    for bad in (-0.01, float("nan"), float("inf")):
        with pytest.raises(ValueError, match="finite and non-negative"):
            flag_threshold(bad)


def test_noisy_score_limits():
    signal = np.array([0.3, -0.2, 0.25, 0.01, -0.12, 0.0])
    positive = np.array([True, True, False, False, False, False])
    # With almost no noise it is the ordinary ROC curve of the signal's size.
    clean = noisy_score(signal, np.full(6, 1e-3), positive)
    assert clean.auc == pytest.approx(
        roc_curve_and_auc(np.abs(signal), positive)[2], abs=1e-6
    )
    # With nothing but noise, flagging is no better than chance.
    chance = noisy_score(np.zeros(6), np.full(6, 0.1), positive)
    assert chance.auc == pytest.approx(0.5, abs=1e-6)
    assert chance.detection_rate == pytest.approx(MODEL8_FIXED_FPR, abs=1e-6)


def test_noisy_score_of_a_known_case():
    # At a 5% false-alarm rate the threshold is 1.96 standard errors, so a signal
    # of that size is flagged half the time, plus a tiny part from the other sign.
    score = noisy_score([1.959964, 0.0], [1.0, 1.0], [True, False])
    assert score.detection_rate == pytest.approx(0.5000443, abs=1e-5)


def test_noisy_score_rejects_bad_input():
    for args, message in (
        (([1.0], [1.0, 1.0], [True]), "same shape"),
        (([1.0, 2.0], [1.0, 1.0], [True, True]), "Both positive"),
        (([1.0, 2.0], [1.0, 0.0], [True, False]), "noise finite and positive"),
    ):
        with pytest.raises(ValueError, match=message):
            noisy_score(*args)
    with pytest.raises(ValueError, match="false_alarm_rate"):
        noisy_score([1.0, 2.0], [1.0, 1.0], [True, False], false_alarm_rate=0.0)


def test_model8_margin_uses_the_best_version():
    versions = [NoisyScore(0.80, 0.50), NoisyScore(0.70, 0.60)]
    assert beats_model8(NoisyScore(0.85, 0.0), versions)
    assert beats_model8(NoisyScore(0.0, 0.70), versions)
    # Beats the second version on AUC and the first on detection, but not the best.
    assert not beats_model8(NoisyScore(0.84, 0.69), versions)
    with pytest.raises(ValueError, match="non-empty"):
        beats_model8(NoisyScore(1.0, 1.0), [])


def test_noisy_upper_envelope_against_known_weights():
    # Without noise it is a sharp cut: errors 1 to 10 agree, and 99 does not.
    difference = np.append(np.zeros(10), 0.5)
    errors = np.append(np.arange(1.0, 11.0), 99.0)
    clean = noisy_upper_envelope(difference, np.zeros(11), errors, (0.1,))[0]
    assert clean.agreeing_fraction == pytest.approx(10 / 11)
    assert (clean.p90_error, clean.p95_error, clean.max_error) == (9.0, 10.0, 10.0)

    # Two cases, with noise of one. The weights are those of a Gaussian.
    row = noisy_upper_envelope([0.0, 3.0], [1.0, 1.0], [0.1, 0.4], (1.0,))[0]
    near, far = 0.682689, 0.022718
    assert row.agreeing_fraction == pytest.approx((near + far) / 2, abs=1e-5)
    # The second case has 3.2% of the weight, so it is beyond the 95th percentile.
    assert row.p95_error == 0.1
    assert row.max_error == 0.4
    strict = noisy_upper_envelope(
        [0.0, 3.0], [1.0, 1.0], [0.1, 0.4], (1.0,), min_probability=0.05
    )[0]
    assert strict.max_error == 0.1

    nothing = noisy_upper_envelope([0.5], [0.0], [0.1], (0.1,))[0]
    assert nothing.agreeing_fraction == 0.0
    assert nothing.p90_error is None
    assert nothing.max_error is None
    with pytest.raises(ValueError, match="same shape"):
        noisy_upper_envelope([0.5], [0.0, 1.0], [0.1], (0.1,))


@settings(derandomize=True, max_examples=50)
@given(st.floats(0.01, 0.2), st.floats(1e-4, 0.1))
def test_noisy_upper_envelope_is_even_in_the_difference(cap, noise):
    difference = np.linspace(-0.3, 0.2, 21)
    errors = np.linspace(0.0, 0.5, 21)
    sigma = np.full(21, noise)
    there = noisy_upper_envelope(difference, sigma, errors, (cap,))[0]
    back = noisy_upper_envelope(-difference, sigma, errors, (cap,))[0]
    assert there.agreeing_fraction == pytest.approx(back.agreeing_fraction)
    assert there.p90_error == back.p90_error
