"""Checks of the effects in Null Test 2 against known answers."""

import sys
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

from dualgrav.estimators import isothermal_window_truth, jeans_from_stars
from dualgrav.mock import MeasurementErrors, draw_isothermal
from dualgrav.nulltest import (
    EARTH_SPEED_KMS,
    BinaryModel,
    binary_velocities_kms,
    match_shares,
    mixture_window_truth,
    radial_weights,
    shift_mean,
    weighted_jeans,
)
from dualgrav.potentials import DiscHaloPotential
from dualgrav.sample import radial_velocity_error_factor
from dualgrav.systematics import selection_error, velocity_error_share
from dualgrav.units import KMS_TO_PC_PER_MYR

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

import null_test_2
import slice_inputs

POTENTIAL = DiscHaloPotential()
WINDOW = (400.0, 200.0)
SIGMA = 19.0 * KMS_TO_PC_PER_MYR


@pytest.fixture(scope="module")
def pool():
    return null_test_2.draw_pool(np.random.SeedSequence(3), 200_000)


@pytest.fixture(scope="module")
def clean(pool):
    return null_test_2.estimate(null_test_2.Case(), pool)


def test_mixture_truth_lies_between_its_parts():
    parts = [isothermal_window_truth(POTENTIAL, s, *WINDOW) for s in (SIGMA, 2 * SIGMA)]
    alone = mixture_window_truth(POTENTIAL, [SIGMA], [1.0], *WINDOW)
    both = mixture_window_truth(POTENTIAL, [SIGMA, 2 * SIGMA], [0.5, 0.5], *WINDOW)
    assert alone == pytest.approx(parts[0], rel=1e-10)
    assert min(parts) < both < max(parts)


@pytest.mark.parametrize("offset", [0.0, 800.0])
def test_radial_weights_give_the_pull_at_the_new_radius(offset):
    """Stars at one radius should feel the pull there, not where they were drawn."""
    length = 2600.0
    stars = draw_isothermal(500_000, 19.0, POTENTIAL, np.random.default_rng(1))
    weights = radial_weights(
        stars.z,
        np.full(stars.z.size, 8200.0 + offset),
        np.full(stars.z.size, SIGMA),
        [(POTENTIAL, length)],
        8200.0,
    )
    scale = np.exp(-offset / length)
    weaker = DiscHaloPotential(
        surface_density=POTENTIAL.surface_density * scale,
        halo_density=POTENTIAL.halo_density * scale,
    )
    truth = isothermal_window_truth(weaker, SIGMA, *WINDOW)
    value, error = weighted_jeans(
        stars.z, stars.v, *WINDOW, weights, np.zeros(stars.z.size)
    )
    assert abs(value - truth) < 4 * error
    if offset:
        assert abs(value - isothermal_window_truth(POTENTIAL, SIGMA, *WINDOW)) > (
            4 * error
        )
    else:
        np.testing.assert_array_equal(weights, 1.0)


def test_shift_mean_of_two_values_is_exact():
    """With two values, the mean fixes the ratio of the weights."""
    factors = shift_mean(np.array([0.0, 1.0]), np.array([1.0, 1.0]), 0.25)
    np.testing.assert_allclose(factors, [1.5, 0.5], rtol=1e-9)


def test_shift_mean_moves_a_large_shift_and_rejects_the_impossible():
    x = np.random.default_rng(1).uniform(7000.0, 8500.0, 10_000)
    weights = np.random.default_rng(2).uniform(0.0, 1.0, x.size)
    factors = shift_mean(x, weights, 8450.0)
    product = factors * weights
    assert product @ x / product.sum() == pytest.approx(8450.0, abs=1e-6)
    assert product.sum() == pytest.approx(weights.sum())
    with pytest.raises(ValueError, match="no weights"):
        shift_mean(x, weights, 8600.0)


# Two stars of one solar mass on a one-year orbit, seen for a moment.
PAIR = BinaryModel(
    fraction=1.0,
    log_period_mean=np.log10(365.25),
    log_period_spread=0.0,
    min_period_days=100.0,
    primary_mass=1.0,
    min_mass_ratio=1.0,
    baseline_days=0.0,
)


def test_binary_speed_follows_keplers_law():
    n = 200_000
    v = binary_velocities_kms(n, PAIR, np.random.default_rng(1))
    speed = EARTH_SPEED_KMS * np.cbrt(2) / 2
    assert np.abs(v).max() <= speed
    # One axis of a random direction has a mean square of 1/3, and a variance of
    # the square of 4/45.
    assert abs(np.mean((v / speed) ** 2) - 1 / 3) < 4 * np.sqrt(4 / 45 / n)


def test_binaries_average_out_break_up_and_can_be_absent():
    rng = np.random.default_rng(1)
    whole_orbit = replace(PAIR, baseline_days=365.25)
    np.testing.assert_allclose(
        binary_velocities_kms(1000, whole_orbit, rng), 0.0, atol=1e-10
    )
    for model in (replace(PAIR, min_period_days=400.0), replace(PAIR, fraction=0.0)):
        assert not binary_velocities_kms(1000, model, rng).any()


def test_weighted_jeans_matches_unweighted_and_repeated_stars():
    rng = np.random.default_rng(1)
    stars = draw_isothermal(20_000, 19.0, POTENTIAL, rng)
    noise = rng.uniform(0.0, 5.0, stars.z.size)
    equal = weighted_jeans(stars.z, stars.v, *WINDOW, np.full(stars.z.size, 2.0), noise)
    plain = jeans_from_stars(stars.z, stars.v, *WINDOW, noise_variance=noise)
    assert equal == pytest.approx(plain, rel=1e-9)
    copies = rng.integers(0, 4, stars.z.size)
    weighted, _ = weighted_jeans(stars.z, stars.v, *WINDOW, copies.astype(float), noise)
    repeated, _ = jeans_from_stars(
        np.repeat(stars.z, copies),
        np.repeat(stars.v, copies),
        *WINDOW,
        noise_variance=np.repeat(noise, copies),
    )
    assert weighted == pytest.approx(repeated, rel=1e-9)
    with pytest.raises(ValueError, match="fewer than three"):
        weighted_jeans(stars.z, stars.v, *WINDOW, np.zeros(stars.z.size), noise)


def test_selection_weights_give_the_predicted_false_acceleration():
    """A loss of 50% per kpc adds σ² d(ln S)/dz, whatever the potential."""
    stars = draw_isothermal(1_000_000, 37.0, POTENTIAL, np.random.default_rng(1))
    zero = np.zeros(stars.z.size)
    gradient = 0.5
    found, before = (
        weighted_jeans(stars.z, stars.v, *WINDOW, weights, zero)[0] / KMS_TO_PC_PER_MYR
        for weights in (np.exp(gradient * stars.z / 1000), zero + 1)
    )
    # The weights also move the true mean pull, by far less than this tolerance.
    expected = selection_error(37.0, gradient)
    assert found - before == pytest.approx(expected, rel=0.05)


def test_case_without_effects_finds_the_truth(pool, clean):
    """Null Test 1: the pipeline adds nothing of its own."""
    index, seen = null_test_2.measure(null_test_2.Case(), pool)
    weights = null_test_2.star_weights(null_test_2.Case(), pool)
    truth = null_test_2.true_pulls()
    for j, name in enumerate(null_test_2.POPULATIONS):
        for k, height in enumerate(null_test_2.WINDOW_CENTRES_PC):
            _, error = weighted_jeans(
                seen["z"],
                seen["v"],
                height,
                null_test_2.WINDOW_HALF_WIDTH_PC,
                weights[name][index],
                seen["noise"],
            )
            pull = -np.sign(height) * clean[j, k]
            assert abs(pull - truth[j, k]) < 4 * error / KMS_TO_PC_PER_MYR


def test_shared_measurements_do_not_change_the_estimates():
    """A repeat reuses measurements. Each case must match a run on its own."""
    seed = np.random.SeedSequence(5)
    together = null_test_2.run_repeat(seed, 20_000)
    pool = null_test_2.draw_pool(np.random.SeedSequence(5), 20_000)
    alone = [null_test_2.estimate(case, pool) for case in null_test_2.CASES.values()]
    np.testing.assert_array_equal(together, alone)


def test_binaries_add_their_share_of_the_pull(pool, clean):
    """Extra spread that is the same at all heights raises the pull by s²/σ²."""
    found = null_test_2.estimate(null_test_2.Case(binaries=(0.0, 1.0)), pool)
    v = pool.binary_v["high_alpha"] / KMS_TO_PC_PER_MYR
    share = velocity_error_share(v, 37.0)
    change = found[1] / clean[1] - 1
    assert share > 0
    np.testing.assert_allclose(found[0], clean[0], rtol=1e-12)
    # Noise from the cross term 2 v u, for the stars in one window.
    inside = np.abs(np.abs(pool.z[pool.is_high]) - 800.0) < 200.0
    noise = 2 * np.sqrt(share) * 14 / np.sqrt(inside.sum() * 0.2)
    assert np.all(np.abs(change - share) < 4 * noise)


def test_share_kept_matches_the_audit_figures():
    z = np.array([-1150.0, -200.0, 200.0, 200.0])
    high = np.array([True, True, True, False])
    kept = np.exp(null_test_2.log_share_kept(z, high))
    np.testing.assert_allclose(kept, [0.7, 1.0, 0.6, 1.0])


def test_wrong_labels_conserve_stars(pool):
    case = null_test_2.Case(wrong_labels=True)
    plain = null_test_2.star_weights(null_test_2.Case(), pool)
    mixed = null_test_2.star_weights(case, pool)
    np.testing.assert_allclose(sum(mixed.values()), sum(plain.values()))
    leaked = mixed["low_alpha"][pool.is_high].sum()
    assert leaked == pytest.approx(0.05 * plain["high_alpha"].sum())


def test_matching_removes_the_radius_offset(pool):
    index, seen = null_test_2.measure(null_test_2.Case(), pool)
    weights = {
        name: each[index]
        for name, each in null_test_2.star_weights(null_test_2.Case(), pool).items()
    }
    kernel = np.ones(seen["z"].size)
    radius = seen["radius"]
    weights["high_alpha"] = weights["high_alpha"] * shift_mean(
        radius, weights["high_alpha"], 8100.0
    )
    matched = null_test_2.match_low_to_high(radius, kernel, weights)
    offsets = [
        np.average(radius, weights=w["low_alpha"])
        - np.average(radius, weights=w["high_alpha"])
        for w in (weights, matched)
    ]
    assert offsets[0] > 50
    # What is left is the offset within bins of 100 pc.
    assert abs(offsets[1]) < 5


def test_unmatched_radii_lower_the_low_alpha_pull(pool, clean):
    """Low-α stars are further out, so matching must remove a negative difference."""

    def difference(case):
        change = null_test_2.estimate(case, pool) - clean
        return -np.sign(null_test_2.WINDOW_CENTRES_PC) * (change[0] - change[1])

    apart = difference(null_test_2.Case(radius=True))
    matched = difference(null_test_2.Case(radius=True, matched=True))
    assert apart.mean() < 0
    assert abs(matched.mean()) < abs(apart.mean())


def results_adding(sizes):
    """Results in which each named case adds a share of the low-α pull."""
    truth = null_test_2.true_pulls()
    pulls = np.repeat(truth[None], len(null_test_2.CASES), axis=0)
    for name, size in sizes.items():
        pulls[list(null_test_2.CASES).index(name), 0] += size / 100 * truth[0]
    signs = -np.sign(null_test_2.WINDOW_CENTRES_PC)
    return signs * np.repeat(pulls[None], 3, axis=0)


def test_allowance_adds_sizes_whatever_their_signs(monkeypatch):
    """Opposite effects must not cancel, and versions of one effect count once.

    The measured selection error stands in place of the assumed selection loss.
    """
    monkeypatch.setattr(null_test_2, "SELECTION_ERROR_PERCENT", (2.0,) * 4)
    baseline = np.abs(null_test_2.baseline_difference())
    sizes = {
        "selection_left": 30.0,
        "binaries": -1.0,
        "zero_point_plus": 3.0,
        "zero_point_minus": -4.0,
        # Not part of the allowance.
        "selection": 50.0,
        "distance_errors_at_cut": -50.0,
    }
    for k, row in enumerate(null_test_2.allowances(results_adding(sizes))):
        assert float(row["bias_allowance_pct"]) == pytest.approx(
            7.0 + baseline[k], abs=1e-3
        )
        assert row["locked"] is False


def test_allowance_uses_a_larger_combined_case(monkeypatch):
    monkeypatch.setattr(null_test_2, "SELECTION_ERROR_PERCENT", (0.0,) * 4)
    baseline = null_test_2.baseline_difference()
    rows = null_test_2.allowances(
        results_adding({"binaries": 1.0, "combined_plus_minus": 9.0})
    )
    for k, row in enumerate(rows):
        assert row["largest_combined_case"] == "combined_plus_minus"
        assert float(row["bias_allowance_pct"]) == pytest.approx(
            9.0 + baseline[k], abs=1e-3
        )


def test_understated_errors_scatter_more_than_quoted(pool):
    """The scatter follows the true errors. The correction sees the quoted ones."""
    errors = MeasurementErrors(proper_motion=0.5, radial_velocity=20.0)
    clean_index, clean_seen = null_test_2.measure(null_test_2.Case(), pool)
    index, seen = null_test_2.measure(
        null_test_2.Case(errors=errors, astrometry_factor=2.0, velocity_factor=2.0),
        pool,
    )
    # Positions have no errors here, so both cases keep the same stars.
    np.testing.assert_array_equal(index, clean_index)
    ratio = np.mean((seen["v"] - clean_seen["v"]) ** 2) / np.mean(seen["noise"])
    assert abs(ratio - 4.0) < 4 * 4.0 * np.sqrt(4 / index.size)


def test_summary_pairs_each_case_with_the_clean_one():
    """Noise shared by all cases must cancel in what an effect adds."""
    truth = null_test_2.true_pulls()
    signs = -np.sign(null_test_2.WINDOW_CENTRES_PC)
    shared = np.random.default_rng(1).normal(0, 0.5, (6, 1, *truth.shape))
    pulls = truth + np.repeat(shared, len(null_test_2.CASES), axis=1)
    last = len(null_test_2.CASES) - 1
    pulls[:, last, 0] += 0.01 * truth[0]
    rows = null_test_2.summarise(signs * pulls)
    for row in rows[-4:]:
        assert row["added_difference_pct"] == "1.000"
        assert row["added_difference_se"] == "0.000"


def test_radial_velocity_error_factor_matches_the_published_values():
    found = radial_velocity_error_factor(np.array([6.0, 8.0, 10.0, 11.0, 12.0]))
    # Worked from Table 1 of Babusiaux et al. (2022).
    assert found == pytest.approx([1.64728, 1.64728, 1.424, 1.22902, 0.97872])


def test_match_shares_gives_the_wanted_shares():
    x = np.array([0.5, 0.6, 1.5, 2.5, 9.0])
    weights = np.ones(5)
    edges = np.array([0.0, 1.0, 2.0, 3.0, 4.0])
    # The last bin has a share and no stars, so it is left out.
    new = weights * match_shares(x, weights, edges, np.array([1.0, 2.0, 1.0, 5.0]))
    assert new == pytest.approx([0.625, 0.625, 2.5, 1.25, 0.0])


def test_mix_gradient_recovers_a_known_loss():
    """Losing the colder half raises the spread by a known amount with distance."""
    rng = np.random.default_rng(5)
    n = 400_000
    distance = rng.uniform(0.5, 2.0, n)
    mix = 0.3
    cold_share = 1 / (1 + np.exp(mix * (distance - 1.25)))
    sigma = np.where(rng.random(n) < cold_share, *null_test_2.SIGMA_KMS["low_alpha"])
    squares = (sigma * rng.standard_normal(n)) ** 2
    slope = slice_inputs.fit_spread(
        squares, np.zeros(n, int), np.zeros(n), rng.standard_normal(n), distance
    )
    # The noise on the slope is sqrt(2 / n) over the spread of distance, about
    # 0.005, which is 0.04 in the gradient.
    assert slice_inputs.mix_gradient(slope) == pytest.approx(mix, abs=0.16)
