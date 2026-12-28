"""Checks of the estimators that use a wide range of heights."""

import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pytest

from dualgrav.dynamics import leapfrog
from dualgrav.estimators import _window, jeans_from_stars
from dualgrav.fullheight import (
    MIXTURE_SIGMAS_KMS,
    _mixture_shares,
    fit_isothermal,
    fit_mixture,
    jeans_smooth,
    jeans_strength,
)
from dualgrav.mock import draw_isothermal
from dualgrav.populations import isothermal
from dualgrav.potentials import DiscHaloPotential
from dualgrav.units import KMS_TO_PC_PER_MYR

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

from full_height_table import in_range_shares, outside_slice, smooth_steady
from tracer_counts import by_kind, summary

POTENTIAL = DiscHaloPotential()
DISC = DiscHaloPotential(halo_density=0.0)
HALO = DiscHaloPotential(surface_density=0.0)
RANGE = (200.0, 1200.0)
SIGMAS = [19.0, 37.0]


def smooth(*sigmas, step=10.0, n_v=601):
    """Return a steady model on a grid, as heights, velocities and weights."""
    side = np.arange(200.0 + step / 2, 1200.0, step)
    z, v = np.meshgrid(np.append(-side, side), np.linspace(-240, 240, n_v))
    f = sum(isothermal(z, v, sigma, POTENTIAL) for sigma in sigmas)
    return z.ravel(), v.ravel(), f.ravel()


@pytest.mark.parametrize("sigma", SIGMAS)
def test_every_estimator_recovers_a_steady_potential(sigma):
    z, v, f = smooth(sigma)
    one = fit_isothermal(z, v, [POTENTIAL], RANGE, f)
    two = fit_isothermal(z, v, [DISC, HALO], RANGE, f)
    wide, _ = jeans_strength(z, v, POTENTIAL, 700, 500, weights=f)
    assert one.strengths == pytest.approx([1], abs=1e-3)
    assert two.strengths == pytest.approx([1, 1], abs=1e-2)
    assert two.acceleration(400)[0] == pytest.approx(
        float(POTENTIAL.acceleration(400)), rel=1e-3
    )
    assert wide == pytest.approx(1, abs=1e-3)


def test_only_the_jeans_form_survives_a_mixture_of_dispersions():
    # A sum of steady populations is steady, but it is not isothermal.
    z, v, f = smooth(16.0, 40.0)
    assert jeans_strength(z, v, POTENTIAL, 700, 500, weights=f)[0] == pytest.approx(
        1, abs=1e-3
    )
    assert abs(fit_isothermal(z, v, [POTENTIAL], RANGE, f).strengths[0] - 1) > 0.02


def test_constants_and_losses_that_should_not_matter():
    z, v, f = smooth(19.0)
    expected = fit_isothermal(z, v, [POTENTIAL], RANGE, f).strengths
    moved = fit_isothermal(z, v + 7 + 0.01 * z, [POTENTIAL], RANGE, f).strengths
    lost = np.where(z > 0, f, 0.6 * f)
    np.testing.assert_allclose(moved, expected, rtol=1e-9)
    np.testing.assert_allclose(
        fit_isothermal(z, v, [POTENTIAL], RANGE, lost).strengths, expected, rtol=1e-9
    )


def test_errors_from_a_bending_disc_cancel_with_unequal_sides():
    """A disc moving as a whole gives opposite errors north and south.

    Reversing the kick swaps the two sides. The part of the error that is odd in the
    kick, which includes all of the first order, therefore cancels exactly in an
    equal average, whatever the ratio of stars. The false version pools the stars.
    """
    z, v, _ = smooth(19.0)
    z0, v0 = leapfrog(z, v, POTENTIAL, -0.5, 200)
    lost = np.where(z > 0, 1.0, 1 / 1.35)

    def estimates(kick_kms):
        f = isothermal(z0, v0 - kick_kms * KMS_TO_PC_PER_MYR, 19.0, POTENTIAL) * lost
        north, south, both = (
            jeans_strength(z, v, POTENTIAL, 700, 500, sides=sides, weights=f)[0]
            for sides in ([1], [-1], [-1, 1])
        )
        numbers = [
            (f * _window(z, side * 700, 500)[0] * np.abs(POTENTIAL.acceleration(z)))
            for side in (1, -1)
        ]
        pooled = np.average([north, south], weights=[n.sum() for n in numbers])
        return np.array([north, both, pooled])

    north, both, pooled = (estimates(5.0) - estimates(-5.0)) / 2
    assert abs(north) > 0.02
    assert abs(both) < 1e-10
    assert abs(pooled) > 0.1 * abs(north)


def test_losing_stars_on_one_side_changes_nothing_and_an_empty_side_fails():
    stars = draw_isothermal(20_000, 25.0, POTENTIAL, np.random.default_rng(3))
    z, v = stars.z, stars.v
    even = jeans_strength(z, v, POTENTIAL, 700, 500)[0]
    lost = np.where(z > 0, 1.0, 0.5)
    uneven = jeans_strength(z, v, POTENTIAL, 700, 500, weights=lost)[0]
    assert uneven == pytest.approx(even, rel=1e-12)
    with pytest.raises(ValueError, match="no stars"):
        jeans_strength(z[z > 0], v[z > 0], POTENTIAL, 700, 500)


def test_one_window_matches_jeans_from_stars():
    stars = draw_isothermal(20_000, 25.0, POTENTIAL, np.random.default_rng(1))
    strength, error = jeans_strength(stars.z, stars.v, POTENTIAL, 400, 200, sides=[1])
    kernel, _ = _window(stars.z, 400, 200)
    truth = (kernel * POTENTIAL.acceleration(stars.z)).sum() / kernel.sum()
    estimate, quoted = jeans_from_stars(stars.z, stars.v, 400, 200)
    assert strength * truth == pytest.approx(estimate, rel=1e-9)
    assert error * abs(truth) == pytest.approx(quoted, rel=0.02)


def test_error_bars_match_the_scatter_and_the_best_possible():
    sigma, n_repeats = 37.0, 400
    rng = np.random.default_rng(2)
    results = []
    for _ in range(n_repeats):
        stars = draw_isothermal(4000, sigma, POTENTIAL, rng)
        fit = fit_isothermal(stars.z, stars.v, [POTENTIAL], RANGE)
        wide = jeans_strength(stars.z, stars.v, POTENTIAL, 700, 500)
        results.append([fit.strengths[0], fit.covariance[0, 0] ** 0.5, *wide])
    results = np.array(results)
    for estimate, error in (results[:, :2].T, results[:, 2:].T):
        # The scatter of 400 repeats is itself known to about 3.5%.
        assert estimate.std(ddof=1) == pytest.approx(error.mean(), rel=0.12)
        assert abs(estimate.mean() - 1) < 4 * estimate.std() / np.sqrt(n_repeats)

    # Error of the best unbiased estimate: 1/(N var(Φ/σ²)) from heights plus 2/N
    # from velocities.
    z = np.linspace(*RANGE, 4001)
    phi = POTENTIAL.potential(z) / (sigma * KMS_TO_PC_PER_MYR) ** 2
    density = np.exp(-phi)
    variance = np.average(
        (phi - np.average(phi, weights=density)) ** 2, weights=density
    )
    n = 1000
    z, v, f = smooth(sigma)
    fit = fit_isothermal(z, v, [POTENTIAL], RANGE, f * n / f.sum())
    assert fit.covariance[0, 0] == pytest.approx((1 / variance + 2) / n, rel=1e-2)


def test_stars_outside_the_slice():
    # The slice is a sixth of the circle, so a uniform disc has five times as many
    # outside. A density that rises towards the centre adds stars there.
    ratios = outside_slice()
    assert ratios["uniform"] == pytest.approx(5)
    assert 5 < ratios["3.5 kpc"] < ratios["2 kpc"]


def test_mock_mixture_has_the_shares_of_the_smooth_model():
    shares = {16.0: 0.9, 26.0: 0.1}
    in_range = in_range_shares(shares, at_plane=True)
    assert sum(in_range.values()) == pytest.approx(1)
    np.testing.assert_allclose(
        smooth_steady(in_range, at_plane=False), smooth_steady(shares, at_plane=True)
    )


def test_one_window_matches_jeans_from_stars_with_noise_variance():
    rng = np.random.default_rng(11)
    stars = draw_isothermal(20_000, 19.0, POTENTIAL, rng)
    sigma_err = rng.uniform(4.0, 12.0, stars.z.size) * KMS_TO_PC_PER_MYR
    v_obs = stars.v + rng.normal(0.0, sigma_err)
    noise_var = sigma_err**2

    strength, error = jeans_strength(
        stars.z, v_obs, POTENTIAL, 400, 200, sides=[1], noise_variance=noise_var
    )
    kernel, _ = _window(stars.z, 400, 200)
    truth = (kernel * POTENTIAL.acceleration(stars.z)).sum() / kernel.sum()
    estimate, quoted = jeans_from_stars(
        stars.z, v_obs, 400, 200, noise_variance=noise_var
    )
    assert strength * truth == pytest.approx(estimate, rel=1e-9)
    assert error * abs(truth) == pytest.approx(quoted, rel=0.02)

    # Zero noise variance matches the default (None).
    zeros = np.zeros_like(stars.v)
    base_fit = fit_isothermal(stars.z, v_obs, [POTENTIAL], RANGE)
    zero_fit = fit_isothermal(stars.z, v_obs, [POTENTIAL], RANGE, noise_variance=zeros)
    np.testing.assert_allclose(zero_fit.strengths, base_fit.strengths, rtol=1e-12)
    np.testing.assert_allclose(zero_fit.covariance, base_fit.covariance, rtol=1e-12)
    assert jeans_strength(
        stars.z, v_obs, POTENTIAL, 700, 500, noise_variance=zeros
    ) == pytest.approx(jeans_strength(stars.z, v_obs, POTENTIAL, 700, 500), rel=1e-12)


def test_noise_variance_removes_bias_and_matches_scatter():
    sigma_kms, n_repeats = 19.0, 400
    rng = np.random.default_rng(12)
    corrected_fit, uncorrected_fit = [], []
    corrected_wide, uncorrected_wide = [], []
    for _ in range(n_repeats):
        stars = draw_isothermal(4000, sigma_kms, POTENTIAL, rng)
        sigma_err = rng.uniform(5.0, 11.0, stars.z.size) * KMS_TO_PC_PER_MYR
        v_obs = stars.v + rng.normal(0.0, sigma_err)
        noise_var = sigma_err**2

        fit_c = fit_isothermal(
            stars.z, v_obs, [POTENTIAL], RANGE, noise_variance=noise_var
        )
        fit_u = fit_isothermal(stars.z, v_obs, [POTENTIAL], RANGE)
        wide_c = jeans_strength(
            stars.z, v_obs, POTENTIAL, 700, 500, noise_variance=noise_var
        )
        wide_u = jeans_strength(stars.z, v_obs, POTENTIAL, 700, 500)

        corrected_fit.append((fit_c.strengths[0], fit_c.covariance[0, 0] ** 0.5))
        uncorrected_fit.append(fit_u.strengths[0])
        corrected_wide.append(wide_c)
        uncorrected_wide.append(wide_u[0])

    # Uncorrected estimates are biased upward by ~E[sigma_err^2] / sigma^2 (~19%).
    expected_inflation = (11.0**3 - 5.0**3) / (3 * (11.0 - 5.0)) / sigma_kms**2
    assert np.mean(uncorrected_fit) == pytest.approx(1.0 + expected_inflation, rel=0.05)
    assert np.mean(uncorrected_wide) == pytest.approx(
        1.0 + expected_inflation, rel=0.08
    )

    for rows in (np.array(corrected_fit), np.array(corrected_wide)):
        estimates, quoted = rows.T
        assert abs(estimates.mean() - 1.0) < 4 * estimates.std(ddof=1) / np.sqrt(
            n_repeats
        )
        assert estimates.std(ddof=1) == pytest.approx(quoted.mean(), rel=0.12)


def test_flexible_estimates_recover_steady_potentials():
    """Isothermal and mixed populations. Limits allow for the shape of each model."""
    for sigmas in ([19.0], [37.0], [16.0, 40.0]):
        # A coarse height step biases the slopes of high-order polynomials.
        z, v, f = smooth(*sigmas, step=2.5, n_v=151)
        kept = f > 1e-9 * f.max()
        z, v, f = z[kept], v[kept], f[kept] / f.max()
        assert fit_mixture(z, v, POTENTIAL, RANGE, f)[0] == pytest.approx(1, abs=5e-3)
        smoothed, _ = jeans_smooth(z, v, POTENTIAL, RANGE, (7, 6), f)
        assert smoothed == pytest.approx(1, abs=5e-3)
    # The false version: one dispersion cannot describe the last population.
    assert abs(fit_isothermal(z, v, [POTENTIAL], RANGE, f).strengths[0] - 1) > 0.02


def test_flexible_estimates_scale_with_the_potential():
    # Twice the assumed pull must give half the strength.
    stars = draw_isothermal(8000, 25.0, POTENTIAL, np.random.default_rng(5))
    double = DiscHaloPotential(2 * POTENTIAL.surface_density, 250.0, 0.0168)
    for estimate in (
        lambda p: fit_mixture(stars.z, stars.v, p, RANGE),
        lambda p: jeans_smooth(stars.z, stars.v, p, RANGE, (2, 1)),
    ):
        one, two = np.array(estimate(POTENTIAL)), np.array(estimate(double))
        # The mixture's strength is found to about 1e-6, and its error from a step.
        assert two[0] == pytest.approx(one[0] / 2, rel=1e-5)
        assert two[1] == pytest.approx(one[1] / 2, rel=0.02)


def test_flexible_error_bars_match_the_scatter_with_and_without_noise():
    rng = np.random.default_rng(6)
    n_repeats, results = 200, []
    for _ in range(n_repeats):
        stars = draw_isothermal(3000, 25.0, POTENTIAL, rng)
        sigma_err = rng.uniform(5.0, 11.0, stars.z.size) * KMS_TO_PC_PER_MYR
        v = stars.v + rng.normal(0.0, sigma_err)
        results.append(
            [
                fit_mixture(stars.z, v, POTENTIAL, RANGE, noise_variance=sigma_err**2),
                jeans_smooth(
                    stars.z, v, POTENTIAL, RANGE, (2, 1), noise_variance=sigma_err**2
                ),
            ]
        )
    # The polynomials are not exact for this population, so allow for their bias.
    z, v, f = smooth(25.0)
    expected = [1.0, jeans_smooth(z, v, POTENTIAL, RANGE, (2, 1), f)[0]]
    for (estimates, quoted), truth in zip(
        np.array(results).transpose(1, 2, 0), expected, strict=True
    ):
        # The scatter of 200 repeats is known to about 5%.
        assert estimates.std(ddof=1) == pytest.approx(quoted.mean(), rel=0.2)
        offset = 4 * estimates.std() / np.sqrt(n_repeats) + 5e-3
        assert abs(estimates.mean() - truth) < offset


def test_stars_are_sorted_by_surface_gravity():
    everything = Counter({(34, 2, 1, 12): 9, (35, 2, 1, 13): 4, (41, 2, 1, 5): 2})
    clump = Counter({(25, 2, 1, 12): 3})
    assert by_kind(everything, clump) == {
        (0, 2, 1, 0): 3,
        (1, 2, 1, 0): 6,
        (2, 2, 1, 1): 4,
        (3, 2, 1, 0): 2,
    }
    with pytest.raises(ValueError, match="more red clump"):
        by_kind(Counter({(34, 2, 1, 12): 1}), clump)


def test_tracer_summary_counts_both_sides_and_respects_limits():
    def row(kind, height, distance, bright, stars):
        return {
            "kind": kind,
            "height_from_pc": height,
            "planar_distance_from_pc": distance,
            "g_rvs_from": bright,
            "stars": stars,
        }

    rows = [
        row("clump", 200, 500, 0, 100),  # 200 to 300 pc north
        row("clump", -300, 500, 0, 10),  # 200 to 300 pc south
        row("clump", -200, 500, 0, 7),  # 100 to 200 pc south, so left out
        row("giant", 200, 2000, 13, 1000),
        row("clump", 200, 0, 0, 5),  # too near
    ]
    found = {
        (r["stars_used"], r["planar_distance_to_pc"], r["g_rvs_limit"]): r
        for r in summary(rows, {200: 0.1})
    }
    near = found["red_clump", 2000.0, 13]
    assert near["stars_in_slice"] == 110
    assert near["high_alpha_in_slice"] == 11
    assert near["high_alpha_outside"] == 55
    assert found["giants", 3000.0, 13]["stars_in_slice"] == 110
    assert found["giants", 3000.0, 14]["stars_in_slice"] == 1110


@pytest.mark.parametrize("cold", [(16,), (16, 19), (12, 25)])
@pytest.mark.parametrize("hot", [40, 70])
@pytest.mark.parametrize("trace", [1e-5, 1e-7, 1e-9])
def test_mixture_shares_are_the_best_with_a_trace_of_fast_stars(cold, hot, trace):
    """At the best shares, no part can gain, and each part in use has no slope.

    A trace of stars far from the rest once stopped the steps from settling, or made
    them end at the wrong shares without an error.
    """
    v = np.linspace(-240, 240, 601)
    parts = np.array(MIXTURE_SIGMAS_KMS)
    stars = trace * np.exp(-(v**2) / (2 * hot**2)) / hot
    stars += sum(np.exp(-(v**2) / (2 * c**2)) / c for c in cold)
    kept = stars > 1e-13 * stars.max()
    share = stars[kept] / stars[kept].sum()
    density = np.exp(-(v[kept, None] ** 2) / (2 * parts**2)) / parts
    density /= density.max(axis=1, keepdims=True)
    x = _mixture_shares(density, share, np.full(parts.size, 1 / parts.size))
    slope = 1 - (share / (density @ x)) @ density
    assert x.min() >= 0
    assert slope.min() > -1e-6
    assert abs(slope @ x) < 1e-6
