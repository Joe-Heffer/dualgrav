"""Checks that mock stars follow the noise-free model."""

import numpy as np
import pytest

from dualgrav.disturbances import breathing_kick, no_kick, uniform_kick
from dualgrav.estimators import (
    isothermal_window_truth,
    jeans_central,
    jeans_from_stars,
    jeans_raw,
    window_average,
)
from dualgrav.kinematics import vertical_velocity, vertical_velocity_variance
from dualgrav.mock import MeasurementErrors, draw_isothermal, make_mock, observe
from dualgrav.populations import COLD_SIGMA_KMS, HOT_SIGMA_KMS
from dualgrav.potentials import DiscHaloPotential
from dualgrav.sample import (
    MAX_PARALLAX_ERROR_FRACTION,
    PLANAR_DISTANCE_RANGE_PC,
    galactic_position,
)
from dualgrav.simulation import Grid, simulate
from dualgrav.units import KMS_TO_PC_PER_MYR, G

POTENTIAL = DiscHaloPotential()
SIGMAS = [COLD_SIGMA_KMS, HOT_SIGMA_KMS]
HALF_WIDTH = 100.0


def test_heights_in_uniform_halo_are_normal():
    """With no disc, the number density is a Gaussian of width σ/sqrt(4πGρ)."""
    halo = DiscHaloPotential(surface_density=0.0, halo_density=0.1)
    n = 200_000
    stars = draw_isothermal(n, 20.0, halo, np.random.default_rng(1))
    sigma = 20.0 * KMS_TO_PC_PER_MYR
    for values, width in [
        (stars.z, sigma / np.sqrt(4 * np.pi * G * 0.1)),
        (stars.v, sigma),
    ]:
        assert abs(values.mean()) < 4 * width / np.sqrt(n)
        assert abs(values.std() / width - 1) < 4 / np.sqrt(2 * n)
        # A normal distribution has 68.27% of its values within one width.
        within = np.mean(np.abs(values) < width)
        assert abs(within - 0.6827) < 4 * np.sqrt(0.6827 * 0.3173 / n)
    assert abs(np.corrcoef(stars.z, stars.v)[0, 1]) < 4 / np.sqrt(n)


def test_unconfined_stars_are_rejected():
    empty = DiscHaloPotential(surface_density=0.0, halo_density=0.0)
    with pytest.raises(ValueError, match="does not confine"):
        draw_isothermal(10, 20.0, empty, np.random.default_rng(1))


def test_seed_repeats_the_mock():
    first, again, other = (
        make_mock(
            100, 12.0, uniform_kick(), POTENTIAL, 5.0, np.random.default_rng(seed)
        )
        for seed in (1, 1, 2)
    )
    np.testing.assert_array_equal(first.z, again.z)
    np.testing.assert_array_equal(first.v, again.v)
    assert not np.array_equal(first.z, other.z)


def test_time_must_be_a_multiple_of_the_step():
    with pytest.raises(ValueError, match="multiple"):
        make_mock(10, 12.0, no_kick, POTENTIAL, 0.3, np.random.default_rng(1))


@pytest.mark.parametrize("subtract_mean", [True, False])
def test_standard_error_matches_scatter_between_mocks(subtract_mean):
    """The quoted error is the scatter found by repeating the draw."""
    rng, n_repeats = np.random.default_rng(1), 400
    results = np.array(
        [
            jeans_from_stars(
                stars.z, stars.v, 400.0, HALF_WIDTH, subtract_mean=subtract_mean
            )
            for stars in (
                draw_isothermal(20_000, HOT_SIGMA_KMS, POTENTIAL, rng)
                for _ in range(n_repeats)
            )
        ]
    )
    scatter = results[:, 0].std(ddof=1)
    assert abs(scatter / results[:, 1].mean() - 1) < 4 / np.sqrt(2 * n_repeats)


def test_star_estimate_needs_stars():
    with pytest.raises(ValueError, match="fewer than three stars"):
        jeans_from_stars(np.zeros(5), np.ones(5), 400.0, HALF_WIDTH)


def test_subtracting_the_mean_removes_a_linear_flow():
    """A bulk motion or a flow proportional to height leaves the estimate alone."""
    stars = draw_isothermal(20_000, 12.0, POTENTIAL, np.random.default_rng(1))
    flow = 5.0 + 0.01 * stars.z
    still, moving = (
        jeans_from_stars(stars.z, v, 400.0, HALF_WIDTH)
        for v in (stars.v, stars.v + flow)
    )
    assert moving == pytest.approx(still, rel=1e-9)
    raw = jeans_from_stars(
        stars.z, stars.v + flow, 400.0, HALF_WIDTH, subtract_mean=False
    )
    assert abs(raw[0] - still[0]) > 0.1


def test_noise_variance_removes_velocity_errors():
    """Errors that grow with height bias the estimate until they are subtracted."""
    rng = np.random.default_rng(1)
    stars = draw_isothermal(2_000_000, 12.0, POTENTIAL, rng)
    sigma = 0.02 * np.abs(stars.z)
    noisy = stars.v + rng.normal(0.0, 1.0, sigma.size) * sigma
    clean, corrected, biased = (
        jeans_from_stars(stars.z, v, 400.0, HALF_WIDTH, noise_variance=variance)
        for v, variance in ((stars.v, None), (noisy, sigma**2), (noisy, None))
    )
    assert abs(corrected[0] - clean[0]) < 4 * corrected[1]
    assert abs(biased[0] - clean[0]) > 4 * biased[1]


@pytest.mark.parametrize("sigma", SIGMAS)
def test_isothermal_truth_matches_simulation(sigma):
    heights = np.linspace(300.0, 500.0, 201)
    snapshots = simulate(
        sigma, no_kick, POTENTIAL, heights, Grid(t_max=2.0, t_output=2.0)
    )
    expected = window_average(
        POTENTIAL.acceleration(heights), snapshots, 400.0, HALF_WIDTH
    )[-1]
    result = isothermal_window_truth(
        POTENTIAL, sigma * KMS_TO_PC_PER_MYR, 400.0, HALF_WIDTH
    )
    assert result == pytest.approx(expected, rel=1e-4)


@pytest.mark.parametrize(
    ("heights", "message"),
    [([350.0, 400.0, 450.0], "cover"), ([300.0, 400.0, 600.0], "evenly")],
)
def test_window_average_rejects_unsuitable_heights(heights, message):
    snapshots = simulate(12.0, no_kick, POTENTIAL, heights, Grid(t_max=2.0))
    with pytest.raises(ValueError, match=message):
        window_average(np.ones(3), snapshots, 400.0, HALF_WIDTH)


@pytest.mark.parametrize("estimator", [jeans_central, jeans_raw])
@pytest.mark.parametrize("sigma", SIGMAS)
@pytest.mark.parametrize(
    "kick",
    [no_kick, uniform_kick(), breathing_kick()],
    ids=["steady", "uniform", "breathing"],
)
def test_large_mock_agrees_with_noise_free_model(kick, sigma, estimator):
    """The mock matches each noise-free Jeans estimate, including its error.

    The limit is four standard errors, fixed before the first run.
    """
    height, time = 400.0, 50.0
    grid = Grid(t_max=time, t_output=time)
    heights = np.linspace(height - HALF_WIDTH, height + HALF_WIDTH, 41)
    snapshots = simulate(sigma, kick, POTENTIAL, heights, grid)
    noise_free = window_average(
        estimator(snapshots.f, snapshots.velocities, snapshots.dz),
        snapshots,
        height,
        HALF_WIDTH,
    )[-1]
    truth = window_average(
        POTENTIAL.acceleration(heights), snapshots, height, HALF_WIDTH
    )[-1]

    stars = make_mock(500_000, sigma, kick, POTENTIAL, time, np.random.default_rng(1))
    estimate, error = jeans_from_stars(
        stars.z,
        stars.v,
        height,
        HALF_WIDTH,
        subtract_mean=estimator is jeans_central,
    )
    assert abs(estimate - noise_free) < 4 * error
    if kick is no_kick:
        assert noise_free == pytest.approx(truth, abs=0.001)


def test_observe_fractional_parallax_error():
    """Fractional parallax errors scale with true parallax and add in quadrature."""
    rng = np.random.default_rng(7)
    stars = draw_isothermal(20_000, 19.0, POTENTIAL, rng)
    clean = observe(stars, 35.0, MeasurementErrors(), np.random.default_rng(8))
    noisy = observe(
        stars,
        35.0,
        MeasurementErrors(parallax=0.02, parallax_fraction=0.10),
        np.random.default_rng(8),
    )
    expected_sigma = np.hypot(0.02, 0.10 * clean["parallax"])
    np.testing.assert_allclose(noisy["parallax_error"], expected_sigma, rtol=1e-12)
    z_scores = (noisy["parallax"] - clean["parallax"]) / expected_sigma
    assert abs(z_scores.mean()) < 4 / np.sqrt(z_scores.size)
    assert abs(z_scores.std(ddof=1) - 1.0) < 4 / np.sqrt(2 * z_scores.size)


def test_parallax_cut_at_ten_percent_biases_steady_estimate():
    """Near the 10% parallax-error cut, 1/parallax biases a steady Jeans estimate."""
    rng = np.random.default_rng(9)
    stars = draw_isothermal(1_000_000, 19.0, POTENTIAL, rng)
    seen = observe(
        stars,
        35.0,
        MeasurementErrors(parallax_fraction=0.10),
        rng,
        (300.0, 3000.0),
    )
    good = (seen["parallax"] > 0) & (
        seen["parallax_error"] < MAX_PARALLAX_ERROR_FRACTION * seen["parallax"]
    )
    seen = {k: v[good] for k, v in seen.items()}
    distance, z = galactic_position(seen["parallax"], seen["l"], seen["b"])
    low, high = PLANAR_DISTANCE_RANGE_PC
    in_area = (distance > low) & (distance < high)
    v = vertical_velocity(
        seen["ra"][in_area],
        seen["dec"][in_area],
        seen["parallax"][in_area],
        seen["pmra"][in_area],
        seen["pmdec"][in_area],
        seen["radial_velocity"][in_area],
    )
    var = vertical_velocity_variance(
        seen["ra"][in_area],
        seen["dec"][in_area],
        seen["parallax"][in_area],
        seen["pmra"][in_area],
        seen["pmdec"][in_area],
        seen["parallax_error"][in_area],
        seen["pmra_error"][in_area],
        seen["pmdec_error"][in_area],
        seen["radial_velocity_error"][in_area],
    )
    estimate, error = jeans_from_stars(
        z[in_area],
        v * KMS_TO_PC_PER_MYR,
        400.0,
        200.0,
        noise_variance=var * KMS_TO_PC_PER_MYR**2,
    )
    truth = isothermal_window_truth(POTENTIAL, 19.0 * KMS_TO_PC_PER_MYR, 400.0, 200.0)
    # At +400 pc, true acceleration is negative; a low pull bias gives estimate > truth.
    assert estimate - truth > 4 * error
