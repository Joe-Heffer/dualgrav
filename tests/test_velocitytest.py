"""The velocity test must be zero in a steady state, and right elsewhere."""

import numpy as np
import pytest

from dualgrav.disturbances import breathing_kick
from dualgrav.estimators import jeans_central, jeans_from_stars, window_average
from dualgrav.mock import make_mock
from dualgrav.populations import isothermal
from dualgrav.potentials import DiscHaloPotential
from dualgrav.simulation import Grid, simulate
from dualgrav.units import KMS_TO_PC_PER_MYR
from dualgrav.velocitytest import expected_velocity_test, velocity_test

POTENTIAL = DiscHaloPotential()
HEIGHTS = np.linspace(200, 600, 21)
VELOCITIES = np.linspace(-240, 240, 601)
LIMIT = 0.002 * KMS_TO_PC_PER_MYR


@pytest.mark.parametrize("sigma", [12.0, 25.0])
def test_signal_is_zero_in_a_steady_state(sigma):
    f = isothermal(HEIGHTS[:, None], VELOCITIES, sigma, POTENTIAL)
    result = expected_velocity_test(f, HEIGHTS, VELOCITIES, 1)
    assert abs(result.signal) < LIMIT
    assert result.slow == pytest.approx(result.jeans, abs=LIMIT)


def test_signal_matches_a_known_dependence_on_velocity():
    """Build a density whose pointwise estimate is -(s²/L)(1 + εv²/s²) at x = 0.

    f = exp(-v²/2s² - (z/L)(1 + εv²/s²)). The slow and fast parts then average v²/s²
    to 3/2 and (3 - 3w/2)/(1 - w), where w = 1/2√2 is the slow part's share. This is
    exact for a small ε and a narrow window.
    """
    s, length, epsilon = 20.0, 300.0, 1e-3
    heights = np.linspace(-5, 5, 21)
    f = np.exp(
        -(VELOCITIES**2) / (2 * s**2)
        - heights[:, None] / length * (1 + epsilon * VELOCITIES**2 / s**2)
    )
    result = expected_velocity_test(f, heights, VELOCITIES, 1)
    share = 1 / (2 * np.sqrt(2))
    gap = 1.5 - (3 - 1.5 * share) / (1 - share)
    assert result.signal == pytest.approx(-(s**2) / length * epsilon * gap, rel=0.01)
    assert result.jeans == pytest.approx(-(s**2) / length, rel=0.01)
    assert result.jeans == pytest.approx(
        share * result.slow + (1 - share) * result.fast, rel=1e-4
    )


def test_all_velocities_give_the_jeans_estimate_from_stars():
    rng = np.random.default_rng(2)
    stars = make_mock(50_000, 25.0, breathing_kick(), POTENTIAL, 100.0, rng)
    result = velocity_test(stars.z, stars.v, 400.0, 200.0)
    estimate, error = jeans_from_stars(stars.z, stars.v, 400.0, 200.0)
    assert result.jeans == pytest.approx(estimate, rel=1e-10)
    assert result.jeans_error == pytest.approx(error, rel=1e-10)


def test_a_constant_velocity_does_not_change_the_result():
    stars = make_mock(
        20_000, 25.0, breathing_kick(), POTENTIAL, 100.0, np.random.default_rng(3)
    )
    before = velocity_test(stars.z, stars.v, 400.0, 200.0)
    after = velocity_test(stars.z, stars.v + 7.0, 400.0, 200.0)
    assert after.signal == pytest.approx(before.signal, rel=1e-8)


def test_random_stars_agree_with_the_noise_free_result_after_a_kick():
    """The mean and scatter of random samples match the smooth calculation.

    The limits are four standard errors of the mean and of the scatter.
    """
    time, repeats = 150.0, 200
    grid = Grid(n_v=1201, dt=0.5, t_max=time, t_output=time)
    snapshots = simulate(25.0, breathing_kick(), POTENTIAL, HEIGHTS, grid)
    rng = np.random.default_rng(4)
    results = []
    for _ in range(repeats):
        stars = make_mock(20_000, 25.0, breathing_kick(), POTENTIAL, time, rng, 0.5)
        results.append(velocity_test(stars.z, stars.v, 400.0, 200.0))
    signals = np.array([result.signal for result in results])
    n_inside = np.count_nonzero(np.abs(stars.z - 400) < 200)
    expected = expected_velocity_test(
        snapshots.f[-1, :, 1], HEIGHTS, snapshots.velocities, n_inside
    )
    scatter = signals.std(ddof=1)
    assert abs(expected.signal) > 5 * scatter / np.sqrt(repeats)
    assert abs(signals.mean() - expected.signal) < 4 * scatter / np.sqrt(repeats)
    assert expected.signal_error == pytest.approx(scatter, rel=4 / np.sqrt(2 * repeats))


def test_window_agrees_with_the_average_of_jeans_central():
    """The line fitted to the mean velocity leaves only its curvature behind."""
    grid = Grid(n_v=1201, dt=0.5, t_max=100.0, t_output=100.0)
    snapshots = simulate(25.0, breathing_kick(), POTENTIAL, HEIGHTS, grid)
    local = jeans_central(snapshots.f, snapshots.velocities, snapshots.dz)
    average = window_average(local, snapshots, 400.0, 200.0)[-1]
    result = expected_velocity_test(
        snapshots.f[-1, :, 1], HEIGHTS, snapshots.velocities, 1
    )
    assert result.jeans == pytest.approx(average, abs=2.5 * LIMIT)


def test_rejects_too_little_data():
    with pytest.raises(ValueError, match="half_width must be positive"):
        velocity_test(np.array([1.0, 2.0, 3.0]), np.arange(3.0), 0.0, 0.0)
    with pytest.raises(ValueError, match="fewer than three stars"):
        velocity_test(np.array([1.0, 2.0]), np.zeros(2), 0.0, 10.0)
    with pytest.raises(ValueError, match="dispersion is zero"):
        velocity_test(np.array([1.0, 2.0, 3.0]), np.zeros(3), 2.0, 10.0)
    f = np.ones((4, 5))
    with pytest.raises(ValueError, match="odd number"):
        expected_velocity_test(f, np.arange(4.0), np.arange(5.0), 1)
    with pytest.raises(ValueError, match="evenly spaced"):
        expected_velocity_test(f[:3], np.array([0.0, 1, 3]), np.arange(5.0), 1)
    with pytest.raises(ValueError, match="evenly spaced"):
        expected_velocity_test(f[:3], np.array([3.0, 2.0, 1.0]), np.arange(5.0), 1)
    with pytest.raises(ValueError, match="evenly spaced"):
        expected_velocity_test(f[:3], np.array([2.0, 2.0, 2.0]), np.arange(5.0), 1)
    with pytest.raises(ValueError, match="density must have shape"):
        expected_velocity_test(f[:3, :4], np.arange(3.0), np.arange(5.0), 1)
    with pytest.raises(ValueError, match="n_stars must be at least 1"):
        expected_velocity_test(f[:3], np.arange(3.0), np.arange(5.0), 0)


def test_constant_height_stars_do_not_fail():
    result = velocity_test(
        np.full(5, 400.0), np.array([-2.0, -1.0, 0.0, 1.0, 2.0]), 400.0, 10.0
    )
    assert result.slow == 0.0
    assert result.fast == 0.0
    assert result.jeans == 0.0


def test_reflection_and_dimensional_scaling():
    stars = make_mock(
        10_000, 25.0, breathing_kick(), POTENTIAL, 120.0, np.random.default_rng(6)
    )
    base = velocity_test(stars.z, stars.v, 400.0, 200.0)
    reflected = velocity_test(-stars.z, -stars.v, -400.0, 200.0)
    assert reflected.slow == pytest.approx(-base.slow, rel=1e-12)
    assert reflected.fast == pytest.approx(-base.fast, rel=1e-12)
    assert reflected.jeans == pytest.approx(-base.jeans, rel=1e-12)
    assert reflected.signal == pytest.approx(-base.signal, rel=1e-12)
    assert reflected.signal_error == pytest.approx(base.signal_error, rel=1e-12)
    assert reflected.jeans_error == pytest.approx(base.jeans_error, rel=1e-12)

    s_z, s_v = 2.0**3, 2.0**-2
    scale = s_v**2 / s_z
    scaled = velocity_test(stars.z * s_z, stars.v * s_v, 400.0 * s_z, 200.0 * s_z)
    assert scaled.slow == pytest.approx(base.slow * scale, rel=1e-12)
    assert scaled.fast == pytest.approx(base.fast * scale, rel=1e-12)
    assert scaled.jeans == pytest.approx(base.jeans * scale, rel=1e-12)
    assert scaled.signal == pytest.approx(base.signal * scale, rel=1e-12)
    assert scaled.signal_error == pytest.approx(base.signal_error * scale, rel=1e-12)
    assert scaled.jeans_error == pytest.approx(base.jeans_error * scale, rel=1e-12)
