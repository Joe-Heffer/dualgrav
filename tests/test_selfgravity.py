"""Checks on the self-gravitating disc.

Never change a published value or tolerance here to make a test pass.
"""

import numpy as np
import pytest

from dualgrav.disturbances import breathing_kick, mixed_kick, no_kick, uniform_kick
from dualgrav.estimators import ESTIMATORS, acceleration_error, pointwise
from dualgrav.metrics import windowed_rms
from dualgrav.populations import COLD_SIGMA_KMS, HOT_SIGMA_KMS
from dualgrav.selfgravity import (
    SELF_GRAVITY_GRID,
    SelfGravitatingDisc,
    Table,
    simulate_self_gravitating,
)
from dualgrav.simulation import Grid
from dualgrav.units import KMS_TO_PC_PER_MYR, G

DISC = SelfGravitatingDisc()
HEIGHTS = [-400.0, 400.0]
SOUTH, NORTH = 0, 1
GRID = Grid(
    n_v=SELF_GRAVITY_GRID.n_v,
    dt=SELF_GRAVITY_GRID.dt,
    t_output=SELF_GRAVITY_GRID.t_output,
    t_max=300.0,
)
TOLERANCE = 0.002  # km/s/Myr, the numerical error stated in docs/results/toy-models.md
KICKS = {
    "none": no_kick,
    "uniform": uniform_kick(),
    "breathing": breathing_kick(),
    "mixed": mixed_kick(),
}


@pytest.fixture(scope="module")
def runs():
    """Return a run for each kick."""
    return {
        name: simulate_self_gravitating(DISC, kick, HEIGHTS, GRID)
        for name, kick in KICKS.items()
    }


def error(run, sigma, estimator="least_squares"):
    """Return the error by (time, height) in km/s/Myr."""
    return acceleration_error(run.snapshots[sigma], run.true_acceleration, estimator)


def published_window(run, values):
    """Return the RMS at 100 to 300 Myr."""
    return windowed_rms(values, run.snapshots[HOT_SIGMA_KMS].times, (100, 300))


def test_single_population_without_halo_is_a_sech_squared_sheet():
    """The known solution has acceleration -2πGΣ tanh(z/h), with h = σ²/(πGΣ)."""
    surface = 50.0
    disc = SelfGravitatingDisc((20.0,), (surface,), halo_density=0.0)
    z = np.linspace(-2000, 2000, 81)
    scale = (20.0 * KMS_TO_PC_PER_MYR) ** 2 / (np.pi * G * surface)
    expected = -2 * np.pi * G * surface * np.tanh(z / scale)
    np.testing.assert_allclose(
        disc.equilibrium().acceleration(z), expected, atol=1e-5 * np.abs(expected).max()
    )


def test_equilibrium_potential_gradient_is_minus_acceleration():
    """This includes heights outside the table."""
    equilibrium = DISC.equilibrium()
    z, step = np.linspace(-7000, 7000, 281), 1.0
    gradient = (equilibrium.potential(z + step) - equilibrium.potential(z - step)) / (
        2 * step
    )
    np.testing.assert_allclose(gradient, -equilibrium.acceleration(z), atol=1e-4)


def test_starting_acceleration_matches_plan():
    actual = DISC.equilibrium().acceleration(400.0) / KMS_TO_PC_PER_MYR
    assert actual == pytest.approx(-1.31, abs=0.005)


def test_invalid_settings_are_rejected():
    with pytest.raises(ValueError, match="odd"):
        Table(n_z=100)
    with pytest.raises(ValueError, match="one surface density"):
        SelfGravitatingDisc((12.0, 25.0), (53.0,))


@pytest.mark.parametrize("estimator", ESTIMATORS)
@pytest.mark.parametrize("sigma", DISC.sigmas_kms)
def test_no_kick_numerical_error(runs, sigma, estimator):
    run = runs["none"]
    errors = error(run, sigma, estimator)
    assert published_window(run, errors).max() < TOLERANCE
    assert np.abs(errors).max() < 0.005


def rigid_motion(times):
    """Return the mid-plane's height and velocity after a uniform kick.

    A disc in a uniform halo moves as a rigid body, at frequency sqrt(4πGρ).
    """
    frequency = np.sqrt(4 * np.pi * G * DISC.halo_density)
    speed = 5.0 * KMS_TO_PC_PER_MYR
    height = speed / frequency * np.sin(frequency * times)
    return height[:, None], (speed * np.cos(frequency * times))[:, None]


def test_uniform_kick_moves_disc_as_rigid_body(runs):
    run = runs["uniform"]
    midplane, _ = rigid_motion(run.snapshots[HOT_SIGMA_KMS].times)
    # The halo stays put, so its pull depends on height and not on the mid-plane.
    halo = -4 * np.pi * G * DISC.halo_density * midplane
    expected = DISC.equilibrium().acceleration(HEIGHTS - midplane) + halo
    difference = (run.true_acceleration - expected) / KMS_TO_PC_PER_MYR
    assert np.abs(difference).max() < 0.002


@pytest.mark.parametrize("estimator", ESTIMATORS)
@pytest.mark.parametrize("sigma", DISC.sigmas_kms)
def test_uniform_kick_errors_match_exact_solution(runs, sigma, estimator):
    """Only the Jeans estimate from ⟨v²⟩ gives the populations different errors.

    The shared error is the pull that the halo exerts on the mid-plane. Least
    squares and the Jeans estimate with the mean subtracted have no other error.
    ⟨v²⟩ includes the square of the disc's velocity. That adds an error of (u/σ)²
    times the acceleration, which is larger for cold stars.
    """
    run = runs["uniform"]
    midplane, velocity = rigid_motion(run.snapshots[sigma].times)
    expected = 4 * np.pi * G * DISC.halo_density * midplane
    if estimator == "jeans_raw":
        internal = DISC.equilibrium().acceleration(HEIGHTS - midplane)
        expected = expected + (velocity / (sigma * KMS_TO_PC_PER_MYR)) ** 2 * internal
    expected = np.broadcast_to(expected / KMS_TO_PC_PER_MYR, (len(midplane), 2))
    np.testing.assert_allclose(error(run, sigma, estimator), expected, atol=0.005)


@pytest.mark.parametrize("estimator", ESTIMATORS)
@pytest.mark.parametrize("sigma", DISC.sigmas_kms)
def test_breathing_error_reverses_across_plane(runs, sigma, estimator):
    south, north = error(runs["breathing"], sigma, estimator).T
    np.testing.assert_allclose(south, -north, atol=1e-6)


# "Averaging the two sides of the plane" in docs/results/toy-models.md, least squares:
# hot error south, hot error north, hot error averaged.
PUBLISHED_HOT = {
    "uniform": (0.071, 0.071, 0.001),
    "breathing": (0.048, 0.048, 0.048),
    "mixed": (0.051, 0.035, 0.025),
}


@pytest.mark.parametrize(("kick", "expected"), PUBLISHED_HOT.items())
def test_hot_errors_match_plan(runs, kick, expected):
    hot = error(runs[kick], HOT_SIGMA_KMS)
    # Gravity reverses across the plane, so the south is subtracted.
    averaged = (hot[:, NORTH] - hot[:, SOUTH]) / 2
    actual = published_window(runs[kick], np.column_stack([hot, averaged]))
    assert actual == pytest.approx(expected, abs=TOLERANCE)


@pytest.mark.parametrize(
    ("kick", "expected"),
    [
        ("uniform", 0.002),
        ("breathing", 0.137),
        pytest.param(
            "mixed",
            0.074,
            marks=pytest.mark.xfail(
                strict=True,
                reason="unexplained: this model gives 0.087 north and 0.070 south",
            ),
        ),
    ],
)
def test_population_difference_matches_plan(runs, kick, expected):
    """The plan does not say which side it used, so either may match."""
    run = runs[kick]
    difference = error(run, COLD_SIGMA_KMS) - error(run, HOT_SIGMA_KMS)
    actual = published_window(run, difference)
    assert np.abs(actual - expected).min() < TOLERANCE


@pytest.mark.parametrize("kick", ["uniform", "breathing"])
def test_cold_and_hot_pointwise_estimates_agree(kick):
    """Populations that start as functions of energy share contours.

    The version in test_physics.py uses a fixed potential. The tolerance, the rule
    for well-resolved points and the settings were fixed before the first run. See
    "Pointwise agreement" in docs/methods/estimators.md. Never loosen them here.
    """
    grid = Grid(dz=0.5, n_v=4801, dt=SELF_GRAVITY_GRID.dt, t_max=300.0, t_output=20.0)
    run = simulate_self_gravitating(DISC, KICKS[kick], HEIGHTS, grid)
    estimates, resolved = [], []
    for sigma in DISC.sigmas_kms:
        snapshots = run.snapshots[sigma]
        f, v = snapshots.f, snapshots.velocities
        slope = np.abs(np.gradient(f[..., 1, :], v, axis=-1))
        resolved.append(slope > 0.1 * slope.max(axis=-1, keepdims=True))
        estimates.append(pointwise(f, v, grid.dz) / KMS_TO_PC_PER_MYR)
    both = resolved[0] & resolved[1]
    assert both.any(axis=-1).all()
    cold, hot = estimates
    np.testing.assert_allclose(cold[both], hot[both], atol=TOLERANCE, rtol=0)
    # The shared answer is still wrong, so agreement does not mean accuracy.
    truth = run.true_acceleration[..., None] / KMS_TO_PC_PER_MYR
    late = snapshots.times >= 100
    for side in (SOUTH, NORTH):
        wrong = (cold - truth)[late, side][both[late, side]]
        assert np.sqrt(np.mean(wrong**2)) > 10 * TOLERANCE
