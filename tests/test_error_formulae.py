"""Compare each estimator's error with the formula for it.

The formulae use the change between snapshots, and not the true acceleration. The
derivations and the tolerance are in docs/methods/error-formulae.md. The tolerance
was fixed before the first run. Never loosen it here.
"""

from dataclasses import replace

import numpy as np
import pytest

from dualgrav.disturbances import breathing_kick, uniform_kick
from dualgrav.estimators import ESTIMATORS, acceleration_error
from dualgrav.metrics import TIME_WINDOWS, windowed_rms
from dualgrav.populations import COLD_SIGMA_KMS, HOT_SIGMA_KMS
from dualgrav.potentials import DiscHaloPotential
from dualgrav.selfgravity import (
    SELF_GRAVITY_GRID,
    SelfGravitatingDisc,
    simulate_self_gravitating,
)
from dualgrav.simulation import Grid, Snapshots, simulate
from dualgrav.units import KMS_TO_PC_PER_MYR

TOLERANCE = 0.002  # km/s/Myr
T_OUTPUT = 1.0  # Myr
HEIGHTS = (400.0, 800.0)
SIGMAS = (COLD_SIGMA_KMS, HOT_SIGMA_KMS)
KICKS = {"uniform": uniform_kick(), "breathing": breathing_kick()}


def time_derivative(values, step):
    """Return the five-point derivative, without the two times at each end."""
    near = values[3:-1] - values[1:-3]
    far = values[4:] - values[:-4]
    return (8 * near - far) / (12 * step)


def mean_velocity(snapshots):
    """Return the number density ν and mean velocity u, by (time, height, offset)."""
    number = snapshots.f.sum(axis=-1)
    return number, (snapshots.f * snapshots.velocities).sum(axis=-1) / number


def predict_least_squares(snapshots, step):
    """Return Σ (∂f/∂t)(∂f/∂v)/f ÷ Σ (∂f/∂v)²/f."""
    centre = snapshots.f[:, :, 1]
    df_dt = time_derivative(centre, step)
    centre = centre[2:-2]
    df_dv = np.gradient(centre, snapshots.velocities, axis=-1)
    # The estimator limits its weight in the same way.
    weight = 1 / np.maximum(centre, 1e-12 * centre.max(axis=-1, keepdims=True))
    return (weight * df_dt * df_dv).sum(axis=-1) / (weight * df_dv**2).sum(axis=-1)


def predict_jeans_central(snapshots, step):
    """Return -∂u/∂t - u ∂u/∂z."""
    _, u = mean_velocity(snapshots)
    du_dz = (u[2:-2, :, 2] - u[2:-2, :, 0]) / (2 * snapshots.dz)
    return -time_derivative(u[..., 1], step) - u[2:-2, :, 1] * du_dz


def predict_jeans_raw(snapshots, step):
    """Return -∂u/∂t - u ∂(ln ν)/∂t."""
    number, u = (values[..., 1] for values in mean_velocity(snapshots))
    dlog_dt = time_derivative(np.log(number), step)
    return -time_derivative(u, step) - u[2:-2] * dlog_dt


FORMULAE = {
    "least_squares": predict_least_squares,
    "jeans_central": predict_jeans_central,
    "jeans_raw": predict_jeans_raw,
}


def predicted_error(snapshots, estimator):
    """Return the formula's error in km/s/Myr, without two times at each end."""
    step = snapshots.times[1] - snapshots.times[0]
    return FORMULAE[estimator](snapshots, step) / KMS_TO_PC_PER_MYR


def test_every_estimator_has_a_formula():
    assert set(FORMULAE) == set(ESTIMATORS)


def test_time_derivative_is_exact_for_a_quartic():
    times = np.arange(9) * 0.5
    expected = 4 * times**3 - 2 * times
    assert time_derivative(times**4 - times**2, 0.5) == pytest.approx(expected[2:-2])


@pytest.mark.parametrize("estimator", ESTIMATORS)
def test_formulae_for_a_moving_gaussian(estimator):
    """A rigid Gaussian has u = V(t), so ∂u/∂z = 0 and ∂(ln ν)/∂t is known."""
    amplitude, frequency, width, sigma = 30.0, 0.08, 200.0, 12.0
    times = np.arange(101) * 0.5
    heights = np.array([100.0, 300.0])
    velocities, dz = np.linspace(-150, 150, 1501), 2.0
    midplane = amplitude * np.sin(frequency * times)[:, None]
    speed = amplitude * frequency * np.cos(frequency * times)[:, None]
    z = heights[:, None] + dz * np.array([-1.0, 0.0, 1.0])
    x = (z - midplane[..., None])[..., None] / width
    y = (velocities - speed[..., None, None]) / sigma
    f = np.exp(-(x**2 + y**2) / 2)

    expected = np.broadcast_to(frequency**2 * midplane, (len(times), 2))
    if estimator == "jeans_raw":
        expected = expected - speed**2 * (heights - midplane) / width**2
    snapshots = Snapshots(f, times, heights, velocities, dz)
    np.testing.assert_allclose(
        predicted_error(snapshots, estimator),
        expected[2:-2] / KMS_TO_PC_PER_MYR,
        atol=1e-5,
    )


def run_fixed(kick):
    """Return snapshots by dispersion, and the true acceleration."""
    potential, grid = DiscHaloPotential(), Grid(t_output=T_OUTPUT)
    snapshots = {
        sigma: simulate(sigma, kick, potential, HEIGHTS, grid) for sigma in SIGMAS
    }
    truth = potential.acceleration(HEIGHTS)
    return snapshots, np.broadcast_to(truth, (len(snapshots[SIGMAS[0]].times), 2))


def run_self_gravity(kick):
    """Return the same with self-gravity, up to the last converged time."""
    grid = replace(SELF_GRAVITY_GRID, t_output=T_OUTPUT, t_max=300.0)
    run = simulate_self_gravitating(SelfGravitatingDisc(), kick, HEIGHTS, grid)
    return run.snapshots, run.true_acceleration


MODELS = {"fixed": run_fixed, "self_gravity": run_self_gravity}


@pytest.fixture(scope="module", params=KICKS)
def kick(request):
    """Return each kick in turn."""
    return KICKS[request.param]


@pytest.fixture(scope="module", params=MODELS)
def run(request, kick):
    """Return snapshots by dispersion, and the true acceleration, for each model."""
    return MODELS[request.param](kick)


@pytest.mark.parametrize("estimator", ESTIMATORS)
@pytest.mark.parametrize("sigma", SIGMAS)
def test_measured_error_matches_formula(run, sigma, estimator):
    snapshots, truth = run[0][sigma], run[1]
    measured = acceleration_error(snapshots, truth, estimator)[2:-2]
    mismatch = measured - predicted_error(snapshots, estimator)
    times = snapshots.times[2:-2]
    for window in TIME_WINDOWS:
        if window[0] < times[-1]:
            assert windowed_rms(mismatch, times, window).max() < TOLERANCE


def test_formulae_can_be_told_apart(run):
    """The tolerance is tight enough to reject the other Jeans formula."""
    snapshots, truth = run[0][COLD_SIGMA_KMS], run[1]
    measured = acceleration_error(snapshots, truth, "jeans_central")[2:-2]
    mismatch = measured - predicted_error(snapshots, "jeans_raw")
    times = snapshots.times[2:-2]
    assert windowed_rms(mismatch, times, (100, 300)).min() > 5 * TOLERANCE


@pytest.mark.parametrize("kick", ["breathing"], indirect=True)
@pytest.mark.parametrize("sigma", SIGMAS)
def test_short_form_for_least_squares_fails_after_a_breathing_kick(run, sigma):
    """The error is -∂u/∂t only for Gaussian velocities, which a kick distorts.

    The general formula passes in the same runs. This records that the short form
    is not a substitute for it. The factor of five was chosen after seeing results.
    """
    snapshots, truth = run[0][sigma], run[1]
    measured = acceleration_error(snapshots, truth, "least_squares")[2:-2]
    _, u = mean_velocity(snapshots)
    short_form = -time_derivative(u[..., 1], T_OUTPUT) / KMS_TO_PC_PER_MYR
    times = snapshots.times[2:-2]
    mismatch = windowed_rms(measured - short_form, times, (100, 300))
    assert mismatch.min() > 5 * TOLERANCE
