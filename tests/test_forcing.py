"""Checks on continuing forces, against motions with known solutions.

In a uniform halo alone, every star is a harmonic oscillator. A force that is the
same everywhere, or proportional to height, then moves or stretches the whole
population without changing its Gaussian shape.
"""

import numpy as np
import pytest

from dualgrav.disturbances import breathing_kick, no_kick, spiral_forcing
from dualgrav.dynamics import trace_back_changing
from dualgrav.estimators import acceleration_error
from dualgrav.potentials import DiscHaloPotential
from dualgrav.selfgravity import SelfGravitatingDisc, Table, simulate_self_gravitating
from dualgrav.simulation import Grid, forcing_history, simulate
from dualgrav.units import KMS_TO_PC_PER_MYR, G

HALO = DiscHaloPotential(surface_density=0.0)
OMEGA = np.sqrt(4 * np.pi * G * HALO.halo_density)
HEIGHTS = [-400.0, 400.0]
SIGMA = 25.0
GRID = Grid(n_v=1201, dt=0.5, t_output=10.0, t_max=300.0)
TOLERANCE = 0.002  # km/s/Myr, the project's limit on numerical error
DRIVE = 2 * np.pi / 150.0  # frequency in 1/Myr
PUSH = 0.1 * KMS_TO_PC_PER_MYR  # pc/Myr²
STRETCH = 0.3 * OMEGA**2  # 1/Myr²


def push(z, t):
    """Push every star the same way."""
    return np.full_like(z, PUSH * np.sin(DRIVE * t))


def stretch(z, t):
    """Pull towards the plane in proportion to height."""
    return -STRETCH * z * np.sin(DRIVE * t)


def driven_midplane(times):
    """Return the position of a driven oscillator that starts at rest.

    This is the solution of x'' = -OMEGA² x + PUSH sin(DRIVE t).
    """
    size = PUSH / (OMEGA**2 - DRIVE**2)
    return size * (np.sin(DRIVE * times) - DRIVE / OMEGA * np.sin(OMEGA * times))


def width_acceleration(times):
    """Return b''/b, where b is the width of a stretched Gaussian, starting at 1.

    b'' = -(OMEGA² + STRETCH sin(DRIVE t)) b + OMEGA²/b³ is the Ermakov equation.
    It is solved here with fourth-order Runge–Kutta steps, separately from the
    package.
    """

    def slope(t, state):
        b, rate = state
        spring = OMEGA**2 + STRETCH * np.sin(DRIVE * t)
        return np.array([rate, -spring * b + OMEGA**2 / b**3])

    n_sub = 200
    state, result = np.array([1.0, 0.0]), []
    for i, t in enumerate(times):
        result.append(slope(t, state)[1] / state[0])
        if i + 1 < len(times):
            h = (times[i + 1] - t) / n_sub
            for s in t + h * np.arange(n_sub):
                k1 = slope(s, state)
                k2 = slope(s + h / 2, state + h / 2 * k1)
                k3 = slope(s + h / 2, state + h / 2 * k2)
                k4 = slope(s + h, state + h * k3)
                state = state + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    return np.array(result)


def run_in_halo(model, forcing):
    """Return a population in a halo with no disc, and its total acceleration."""
    if model == "fixed":
        snapshots = simulate(SIGMA, no_kick, HALO, HEIGHTS, GRID, forcing)
        extra = forcing_history(forcing, HEIGHTS, snapshots.times)
        return snapshots, HALO.acceleration(HEIGHTS) + extra
    disc = SelfGravitatingDisc((SIGMA,), (1e-9,), HALO.halo_density)
    # The stretch grows until stars pass the end of the default table.
    table = Table(12_000.0, 4801)
    run = simulate_self_gravitating(
        disc, no_kick, HEIGHTS, GRID, table, n_particles=1000, forcing=forcing
    )
    return run.snapshots[SIGMA], run.true_acceleration


@pytest.mark.parametrize("estimator", ["least_squares", "jeans_central"])
@pytest.mark.parametrize("model", ["fixed", "self_gravity"])
def test_uniform_push_error_is_the_midplane_acceleration(model, estimator):
    """The population moves rigidly, so the error is -x''."""
    snapshots, truth = run_in_halo(model, push)
    times = snapshots.times
    midplane = driven_midplane(times)
    expected = (OMEGA**2 * midplane - PUSH * np.sin(DRIVE * times)) / KMS_TO_PC_PER_MYR
    error = acceleration_error(snapshots, truth, estimator)
    assert np.abs(expected).max() > 20 * TOLERANCE
    np.testing.assert_allclose(error, expected[:, None] * [1, 1], atol=TOLERANCE)


@pytest.mark.parametrize("model", ["fixed", "self_gravity"])
def test_stretch_error_matches_ermakov_solution(model):
    """The mean velocity is u = (b'/b) z, so the Jeans error is -(b''/b) z."""
    snapshots, truth = run_in_halo(model, stretch)
    growth = width_acceleration(snapshots.times)
    expected = -growth[:, None] * HEIGHTS / KMS_TO_PC_PER_MYR
    error = acceleration_error(snapshots, truth, "jeans_central")
    assert np.abs(expected).max() > 20 * TOLERANCE
    np.testing.assert_allclose(error, expected, atol=TOLERANCE)


def test_push_moves_self_gravitating_disc_as_rigid_body():
    """The disc's own gravity moves with it, so only the halo pulls it back."""
    disc = SelfGravitatingDisc()
    run = simulate_self_gravitating(disc, no_kick, HEIGHTS, GRID, forcing=push)
    times = run.snapshots[SIGMA].times
    midplane = driven_midplane(times)[:, None]
    equilibrium = disc.equilibrium().acceleration(HEIGHTS - midplane)
    expected = equilibrium - OMEGA**2 * midplane + forcing_history(push, HEIGHTS, times)
    difference = (run.true_acceleration - expected) / KMS_TO_PC_PER_MYR
    assert np.abs(difference).max() < TOLERANCE


def test_forcing_of_zero_strength_changes_nothing():
    grid = Grid(n_v=201, dt=0.5, t_output=10.0, t_max=50.0)
    kick, zero = breathing_kick(), spiral_forcing(0.0, 100.0)
    potential = DiscHaloPotential()
    plain = simulate(SIGMA, kick, potential, HEIGHTS, grid)
    forced = simulate(SIGMA, kick, potential, HEIGHTS, grid, zero)
    np.testing.assert_allclose(forced.f, plain.f, atol=1e-10)
    disc = SelfGravitatingDisc()
    runs = [
        simulate_self_gravitating(
            disc, kick, HEIGHTS, grid, n_particles=10_000, forcing=forcing
        )
        for forcing in (None, zero)
    ]
    np.testing.assert_array_equal(runs[0].true_acceleration, runs[1].true_acceleration)


def test_changing_trace_undoes_forward_motion():
    """The known driven motion of one star leads back to where it began."""
    n_steps, dt = 3000, 0.05
    t = n_steps * dt
    size = PUSH / (OMEGA**2 - DRIVE**2)
    speed = size * DRIVE * (np.cos(DRIVE * t) - np.cos(OMEGA * t))
    z, v = trace_back_changing(
        driven_midplane(t),
        speed,
        lambda z, step: -(OMEGA**2) * z + push(z, step * dt),
        dt,
        n_steps,
    )
    assert [z, v] == pytest.approx([0, 0], abs=1e-3)


def test_spiral_forcing_shape_and_timing():
    """A tenth of the disc's pull is 0.135 km/s/Myr at 400 pc."""
    potential = DiscHaloPotential()
    disc_only = DiscHaloPotential(halo_density=0.0)
    far = 2 * np.pi * G * potential.surface_density / KMS_TO_PC_PER_MYR
    forcing = spiral_forcing(0.1 * far, period=100.0)
    z = np.array([-800.0, 0.0, 400.0])
    np.testing.assert_allclose(forcing(z, 0.0), 0, atol=1e-15)
    np.testing.assert_allclose(forcing(z, 25.0), 0.1 * disc_only.acceleration(z))
    np.testing.assert_allclose(forcing(z, 75.0), -forcing(z, 25.0))
    np.testing.assert_allclose(forcing(z, 125.0), forcing(z, 25.0))
    assert forcing(z, 25.0)[2] / KMS_TO_PC_PER_MYR == pytest.approx(-0.135, abs=5e-4)


def test_ramp_grows_smoothly_to_full_strength():
    z = np.array([400.0])
    full = spiral_forcing(1.0, 100.0, phase=0.3)
    ramped = spiral_forcing(1.0, 100.0, phase=0.3, ramp=200.0)
    np.testing.assert_allclose(ramped(z, 0.0), 0)
    np.testing.assert_allclose(ramped(z, 100.0), full(z, 100.0) / 2)
    np.testing.assert_allclose(ramped(z, 200.0), full(z, 200.0))
    np.testing.assert_allclose(ramped(z, 350.0), full(z, 350.0))
