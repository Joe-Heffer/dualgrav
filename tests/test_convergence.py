"""A fast version of scripts/convergence_table.py.

The limit is fixed in docs/methods/convergence.md. Never loosen it here. The full
script covers later times and more levels for the self-gravitating disc.
"""

from dataclasses import replace

import numpy as np
import pytest

from dualgrav.disturbances import breathing_kick, mixed_kick, uniform_kick
from dualgrav.estimators import ESTIMATORS, acceleration_error
from dualgrav.metrics import TIME_WINDOWS, observed_order, windowed_rms
from dualgrav.populations import COLD_SIGMA_KMS, HOT_SIGMA_KMS
from dualgrav.potentials import DiscHaloPotential
from dualgrav.selfgravity import (
    SELF_GRAVITY_GRID,
    SelfGravitatingDisc,
    Table,
    simulate_self_gravitating,
)
from dualgrav.simulation import Grid, simulate

LIMIT = 0.002  # km/s/Myr
HEIGHTS = (400.0, 800.0)
SELF_GRAVITY_HEIGHTS = (-800.0, -400.0, 400.0, 800.0)
KICKS = {"uniform": uniform_kick(), "breathing": breathing_kick()}
SELF_GRAVITY_KICKS = {**KICKS, "mixed": mixed_kick()}


def errors(snapshots, truth):
    """Return cold and hot errors and their difference, for every estimator."""
    result = []
    for estimator in ESTIMATORS:
        cold, hot = (
            acceleration_error(snapshots[sigma], truth, estimator)
            for sigma in (COLD_SIGMA_KMS, HOT_SIGMA_KMS)
        )
        result += [cold, hot, cold - hot]
    return np.stack(result, axis=1)


def fixed(kick, grid):
    """Return errors in the fixed potential."""
    potential = DiscHaloPotential()
    snapshots = {
        sigma: simulate(sigma, KICKS[kick], potential, HEIGHTS, grid)
        for sigma in (COLD_SIGMA_KMS, HOT_SIGMA_KMS)
    }
    return errors(snapshots, potential.acceleration(HEIGHTS))


def finer(grid):
    """Halve every step of a grid."""
    return replace(grid, dt=grid.dt / 2, dz=grid.dz / 2, n_v=2 * grid.n_v - 1)


@pytest.mark.parametrize("kick", KICKS)
def test_fixed_potential_defaults_are_converged(kick):
    """This covers every window up to 600 Myr."""
    grid = Grid()
    change = fixed(kick, grid) - fixed(kick, finer(grid))
    times = np.arange(len(change)) * grid.t_output
    for window in TIME_WINDOWS:
        assert windowed_rms(change, times, window).max() < LIMIT


@pytest.mark.parametrize("kick", KICKS)
def test_leapfrog_is_second_order_after_a_kick(kick):
    results = [fixed(kick, Grid(dt=dt))[1:] for dt in (1.0, 0.5, 0.25)]
    order = observed_order(*results)
    assert order.min() > 1.8
    assert order.max() < 2.2


@pytest.mark.parametrize("kick", KICKS)
def test_self_gravity_defaults_are_converged_at_first(kick):
    """This stops at 100 Myr to save time. The defaults fail after 300 Myr."""
    grid = replace(SELF_GRAVITY_GRID, t_max=100.0)
    table = Table()
    fine_table = Table(table.z_max, 2 * table.n_z - 1)
    default, fine = (
        simulate_self_gravitating(SelfGravitatingDisc(), KICKS[kick], HEIGHTS, *numbers)
        for numbers in ((grid, table, 400_000), (finer(grid), fine_table, 800_000))
    )
    change = errors(default.snapshots, default.true_acceleration) - errors(
        fine.snapshots, fine.true_acceleration
    )
    times = np.arange(len(change)) * grid.t_output
    assert windowed_rms(change, times, (0, 100)).max() < LIMIT


def test_self_gravity_proposed_mixed_kick_converged_at_first():
    """The proposed n_v=2401 settings pass the limit on the mixed kick to 100 Myr."""
    grid = replace(SELF_GRAVITY_GRID, n_v=2401, t_max=100.0)
    table = Table()
    fine_table = Table(table.z_max, 2 * table.n_z - 1)
    proposed, fine = (
        simulate_self_gravitating(
            SelfGravitatingDisc(),
            SELF_GRAVITY_KICKS["mixed"],
            SELF_GRAVITY_HEIGHTS,
            *numbers,
        )
        for numbers in ((grid, table, 400_000), (finer(grid), fine_table, 800_000))
    )
    change = errors(proposed.snapshots, proposed.true_acceleration) - errors(
        fine.snapshots, fine.true_acceleration
    )
    times = np.arange(len(change)) * grid.t_output
    assert windowed_rms(change, times, (0, 100)).max() < LIMIT


@pytest.mark.parametrize("kick", KICKS)
def test_leapfrog_is_second_order_to_1500_myr(kick):
    """Leapfrog stays second order in the fixed potential out to 1.5 Gyr."""
    results = [
        fixed(kick, Grid(dt=dt, t_max=1500.0, t_output=10.0))[1:]
        for dt in (1.0, 0.5, 0.25)
    ]
    times = np.arange(1, len(results[0]) + 1) * 10.0
    for start in (0.0, 600.0):
        selected = times >= start
        order = observed_order(*(r[selected] for r in results))
        assert order.min() > 1.8
        assert order.max() < 2.2


@pytest.mark.parametrize("kick", KICKS)
def test_fixed_potential_late_jeans_settings_are_converged(kick):
    """The proposed Jeans-only late settings pass the 0.002 limit to 1.5 Gyr."""
    grid = Grid(dt=0.5, dz=2.0, n_v=1201, t_max=1500.0, t_output=10.0)
    # Only the two Jeans estimators (axis 1 columns 3:9) pass at this coarser grid.
    jeans = slice(len(ESTIMATORS), None)
    change = fixed(kick, grid)[:, jeans, :] - fixed(kick, finer(grid))[:, jeans, :]
    times = np.arange(len(change)) * grid.t_output
    for window in ((600.0, 900.0), (900.0, 1200.0), (1200.0, 1500.0)):
        assert windowed_rms(change, times, window).max() < LIMIT
