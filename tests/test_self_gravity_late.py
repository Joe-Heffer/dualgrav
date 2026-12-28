"""Checks on scripts/self_gravity_late.py against known answers."""

import sys
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

from dualgrav.disturbances import breathing_kick
from dualgrav.selfgravity import SelfGravitatingDisc, Table, evolve
from dualgrav.selfgravity import follow_populations as follow_all

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

import self_gravity_late as late
from self_gravity_convergence import HEIGHTS, POPULATIONS, summarise


def history(n_steps=100, dt=1.0):
    return evolve(
        SelfGravitatingDisc(), breathing_kick(), dt, n_steps, Table(n_z=1201), 20_000
    )


def test_a_thinned_velocity_grid_gives_the_same_errors_as_a_run_on_it():
    past = history()
    fine = replace(late.Settings().grid(), dt=1.0, t_max=100.0, n_v=1201)
    errors = late.follow("breathing", past, fine, (601, 1201))
    run = follow_all(
        SelfGravitatingDisc(),
        breathing_kick(),
        past,
        HEIGHTS,
        replace(fine, n_v=601),
    )
    snapshots = {name: run.snapshots[sigma] for name, sigma in POPULATIONS.items()}
    direct = summarise(snapshots, run.true_acceleration)
    for key, values in direct.items():
        np.testing.assert_allclose(errors[601][key], values, atol=1e-9)
    with pytest.raises(ValueError, match="not part of"):
        late.follow("breathing", past, fine, (1001,))


@pytest.mark.parametrize("kick", ["uniform", "breathing"])
def test_the_age_is_the_true_time_when_gravity_is_frozen(kick):
    """Nothing holds the stars in step, so winding starts at the kick."""
    still = late.frozen_history(late.Settings(dt=1.0, spacing=10.0), n_steps=600)
    for (name, energies_of, _), (age, residual) in late.ages(
        kick, still, 200.0
    ).items():
        if name == energies_of:
            np.testing.assert_allclose(age, [0, 200, 400, 600], atol=1.0)
            assert residual.max() < 0.1


def test_start_of_mixing_recovers_a_delay_and_rejects_a_disc_that_does_not_wind():
    times = np.arange(0, 1501, 20.0)
    straight = np.zeros_like(times)
    row = late.start_of_mixing(0.9 * (times - 150), straight, times)
    assert row["rate"] == pytest.approx(0.9)
    assert row["start_myr"] == pytest.approx(150)
    assert np.isnan(late.start_of_mixing(straight + 5, straight, times)["start_myr"])
    assert np.isnan(late.start_of_mixing(times, straight + 1, times)["start_myr"])
