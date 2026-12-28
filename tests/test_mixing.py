"""Checks on orbital frequencies, phase winding and envelope decay."""

import numpy as np
import pytest
from scipy.stats import chi

from dualgrav.disturbances import no_kick, uniform_kick
from dualgrav.dynamics import leapfrog
from dualgrav.mixing import (
    decay_time,
    energies_at_shares,
    frequency_spread,
    mean_velocity,
    sliding_rms,
    turning_point,
    vertical_frequency,
    vertical_period,
    winding_age,
    winding_turns,
)
from dualgrav.potentials import DiscHaloPotential
from dualgrav.simulation import Grid, simulate
from dualgrav.units import KMS_TO_PC_PER_MYR, G

POTENTIAL = DiscHaloPotential()
HALO = DiscHaloPotential(surface_density=0.0, halo_density=0.05)
HALO_OMEGA = float(np.sqrt(4 * np.pi * G * HALO.halo_density))
THIN_SHEET = DiscHaloPotential(
    surface_density=53.0, scale_height=1e-4, halo_density=0.0
)


def test_turning_point_uniform_halo_and_consistency():
    energies = np.array([0.0, 1.0, 50.0, 5000.0])
    z_halo = turning_point(energies, HALO)
    expected = np.sqrt(2.0 * energies) / HALO_OMEGA
    np.testing.assert_allclose(z_halo, expected, rtol=1e-12, atol=1e-12)

    z_disc = turning_point(energies, POTENTIAL)
    assert z_disc[0] == 0.0
    np.testing.assert_allclose(
        POTENTIAL.potential(z_disc[1:]), energies[1:], rtol=1e-12
    )

    assert turning_point(0.0, POTENTIAL).shape == ()
    with pytest.raises(ValueError, match="negative"):
        turning_point(-1.0, POTENTIAL)


def test_vertical_period_and_frequency_known_limits():
    energies = np.array([1.0, 20.0, 400.0, 5000.0])
    expected_period = 2.0 * np.pi / HALO_OMEGA
    np.testing.assert_allclose(
        vertical_period(energies, HALO), expected_period, rtol=1e-12
    )
    np.testing.assert_allclose(
        vertical_frequency(energies, HALO), HALO_OMEGA, rtol=1e-12
    )

    # Thin sheet: Φ(z) = 2πGΣ|z|, so T(E) = 4 sqrt(2E) / (2πGΣ).
    sheet_pull = 2.0 * np.pi * G * THIN_SHEET.surface_density
    high_energies = np.array([500.0, 2000.0, 10000.0])
    expected_sheet = 4.0 * np.sqrt(2.0 * high_energies) / sheet_pull
    np.testing.assert_allclose(
        vertical_period(high_energies, THIN_SHEET), expected_sheet, rtol=1e-3
    )

    # Compare directly against integrating one full orbit with leapfrog.
    energy = 250.0
    z_max = float(turning_point(energy, POTENTIAL))
    period = float(vertical_period(energy, POTENTIAL))
    n_steps = 2000
    z_end, v_end = leapfrog(z_max, 0.0, POTENTIAL, period / n_steps, n_steps)
    assert z_end == pytest.approx(z_max, rel=1e-4)
    assert v_end == pytest.approx(0.0, abs=1e-3)

    with pytest.raises(ValueError, match="positive"):
        vertical_period(0.0, POTENTIAL)


def test_frequency_spread_limits():
    for height in (None, 400.0):
        mean_omega, std_omega = frequency_spread(20.0, HALO, height=height)
        assert mean_omega == pytest.approx(HALO_OMEGA, rel=1e-10)
        assert std_omega < 1e-12

    # Thin sheet analytical result over the whole isothermal population.
    sigma_kms = 20.0
    sigma = sigma_kms * KMS_TO_PC_PER_MYR
    sheet_pull = 2.0 * np.pi * G * THIN_SHEET.surface_density
    expected_mean = np.sqrt(np.pi) * sheet_pull / (np.sqrt(2.0) * sigma)
    expected_ratio = np.sqrt(0.5 * np.pi - 1.0)
    mean_omega, std_omega = frequency_spread(sigma_kms, THIN_SHEET, height=None)
    assert mean_omega == pytest.approx(expected_mean, rel=1e-3)
    assert std_omega / mean_omega == pytest.approx(expected_ratio, rel=1e-3)

    # Both populations in the disc-halo potential have positive spread.
    for sigma_kms in (12.0, 25.0):
        _, std_omega = frequency_spread(sigma_kms, POTENTIAL, height=None)
        assert std_omega > 0.0

    with pytest.raises(ValueError, match="positive"):
        frequency_spread(0.0, POTENTIAL)


def test_mean_velocity_matches_steady_state_and_uniform_halo():
    # A small time step keeps leapfrog's O(dt²) phase error well below 1e-4 pc/Myr.
    grid = Grid(n_v=1201, dt=0.05, t_max=100.0, t_output=5.0)
    steady = simulate(20.0, no_kick, POTENTIAL, [400.0, 800.0], grid)
    u_steady = mean_velocity(steady)
    np.testing.assert_allclose(u_steady[0], 0.0, atol=1e-12)
    assert np.abs(u_steady[1:]).max() < 1e-4

    kick_kms = 5.0
    kicked = simulate(20.0, uniform_kick(kick_kms), HALO, [400.0], grid)
    expected = kick_kms * KMS_TO_PC_PER_MYR * np.cos(HALO_OMEGA * kicked.times)
    np.testing.assert_allclose(mean_velocity(kicked)[:, 0], expected, atol=1e-4)


def test_sliding_rms_constant_and_cosine():
    times = np.linspace(0.0, 200.0, 2001)
    constant = np.full_like(times, 3.5)
    np.testing.assert_allclose(sliding_rms(constant, times, 20.0), 3.5, atol=1e-12)

    amplitude, period = 2.0, 40.0
    wave = amplitude * np.cos(2.0 * np.pi * times / period)
    # A half-width of one full period spans an integer number of cycles in the interior.
    mid = (times > period) & (times < 200.0 - period)
    np.testing.assert_allclose(
        sliding_rms(wave, times, period)[mid], amplitude / np.sqrt(2.0), atol=1e-2
    )

    with pytest.raises(ValueError, match="positive"):
        sliding_rms(constant, times, 0.0)


def test_decay_time_behaviour():
    times = np.linspace(0.0, 1000.0, 1001)
    assert np.isnan(decay_time(np.ones_like(times), times, 0.5))

    # Peak search excludes t = 0, so the peak of exp(-t/tau) occurs at t = 1 Myr.
    tau = 200.0
    exp_env = np.exp(-times / tau)
    t_half = float(decay_time(exp_env, times, 0.5))
    t_quarter = float(decay_time(exp_env, times, 0.25))
    assert t_half == pytest.approx(1.0 + tau * np.log(2.0), abs=1e-2)
    assert t_quarter == pytest.approx(1.0 + tau * np.log(4.0), abs=1e-2)
    assert 2.0 * t_half - t_quarter == pytest.approx(1.0, abs=2e-2)

    delay = 150.0
    delayed = np.where(times <= delay, 1.0, np.exp(-(times - delay) / tau))
    td_half = float(decay_time(delayed, times, 0.5))
    td_quarter = float(decay_time(delayed, times, 0.25))
    assert td_half == pytest.approx(delay + tau * np.log(2.0), abs=1e-2)
    assert 2.0 * td_half - td_quarter == pytest.approx(delay, abs=2e-2)

    # An early dip followed by a rebound must return the final crossing.
    rebound = np.array([1.0, 1.0, 0.2, 0.8, 0.6, 0.4, 0.2])
    t_short = np.arange(len(rebound), dtype=float) * 10.0
    assert float(decay_time(rebound, t_short, 0.5)) == pytest.approx(45.0)

    # Uniform halo after a uniform kick does not phase-mix.
    grid = Grid(n_v=1201, dt=0.25, t_max=300.0, t_output=2.0)
    kicked = simulate(20.0, uniform_kick(5.0), HALO, [400.0], grid)
    env = sliding_rms(mean_velocity(kicked), kicked.times, 50.0)
    assert np.all(np.isnan(decay_time(env, kicked.times, 0.5)))

    with pytest.raises(ValueError, match="strictly between"):
        decay_time(exp_env, times, 1.0)


def test_nothing_winds_up_in_a_uniform_halo():
    """Every orbit there has the same frequency."""
    assert winding_turns(25.0, HALO, 500.0) == pytest.approx(0.0, abs=1e-9)


def test_winding_in_a_thin_sheet_matches_the_exact_answer():
    """With constant pull g, Ω = πg/(2v₀), where v₀ is the speed at the plane.

    The number of stars with each v₀ is proportional to v₀² exp(-v₀²/2σ²), which is
    a chi distribution with three degrees of freedom.
    """
    sigma, time = 25.0, 500.0
    pull = 2 * np.pi * G * THIN_SHEET.surface_density
    for shares in ((0.16, 0.84), (0.25, 0.75)):
        speed = chi(3).ppf(shares) * sigma * KMS_TO_PC_PER_MYR
        fast, slow = np.pi * pull / (2 * speed)
        assert winding_turns(sigma, THIN_SHEET, time, shares) == pytest.approx(
            (fast - slow) * time / (2 * np.pi), rel=1e-3
        )


@pytest.mark.parametrize(("sigma", "turns"), [(12.0, 0.8), (18.0, 1.5), (25.0, 2.0)])
def test_winding_matches_the_study_design(sigma, turns):
    """Figures after 500 Myr quoted in docs/study/comparisons.md, to one decimal."""
    assert winding_turns(sigma, POTENTIAL, 500.0) == pytest.approx(turns, abs=0.05)


def test_winding_rejects_bad_input():
    with pytest.raises(ValueError, match="sigma_kms"):
        winding_turns(0.0, POTENTIAL, 500.0)
    with pytest.raises(ValueError, match="shares"):
        winding_turns(12.0, POTENTIAL, 500.0, (0.9, 0.1))


def test_energies_at_shares_match_the_exact_answer_in_a_thin_sheet():
    """Speeds at the plane follow a chi distribution with three degrees of freedom."""
    shares = np.array([0.16, 0.5, 0.84])
    speed = chi(3).ppf(shares) * 25.0 * KMS_TO_PC_PER_MYR
    energies = energies_at_shares(25.0, THIN_SHEET, shares)
    np.testing.assert_allclose(energies, speed**2 / 2, rtol=1e-3)
    with pytest.raises(ValueError, match="shares"):
        energies_at_shares(25.0, THIN_SHEET, [0.0, 0.5])
    with pytest.raises(ValueError, match="shares"):
        energies_at_shares(25.0, THIN_SHEET, [np.nan])
    with pytest.raises(ValueError, match="sigma_kms"):
        energies_at_shares(0.0, THIN_SHEET, [0.5])
    with pytest.raises(ValueError, match="n_grid"):
        energies_at_shares(25.0, THIN_SHEET, [0.5], n_grid=0)


@pytest.mark.parametrize("arms", [1, 2])
def test_winding_age_is_the_time_since_a_disturbance_in_step(arms):
    """Each energy turns at its own rate, whatever the strength at that energy."""
    omega = np.linspace(0.11, 0.05, 121)
    theta = np.arange(64) * 2 * np.pi / 64
    times = np.array([0.0, 200.0, 1500.0])
    angle = theta - omega[:, None] * times[:, None, None]
    strength = np.linspace(0.1, 0.4, 121)[:, None]
    age, residual = winding_age(1 + strength * np.sin(arms * angle), omega, arms)
    np.testing.assert_allclose(age, times, atol=1e-6)
    np.testing.assert_allclose(residual, 0, atol=1e-6)

    # A spiral that turns without shearing, as a rigid disc does, has no age.
    rigid = 1 + strength * np.sin(arms * (theta - 0.08 * times[:, None, None]))
    np.testing.assert_allclose(winding_age(rigid, omega, arms)[0], 0, atol=1e-6)


def test_winding_age_rejects_bad_input():
    with pytest.raises(ValueError, match="arms"):
        winding_age(np.ones((5, 4)), np.linspace(1, 2, 5), 2)
    with pytest.raises(ValueError, match="arms"):
        winding_age(np.ones(8), np.linspace(1, 2, 5), 1)
    with pytest.raises(ValueError, match="omega"):
        winding_age(np.ones((5, 8)), np.linspace(1, 2, 4), 2)
    with pytest.raises(ValueError, match="vary"):
        winding_age(np.ones((5, 8)), np.ones(5), 1)
