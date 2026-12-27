"""Checks against known answers and limiting cases."""

import numpy as np
import pytest

from dualgrav.disturbances import breathing_kick, no_kick, uniform_kick
from dualgrav.dynamics import leapfrog
from dualgrav.estimators import (
    ESTIMATORS,
    acceleration_error,
    jeans_central,
    jeans_raw,
    pointwise,
)
from dualgrav.populations import COLD_SIGMA_KMS, HOT_SIGMA_KMS, isothermal
from dualgrav.potentials import DiscHaloPotential
from dualgrav.simulation import Grid, simulate
from dualgrav.units import KMS_TO_PC_PER_MYR, G

POTENTIAL = DiscHaloPotential()
SIGMAS = [COLD_SIGMA_KMS, HOT_SIGMA_KMS]
KICKS = [uniform_kick(), breathing_kick()]
KICK_IDS = ["uniform", "breathing"]


def test_potential_gradient_is_minus_acceleration():
    z, step = np.linspace(-3000, 3000, 601), 0.01
    gradient = (POTENTIAL.potential(z + step) - POTENTIAL.potential(z - step)) / (
        2 * step
    )
    np.testing.assert_allclose(gradient, -POTENTIAL.acceleration(z), atol=1e-6)


def test_disc_acceleration_far_away_is_that_of_a_thin_sheet():
    disc = DiscHaloPotential(surface_density=40.0, halo_density=0.0)
    assert disc.acceleration(1e5) == pytest.approx(-2 * np.pi * G * 40.0)
    assert np.isfinite(disc.potential(1e6))


def test_breathing_kick_limits():
    kick = breathing_kick(amplitude_kms=5.0, scale_height=500.0)
    far = kick(np.array([-1e5, 0.0, 1e5])) / KMS_TO_PC_PER_MYR
    np.testing.assert_allclose(far, [-5.0, 0.0, 5.0])


def test_isothermal_velocity_dispersion():
    v = np.linspace(-240, 240, 2401)
    f = isothermal(np.full_like(v, 400.0), v, 20.0, POTENTIAL)
    sigma = np.sqrt((f * v**2).sum() / f.sum())
    assert sigma / KMS_TO_PC_PER_MYR == pytest.approx(20.0, rel=1e-6)


def test_leapfrog_reverses():
    z0, v0 = np.meshgrid(np.linspace(-1000, 1000, 11), np.linspace(-60, 60, 11))
    z, v = leapfrog(z0, v0, POTENTIAL, 0.25, 2400)
    assert np.abs(z - z0).max() > 100  # the stars did move
    z, v = leapfrog(z, v, POTENTIAL, -0.25, 2400)
    np.testing.assert_allclose(z, z0, atol=1e-8)
    np.testing.assert_allclose(v, v0, atol=1e-8)


def test_leapfrog_conserves_energy():
    """Energy stays within 1 part in 10,000 at every step for 600 Myr."""
    z, v = np.array([100.0, 400.0, 800.0]), np.array([10.0, 30.0, 0.0])
    start = v**2 / 2 + POTENTIAL.potential(z)
    for _ in range(2400):
        z, v = leapfrog(z, v, POTENTIAL, 0.25, 1)
        energy = v**2 / 2 + POTENTIAL.potential(z)
        np.testing.assert_allclose(energy, start, rtol=1e-4)


def test_orbit_in_uniform_halo_is_harmonic():
    """With no disc, stars oscillate with frequency sqrt(4πGρ)."""
    halo = DiscHaloPotential(surface_density=0.0, halo_density=0.1)
    t = 150.0
    z, _ = leapfrog(300.0, 0.0, halo, 0.05, 3000)
    expected = 300.0 * np.cos(np.sqrt(4 * np.pi * G * 0.1) * t)
    assert z == pytest.approx(expected, abs=0.01)


@pytest.mark.parametrize("estimator", ESTIMATORS)
@pytest.mark.parametrize("sigma", SIGMAS)
def test_steady_state_has_no_error(sigma, estimator):
    heights = [-800.0, 400.0, 800.0]
    snapshots = simulate(sigma, no_kick, POTENTIAL, heights)
    error = acceleration_error(snapshots, POTENTIAL.acceleration(heights), estimator)
    assert np.abs(error).max() < 0.001


def two_sided_errors(sigma, kick, estimator):
    """Return errors 400 pc south and north of the plane, after the kick."""
    heights = [-400.0, 400.0]
    snapshots = simulate(sigma, kick, POTENTIAL, heights, Grid(t_max=300.0))
    truth = POTENTIAL.acceleration(heights)
    return acceleration_error(snapshots, truth, estimator)[1:].T


@pytest.mark.parametrize("estimator", ESTIMATORS)
@pytest.mark.parametrize("sigma", SIGMAS)
def test_breathing_error_reverses_across_plane(sigma, estimator):
    south, north = two_sided_errors(sigma, breathing_kick(), estimator)
    np.testing.assert_allclose(south, -north, atol=1e-9)


@pytest.mark.parametrize("estimator", ESTIMATORS)
@pytest.mark.parametrize("sigma", SIGMAS)
def test_uniform_kick_mirror_symmetry(sigma, estimator):
    """Kicking down and looking south mirrors kicking up and looking north."""
    _, north = two_sided_errors(sigma, uniform_kick(5.0), estimator)
    south, _ = two_sided_errors(sigma, uniform_kick(-5.0), estimator)
    np.testing.assert_allclose(south, -north, atol=1e-9)


@pytest.mark.parametrize("estimator", ESTIMATORS)
@pytest.mark.parametrize("sigma", SIGMAS)
def test_small_uniform_kick_gives_same_error_on_both_sides(sigma, estimator):
    """The error has the same sign on both sides in the limit of a small kick.

    This is not true at 5 km/s. A part that grows as the square of the kick has
    opposite signs on the two sides, and it can outweigh the shared part.
    """
    baseline = two_sided_errors(sigma, no_kick, estimator)
    kicked = two_sided_errors(sigma, uniform_kick(0.1), estimator)
    south, north = kicked - baseline
    np.testing.assert_allclose(south, north, atol=0.05 * np.abs(north).max())


@pytest.mark.parametrize("kick", KICKS, ids=KICK_IDS)
def test_cold_and_hot_pointwise_estimates_agree(kick):
    """Populations that start as functions of energy share contours.

    See "What a second population adds" in docs/project/theory.md. Points count as well
    resolved where |∂f/∂v| exceeds 10% of its largest value in both populations.
    """
    grid = Grid(dz=0.5, n_v=4801, t_max=300.0, t_output=20.0)
    estimates, resolved = [], []
    for sigma in SIGMAS:
        snapshots = simulate(sigma, kick, POTENTIAL, [400.0], grid)
        f, v = snapshots.f, snapshots.velocities
        slope = np.abs(np.gradient(f[..., 1, :], v, axis=-1))
        resolved.append(slope > 0.1 * slope.max(axis=-1, keepdims=True))
        estimates.append(pointwise(f, v, grid.dz) / KMS_TO_PC_PER_MYR)
    both = resolved[0] & resolved[1]
    assert both.any(axis=-1).all()
    cold, hot = (estimate[both] for estimate in estimates)
    np.testing.assert_allclose(cold, hot, atol=0.001)
    # The shared answer is still wrong, so agreement does not mean accuracy.
    truth = POTENTIAL.acceleration(400.0) / KMS_TO_PC_PER_MYR
    assert np.sqrt(np.mean((cold - truth) ** 2)) > 0.1


def test_jeans_estimates_of_a_flowing_gaussian():
    """Both forms match the exact result for a flow that changes with height.

    The density is exp(-z²/2s²) with constant dispersion σ and mean velocity
    u = u0 + g z. Then (1/ν) ∂(νσ²)/∂z = -σ² z/s². Using ⟨v²⟩ adds
    (1/ν) ∂(νu²)/∂z = 2ug - u² z/s².
    """
    sigma, scale, height, dz = 12.0, 300.0, 400.0, 0.5
    u0, gradient = 5.0, 0.01
    velocities = np.linspace(-150, 150, 1501)
    z = height + dz * np.array([[-1.0], [0.0], [1.0]])
    flow = u0 + gradient * z
    f = np.exp(-(z**2) / (2 * scale**2) - (velocities - flow) ** 2 / (2 * sigma**2))
    u = u0 + gradient * height
    central = -(sigma**2) * height / scale**2
    raw = central + 2 * u * gradient - u**2 * height / scale**2
    assert jeans_central(f, velocities, dz) == pytest.approx(central, rel=1e-5)
    assert jeans_raw(f, velocities, dz) == pytest.approx(raw, rel=1e-5)
