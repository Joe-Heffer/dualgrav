"""Checks on populations set up by energy and orbital phase."""

import numpy as np
import pytest

from dualgrav.dynamics import leapfrog
from dualgrav.fullheight import _fit_strengths, fit_kuijken_gilmore
from dualgrav.orbitphase import (
    OrbitTable,
    breathing_particles,
    disc_by_height,
    isothermal_by_height,
)
from dualgrav.populations import isothermal
from dualgrav.potentials import DiscHaloPotential, KuijkenGilmorePotential
from dualgrav.selfgravity import (
    Table,
    evolve_particles,
    follow_particles,
)
from dualgrav.units import KMS_TO_PC_PER_MYR, G

BANIK = KuijkenGilmorePotential()
HALO = DiscHaloPotential(surface_density=0.0, halo_density=0.05)
OMEGA = float(np.sqrt(4 * np.pi * G * HALO.halo_density))


def test_potential_matches_its_gradient_and_density():
    z, step = np.linspace(-3000, 3000, 61), 0.5
    up, down = z + step, z - step
    slope = (BANIK.potential(up) - BANIK.potential(down)) / (2 * step)
    # The error of a central difference is up to step²/6 times the largest third
    # derivative of the potential. That is 0.859 × 2πGΣ/h² for this disc.
    third = 0.859 * 2 * np.pi * G * BANIK.surface_density / BANIK.scale_height**2
    np.testing.assert_allclose(
        BANIK.acceleration(z), -slope, atol=1.01 * step**2 / 6 * third, rtol=1e-12
    )
    # Poisson's equation: the gradient of the pull gives the density.
    bend = -(BANIK.acceleration(up) - BANIK.acceleration(down)) / (2 * step)
    density = BANIK.disc_density(z) + BANIK.halo_density
    np.testing.assert_allclose(bend, 4 * np.pi * G * density, rtol=1e-5)
    # Banik et al. (2017), Figure 11, draw the true value at 70 M⊙/pc².
    pull = -BANIK.acceleration(1100.0) / (2 * np.pi * G)
    assert pull == pytest.approx(70.0, abs=0.2)


def test_phase_in_a_uniform_halo_is_the_oscillator_phase():
    """Banik et al. (2017): z = √(2E)/ω cos θ and v = -√(2E) sin θ."""
    table = OrbitTable.build(HALO, np.geomspace(1, 3000, 50))
    top = np.repeat([10.0, 400.0, 2500.0], 40)
    phase = np.tile(np.linspace(0, 2 * np.pi, 40, endpoint=False), 3)
    z, v = table.place(top, phase)
    np.testing.assert_allclose(z, top * np.cos(phase), atol=1e-4 * 2500)
    np.testing.assert_allclose(v, -OMEGA * top * np.sin(phase), atol=1e-4 * 2500)
    np.testing.assert_allclose(table.period, 2 * np.pi / OMEGA, rtol=1e-5)


def test_phase_rises_evenly_in_time():
    table = OrbitTable.build(BANIK, np.geomspace(1, 5000, 400))
    top = np.array([50.0, 700.0, 3000.0])
    period = np.interp(top, table.tops, table.period)
    start = table.place(top, np.zeros(3))
    for i in range(3):
        z, v = leapfrog(start[0][i], start[1][i], BANIK, period[i] * 0.3 / 3000, 3000)
        expected = table.place(top[i : i + 1], np.array([0.3 * 2 * np.pi]))
        assert z == pytest.approx(expected[0][0], abs=1e-3 * top[i])
        assert v == pytest.approx(expected[1][0], abs=1e-3 * abs(v))


def test_disc_distribution_gives_the_density_back():
    f0 = disc_by_height(BANIK)
    speeds = np.linspace(0, 1, 4001) ** 2 * 3000
    tops = np.geomspace(0.01, 200_000, 4000)
    values = np.log(f0(tops))
    energies = BANIK.potential(tops)
    for height in (0.0, 300.0, 1100.0, 3000.0):
        energy = speeds**2 / 2 + float(BANIK.potential(height))
        f = np.exp(np.interp(energy, energies, values))
        density = 2 * np.trapezoid(f, speeds)
        assert density == pytest.approx(float(BANIK.disc_density(height)), rel=2e-3)


def test_breathing_mode_in_a_uniform_halo_has_the_exact_moments():
    """⟨v²⟩ = σ²(1 + ε cos γ), ⟨z²⟩ = σ²(1 - ε cos γ)/ω², ⟨zv⟩ = εσ² sin γ/ω.

    These follow from f₁, as test_symbolic.py shows. They are exact while f is
    positive, so ε is small here.
    """
    sigma, epsilon = 20.0, 0.02
    variance = (sigma * KMS_TO_PC_PER_MYR) ** 2
    for gamma in (0.0, 1.0, np.pi / 2):
        z, v, weight = breathing_particles(
            isothermal_by_height(sigma, HALO), HALO, epsilon, gamma, 200_000, 3000.0
        )
        assert weight @ v**2 / variance == pytest.approx(
            1 + epsilon * np.cos(gamma), abs=1e-3
        )
        assert weight @ z**2 * OMEGA**2 / variance == pytest.approx(
            1 - epsilon * np.cos(gamma), abs=1e-3
        )
        assert weight @ (z * v) * OMEGA / variance == pytest.approx(
            epsilon * np.sin(gamma), abs=1e-3
        )


def test_unperturbed_disc_and_tracer_stay_steady():
    """The disc makes its own part of the potential, and the tracer adds none."""
    table = Table(40_000.0, 8001)
    z, v, weight = breathing_particles(
        disc_by_height(BANIK), BANIK, 0.0, 0.0, 200_000, 39_000.0
    )
    surface = BANIK.surface_density
    history = evolve_particles(
        z, v, surface * weight, BANIK.halo_density, 0.5, 400, table
    )
    heights = np.array([200.0, 500.0, 1100.0, 2000.0])
    for step in (0, 200, 400):
        np.testing.assert_allclose(
            history.acceleration(heights, step), BANIK.acceleration(heights), rtol=2e-3
        )
    sigma = 35.0
    z, v, weight = breathing_particles(
        isothermal_by_height(sigma, BANIK), BANIK, 0.0, 0.0, 100_000, 11_000.0
    )
    *_, (z, v) = follow_particles(z, v, history, 400)
    fit, fitted_sigma = fit_kuijken_gilmore(z, v, weight)
    assert fitted_sigma / KMS_TO_PC_PER_MYR == pytest.approx(sigma, rel=2e-3)
    assert fit.acceleration(1100.0) == pytest.approx(
        BANIK.acceleration(1100.0), rel=5e-3
    )


@pytest.mark.parametrize("sigma", [20.0, 35.0, 55.0])
def test_fit_recovers_a_steady_population(sigma):
    """Use an even grid of the exact distribution, so there is no noise."""
    z, step = np.linspace(-11_000, 11_000, 4001, retstep=True)
    v = np.linspace(-8, 8, 81) * sigma * KMS_TO_PC_PER_MYR
    heights, speeds = (part.ravel() for part in np.meshgrid(z, v))
    weight = isothermal(heights, speeds, sigma, BANIK)
    fit, fitted_sigma = fit_kuijken_gilmore(heights, speeds, weight)
    assert step < 10
    assert fitted_sigma / KMS_TO_PC_PER_MYR == pytest.approx(sigma, rel=1e-4)
    for height in (300.0, 1100.0, 2000.0):
        assert fit.acceleration(height) == pytest.approx(
            BANIK.acceleration(height), rel=1e-3
        )


def test_fitted_strengths_are_the_best_allowed():
    """The loss is convex, so meeting these conditions proves the minimum.

    A strength above zero must have no slope. A strength of zero must have a loss
    that rises with it. The second case is one where the halo is not wanted.
    """
    z = (np.arange(3000) + 0.5) * 4
    parts = (
        KuijkenGilmorePotential(1.0, 300.0, 0.0),
        KuijkenGilmorePotential(0.0, 300.0, 1.0),
    )
    shapes = np.array([part.potential(z) for part in parts])
    shapes /= shapes[:, 100:101]
    for disc, halo, tail in ((1.0, 1.0, 0.0), (3.0, 0.0, 0.01)):
        share = np.exp(-disc * shapes[0] - halo * shapes[1]) + tail / (1 + z)
        share /= share.sum()
        _, strengths = _fit_strengths(shapes, share)
        model = np.exp(-strengths @ shapes)
        slope = shapes @ share - shapes @ model / model.sum()
        slope /= shapes @ share
        if tail:
            assert strengths[1] == 0
            assert slope[1] > 1e-3
            assert slope[0] == pytest.approx(0, abs=1e-9)
        else:
            np.testing.assert_allclose(strengths, [disc, halo], rtol=1e-6)
            np.testing.assert_allclose(slope, 0, atol=1e-9)


def test_fit_rejects_stars_beyond_its_reach():
    with pytest.raises(ValueError, match="larger reach"):
        fit_kuijken_gilmore(np.array([10.0, 200.0]), np.ones(2), np.ones(2), 100.0)
