"""Populations set up by vertical energy and orbital phase.

A star's place in height and velocity can also be given by its vertical energy E
and its phase θ, which rises evenly in time from 0 at the top of the orbit to 2π.
In a steady state every phase is equally common. A breathing mode makes two
opposite phases more common than the others.

Banik et al. (2017) start their disc and tracers this way. The perturbation is
ε (df₀/d ln E) cos(2θ - γ), added to a steady f₀(E).
"""

from collections.abc import Callable
from dataclasses import dataclass

import numpy as np
from numpy.typing import NDArray

from dualgrav.potentials import KuijkenGilmorePotential, Potential
from dualgrav.units import KMS_TO_PC_PER_MYR

EnergyDistribution = Callable[[NDArray[np.float64]], NDArray[np.float64]]
"""A steady f₀, as a function of the height in pc where an orbit turns round."""


def isothermal_by_height(sigma_kms: float, potential: Potential) -> EnergyDistribution:
    """Return f₀ ∝ exp(-E/σ²). E is the potential where the orbit turns."""
    variance = (sigma_kms * KMS_TO_PC_PER_MYR) ** 2

    def f0(top: NDArray[np.float64]) -> NDArray[np.float64]:
        return np.exp(-potential.potential(top) / variance)

    return f0


def disc_by_height(
    potential: KuijkenGilmorePotential, n_points: int = 200
) -> EnergyDistribution:
    """Return the f₀ that has the disc's own density in this potential.

    The density is the sum of f₀ over velocity. Turning that round gives

        f₀(E) = -1/(π√2) ∫ (dρ/dz) / √(Φ(z) - E) dz

    from the height where Φ = E to infinity.

    Args:
        potential: Disc and halo.
        n_points: Number of points in the integral.
    """
    nodes, weights = np.polynomial.legendre.leggauss(n_points)
    x, dx = (nodes + 1) / 2, weights / 2

    def f0(top: NDArray[np.float64]) -> NDArray[np.float64]:
        # z = top + L s² removes the root at the lower end, with s = x/(1 - x).
        length = np.hypot(top, potential.scale_height)[..., None]
        s = x / (1 - x)
        z = top[..., None] + length * s**2
        dz = 2 * length * s * dx / (1 - x) ** 2
        slope = -3 * z * potential.disc_density(z) / (z**2 + potential.scale_height**2)
        rise = potential.potential(z) - potential.potential(top)[..., None]
        return -(slope * dz / np.sqrt(rise)).sum(axis=-1) / (np.pi * np.sqrt(2))

    return f0


@dataclass(frozen=True)
class OrbitTable:
    """Orbits in a symmetric potential, one for each height where a star turns.

    Attributes:
        potential: Fixed potential.
        tops: Heights in pc where the orbits turn round, increasing.
        angle: Angle β, where z = top × cos β, with axes (orbit, phase). The phases
            are even from 0 to π/2.
        period: Time for a full cycle in Myr.
    """

    potential: Potential
    tops: NDArray[np.float64]
    angle: NDArray[np.float64]
    period: NDArray[np.float64]

    @classmethod
    def build(
        cls, potential: Potential, tops: NDArray[np.float64], n_phase: int = 257
    ) -> "OrbitTable":
        """Integrate the time along a quarter of each orbit."""
        n_steps = 1024
        beta = (np.arange(n_steps) + 0.5) * np.pi / 2 / n_steps
        z = tops[:, None] * np.cos(beta)
        energy = potential.potential(tops)[:, None]
        speed = np.sqrt(2 * (energy - potential.potential(z)))
        rate = tops[:, None] * np.sin(beta) / speed
        time = np.cumsum(rate, axis=1) * np.pi / 2 / n_steps
        time = np.concatenate([np.zeros((len(tops), 1)), time], axis=1)
        phases = np.linspace(0, 1, n_phase)
        edges = np.linspace(0, np.pi / 2, n_steps + 1)
        angle = np.array([np.interp(phases, row / row[-1], edges) for row in time])
        return cls(potential, tops, angle, 4 * time[:, -1])

    def place(
        self, top: NDArray[np.float64], phase: NDArray[np.float64]
    ) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
        """Return height in pc and velocity in pc/Myr at a phase θ in radians."""
        # Fold the phase into the first quarter of the orbit.
        phase = phase % (2 * np.pi)
        folded = np.minimum(phase, 2 * np.pi - phase)
        quarter = np.minimum(folded, np.pi - folded) / (np.pi / 2)
        row = np.interp(np.log(top), np.log(self.tops), np.arange(len(self.tops)))
        i = np.minimum(row.astype(np.intp), len(self.tops) - 2)
        column = quarter * (self.angle.shape[1] - 1)
        j = np.minimum(column.astype(np.intp), self.angle.shape[1] - 2)
        a, b = row - i, column - j
        angle = (1 - a) * (1 - b) * self.angle[i, j] + a * b * self.angle[i + 1, j + 1]
        angle += a * (1 - b) * self.angle[i + 1, j] + (1 - a) * b * self.angle[i, j + 1]
        z = top * np.cos(angle) * np.where(folded > np.pi / 2, -1, 1)
        # Energy fixes the speed. A star at the top starts to fall.
        energy = self.potential.potential(top) - self.potential.potential(z)
        speed = np.sqrt(np.maximum(2 * energy, 0))
        return z, speed * np.where(phase < np.pi, -1, 1)


def breathing_particles(
    f0: EnergyDistribution,
    potential: Potential,
    epsilon: float,
    gamma: float,
    n_particles: int,
    highest: float,
    n_orbits: int = 1500,
) -> tuple[NDArray[np.float64], NDArray[np.float64], NDArray[np.float64]]:
    """Place particles in a population perturbed by a breathing mode.

    Orbits and phases come from an even lattice, with no random numbers. The
    perturbation changes the weights and not the places. Where it would make f
    negative, at high energy, the weight is zero.

    Args:
        f0: Steady distribution, by the height where an orbit turns.
        potential: Potential that f₀ is steady in. Must be symmetric.
        epsilon: Strength ε of the perturbation.
        gamma: Phase γ of the perturbation in radians.
        n_particles: Approximate number of particles.
        highest: Largest height in pc that a star may reach.
        n_orbits: Number of orbits to calculate exactly.

    Returns:
        Heights in pc, velocities in pc/Myr, and weights that add up to one.
    """
    tops = np.geomspace(0.05, highest, n_orbits)
    orbits = OrbitTable.build(potential, tops)
    # The number of stars between two energies is f₀ T dE, and dE = -a(top) dtop.
    density = f0(tops)
    number = density * orbits.period * -potential.acceleration(tops) * tops
    log_top = np.log(tops)
    below = np.concatenate([[0.0], np.cumsum((number[1:] + number[:-1]) / 2)])
    pairs = round(n_particles / 2)
    row = np.arange(pairs) + 0.5
    top = np.exp(np.interp(row / pairs, below / below[-1], log_top))
    phase = np.pi * (row * (np.sqrt(5) - 1) / 2 % 1)
    slope = np.gradient(np.log(density), np.log(potential.potential(tops)))
    change = epsilon * np.interp(np.log(top), log_top, slope)
    weight = np.maximum(1 + change * np.cos(2 * phase - gamma), 0)
    z, v = orbits.place(top, phase)
    # The other half of the orbit is the same, upside down.
    weight = np.append(weight, weight)
    return np.append(z, -z), np.append(v, -v), weight / weight.sum()
