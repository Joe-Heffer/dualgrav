"""Mock star samples with a known acceleration.

Stars are drawn at random from the toy model, kicked and moved along their
orbits. Unlike ``simulation``, which gives the smooth density, this gives a
finite list of stars with sampling noise, as a survey would. There are no
measurement errors or selection effects.
"""

from dataclasses import dataclass

import numpy as np
from numpy.typing import NDArray

from dualgrav.disturbances import Kick
from dualgrav.dynamics import leapfrog
from dualgrav.potentials import Potential
from dualgrav.units import KMS_TO_PC_PER_MYR


@dataclass(frozen=True)
class Stars:
    """Stars seen at one moment.

    Attributes:
        z: Heights in pc.
        v: Vertical velocities in pc/Myr.
    """

    z: NDArray[np.float64]
    v: NDArray[np.float64]


def draw_isothermal(
    n_stars: int, sigma_kms: float, potential: Potential, rng: np.random.Generator
) -> Stars:
    """Draw stars from the steady state in ``populations.isothermal``.

    That distribution splits into two independent parts: a normal distribution of
    velocity, and a number density proportional to exp(-Φ/σ²). Heights are drawn
    by inverting the cumulative number density on a fine grid.

    Args:
        n_stars: Number of stars.
        sigma_kms: Velocity dispersion in km/s.
        potential: Potential that the stars are in equilibrium with.
        rng: Source of random numbers.
    """
    sigma = sigma_kms * KMS_TO_PC_PER_MYR
    # Extend the grid until the density at both ends is negligible.
    for z_max in 1000.0 * 2.0 ** np.arange(10):
        ends = potential.potential([-z_max, z_max]) - potential.potential(0.0)
        if ends.min() > 40 * sigma**2:
            break
    else:
        raise ValueError(f"the potential does not confine stars of {sigma_kms} km/s")
    grid = np.linspace(-z_max, z_max, 40_001)
    density = np.exp(-(potential.potential(grid) - potential.potential(0.0)) / sigma**2)
    cumulative = np.concatenate([[0.0], np.cumsum((density[1:] + density[:-1]) / 2)])
    z = np.interp(rng.random(n_stars), cumulative / cumulative[-1], grid)
    return Stars(z, rng.normal(0.0, sigma, n_stars))


def make_mock(
    n_stars: int,
    sigma_kms: float,
    kick: Kick,
    potential: Potential,
    time: float,
    rng: np.random.Generator,
    dt: float = 0.25,
) -> Stars:
    """Kick an isothermal population at t = 0 and return its stars later on.

    Use ``disturbances.no_kick`` for a steady state.

    Args:
        n_stars: Number of stars.
        sigma_kms: Velocity dispersion before the kick, in km/s.
        kick: Velocity change in pc/Myr as a function of height in pc.
        potential: Fixed potential. Stars do not feel each other's gravity.
        time: Time since the kick in Myr. Must be a multiple of dt.
        rng: Source of random numbers.
        dt: Time step in Myr.
    """
    n_steps = round(time / dt)
    if n_steps < 0 or not np.isclose(n_steps * dt, time):
        raise ValueError(f"time must be a multiple of {dt} Myr, not {time}")
    start = draw_isothermal(n_stars, sigma_kms, potential, rng)
    return Stars(*leapfrog(start.z, start.v + kick(start.z), potential, dt, n_steps))
