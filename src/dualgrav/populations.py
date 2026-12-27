"""Starting distributions of stellar populations.

A population is a set of stars with something in common, such as age or
chemistry. Older stars have usually been stirred up more, so they have a larger
velocity dispersion σ (they are "hotter") and reach greater heights.
"""

import numpy as np
from numpy.typing import NDArray

from dualgrav.potentials import Potential
from dualgrav.units import KMS_TO_PC_PER_MYR

COLD_SIGMA_KMS = 12.0
"""Velocity dispersion of the reference cold population, in km/s."""

HOT_SIGMA_KMS = 25.0
"""Velocity dispersion of the reference hot population, in km/s."""


def isothermal(
    z: NDArray[np.float64],
    v: NDArray[np.float64],
    sigma_kms: float,
    potential: Potential,
) -> NDArray[np.float64]:
    """Return the steady-state distribution f ∝ exp(-(v²/2 + Φ)/σ²).

    It depends only on vertical energy, which is constant along an orbit, so it
    does not change with time. "Isothermal" means that σ is the same at every
    height.

    Args:
        z: Heights in pc.
        v: Vertical velocities in pc/Myr.
        sigma_kms: Velocity dispersion in km/s.
        potential: Potential that the population is in equilibrium with.

    Returns:
        Phase-space density with a peak of 1. It is not normalised to a number
        of stars.
    """
    sigma = sigma_kms * KMS_TO_PC_PER_MYR
    energy = v**2 / 2 + potential.potential(z)
    return np.exp(-energy / sigma**2)
