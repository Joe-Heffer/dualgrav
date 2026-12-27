"""Sudden velocity kicks that push a population out of its steady state.

A passing dwarf galaxy or a spiral arm can disturb the disc. A kick is the
simplest version: every star's vertical velocity changes at t = 0.
"""

from collections.abc import Callable

import numpy as np
from numpy.typing import NDArray

from dualgrav.units import KMS_TO_PC_PER_MYR

Kick = Callable[[NDArray[np.float64]], NDArray[np.float64]]
"""A function from height in pc to velocity change in pc/Myr."""


def no_kick(z: NDArray[np.float64]) -> NDArray[np.float64]:
    """Leave the population in its steady state."""
    return np.zeros_like(z)


def uniform_kick(amplitude_kms: float = 5.0) -> Kick:
    """Push every star the same way, so the disc moves as a whole (bending)."""

    def kick(z: NDArray[np.float64]) -> NDArray[np.float64]:
        return np.full_like(z, amplitude_kms * KMS_TO_PC_PER_MYR)

    return kick


def breathing_kick(amplitude_kms: float = 5.0, scale_height: float = 500.0) -> Kick:
    """Push stars away from the plane on both sides (breathing).

    Args:
        amplitude_kms: Kick far from the plane, in km/s.
        scale_height: Height in pc over which the kick grows. The velocity
            change is amplitude * tanh(z / scale_height).
    """

    def kick(z: NDArray[np.float64]) -> NDArray[np.float64]:
        return amplitude_kms * KMS_TO_PC_PER_MYR * np.tanh(z / scale_height)

    return kick


def mixed_kick(amplitude_kms: float = 5.0, scale_height: float = 500.0) -> Kick:
    """Combine half of a uniform kick with half of a breathing kick.

    The two halves add above the plane and oppose each other below it, so the two
    sides are disturbed by different amounts.
    """
    uniform = uniform_kick(amplitude_kms / 2)
    breathing = breathing_kick(amplitude_kms / 2, scale_height)

    def kick(z: NDArray[np.float64]) -> NDArray[np.float64]:
        return uniform(z) + breathing(z)

    return kick
