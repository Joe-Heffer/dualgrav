"""Kicks and continuing forces that push a population out of its steady state.

A passing dwarf galaxy or a spiral arm can disturb the disc. A kick is the
simplest version: every star's vertical velocity changes at t = 0. A forcing is an
extra pull that keeps changing, as when stars drift through a series of arms.
"""

from collections.abc import Callable
from dataclasses import dataclass

import numpy as np
from numpy.typing import NDArray

from dualgrav.units import KMS_TO_PC_PER_MYR

Kick = Callable[[NDArray[np.float64]], NDArray[np.float64]]
"""A function from height in pc to velocity change in pc/Myr."""

Forcing = Callable[[NDArray[np.float64], float], NDArray[np.float64]]
"""A function from height in pc and time in Myr to acceleration in pc/Myr²."""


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


@dataclass(frozen=True)
class _SpiralForcing:
    """Callable holding the parameters of ``spiral_forcing``."""

    amplitude: float
    frequency: float
    scale_height: float
    phase: float
    ramp: float

    def __call__(self, z: NDArray[np.float64], t: float) -> NDArray[np.float64]:
        growth = np.sin(np.pi * t / (2 * self.ramp)) ** 2 if t < self.ramp else 1.0
        swing = growth * np.sin(self.frequency * t + self.phase)
        return -self.amplitude * swing * np.tanh(z / self.scale_height)


def spiral_forcing(
    amplitude_kms_per_myr: float,
    period: float,
    scale_height: float = 250.0,
    phase: float = 0.0,
    ramp: float = 0.0,
) -> Forcing:
    """Pull stars towards the plane and away from it in turn, as spiral arms might.

    A star that crosses an arm feels the extra mass there, and between arms it
    feels less than the average. In one dimension this is a repeating force that
    reverses sign across the plane. The acceleration is
    -amplitude * tanh(z / scale_height) * sin(2π t / period + phase).

    With the default height it has the same shape as the disc's own pull in
    ``DiscHaloPotential``. The model leaves out the arms' horizontal pull.

    Args:
        amplitude_kms_per_myr: Largest acceleration far from the plane, in
            km/s/Myr.
        period: Time between arms in Myr.
        scale_height: Height in pc over which the pull grows.
        phase: Phase at t = 0 in radians. With 0, the force starts from zero and
            first pulls towards the plane.
        ramp: Time in Myr over which the strength grows smoothly from zero, as
            sin²(π t / 2 ramp). With 0, the force has full strength at once.
    """
    return _SpiralForcing(
        amplitude=amplitude_kms_per_myr * KMS_TO_PC_PER_MYR,
        frequency=2 * np.pi / period,
        scale_height=scale_height,
        phase=phase,
        ramp=ramp,
    )
