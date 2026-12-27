"""Orbits in a fixed potential, integrated with the leapfrog method."""

from collections.abc import Iterator

import numpy as np
from numpy.typing import ArrayLike, NDArray

from dualgrav.potentials import Potential


def leapfrog(
    z: ArrayLike, v: ArrayLike, potential: Potential, dt: float, n_steps: int
) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    """Move stars along their orbits.

    Leapfrog is reversible in time, and its energy error does not build up.

    Args:
        z: Heights in pc.
        v: Vertical velocities in pc/Myr.
        potential: Fixed potential to move in.
        dt: Time step in Myr. A negative value runs backwards in time.
        n_steps: Number of steps.

    Returns:
        New heights in pc and velocities in pc/Myr.
    """
    z = np.array(z, dtype=float)
    v = np.array(v, dtype=float)
    for _ in range(n_steps):
        v += potential.acceleration(z) * dt / 2
        z += v * dt
        v += potential.acceleration(z) * dt / 2
    return z, v


def trace_back(
    z: ArrayLike,
    v: ArrayLike,
    potential: Potential,
    dt: float,
    steps_per_output: int,
    n_outputs: int,
) -> Iterator[tuple[NDArray[np.float64], NDArray[np.float64]]]:
    """Find where stars seen at (z, v) were at t = 0.

    In a fixed potential, tracing back from time t depends only on t. One
    backwards run therefore serves every output time.

    Yields:
        Heights in pc and velocities in pc/Myr at t = 0, for observation times
        of 0, 1, 2, ... output intervals, up to and including ``n_outputs``.
    """
    z = np.array(z, dtype=float)
    v = np.array(v, dtype=float)
    yield z, v
    for _ in range(n_outputs):
        z, v = leapfrog(z, v, potential, -dt, steps_per_output)
        yield z, v
