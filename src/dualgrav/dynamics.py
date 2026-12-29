"""Orbits in fixed and changing gravity, integrated with the leapfrog method."""

from collections.abc import Callable, Iterator

import numpy as np
from numpy.typing import ArrayLike, NDArray

from dualgrav._kernels import leapfrog_dischalo_c
from dualgrav.potentials import DiscHaloPotential, Potential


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
    z = np.array(z, dtype=float, order="C")
    v = np.array(v, dtype=float, order="C")
    if n_steps <= 0:
        return z, v
    if isinstance(potential, DiscHaloPotential) and z.shape == v.shape and z.size > 0:
        leapfrog_dischalo_c(
            z,
            v,
            potential.surface_density,
            potential.scale_height,
            potential.halo_density,
            dt,
            n_steps,
        )
        return z, v
    half_dt = dt / 2
    pull = potential.acceleration(z)
    for _ in range(n_steps):
        v += pull * half_dt
        z += v * dt
        pull = potential.acceleration(z)
        v += pull * half_dt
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
    z = np.array(z, dtype=float, order="C")
    v = np.array(v, dtype=float, order="C")
    if isinstance(potential, DiscHaloPotential) and z.shape == v.shape and z.size > 0:
        yield z.copy(), v.copy()
        for _ in range(n_outputs):
            leapfrog_dischalo_c(
                z,
                v,
                potential.surface_density,
                potential.scale_height,
                potential.halo_density,
                -dt,
                steps_per_output,
            )
            yield z.copy(), v.copy()
        return
    half_dt = -dt / 2
    pull = potential.acceleration(z)
    yield z.copy(), v.copy()
    for _ in range(n_outputs):
        for _ in range(steps_per_output):
            v += pull * half_dt
            z -= v * dt
            pull = potential.acceleration(z)
            v += pull * half_dt
        yield z.copy(), v.copy()


def trace_back_changing(
    z: ArrayLike,
    v: ArrayLike,
    acceleration: Callable[[NDArray[np.float64], int], NDArray[np.float64]],
    dt: float,
    n_steps: int,
) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    """Find where stars seen at (z, v) were at t = 0, when gravity changes.

    The path back depends on the time of observation as well as its length. Every
    output time therefore needs its own run, unlike ``trace_back``.

    Args:
        z: Heights in pc.
        v: Vertical velocities in pc/Myr.
        acceleration: Function from height in pc and step number to acceleration
            in pc/Myr². Step 0 is t = 0.
        dt: Time step in Myr. Must be positive.
        n_steps: Number of steps between t = 0 and the observation.

    Returns:
        Heights in pc and velocities in pc/Myr at t = 0.
    """
    z = np.array(z, dtype=float)
    v = np.array(v, dtype=float)
    pull = acceleration(z, n_steps)
    for step in range(n_steps, 0, -1):
        v -= pull * dt / 2
        z -= v * dt
        pull = acceleration(z, step - 1)
        v -= pull * dt / 2
    return z, v
