"""Noise-free evolution of a disturbed population.

Stars do not collide, so the phase-space density f(z, v, t) is constant along
each orbit. The value at any point is found by tracing the orbit back to t = 0,
undoing the kick, and evaluating the starting distribution there. No particles
are sampled, so there is no random noise.
"""

from collections.abc import Sequence
from dataclasses import dataclass

import numpy as np
from numpy.typing import ArrayLike, NDArray

from dualgrav._kernels import trace_back_dischalo_forced_c
from dualgrav.disturbances import Forcing, Kick, _SpiralForcing
from dualgrav.dynamics import trace_back, trace_back_changing
from dualgrav.populations import isothermal
from dualgrav.potentials import DiscHaloPotential, Potential

VELOCITY_EDGE_LIMIT = 1e-6
"""Largest density at the ends of the velocity grid, as a fraction of its peak at
the same height and time. For a normal distribution, the stars left out then hold
about 4e-6 of ⟨v²⟩. The grid must reach 5.3σ, plus any mean velocity."""


@dataclass(frozen=True)
class Grid:
    """Numerical settings. The defaults reproduce the reference values.

    Attributes:
        v_max: Largest velocity in pc/Myr. The grid runs from -v_max to v_max.
            ``Snapshots`` raises an error if this cuts off part of a population.
        n_v: Number of velocities.
        dz: Height step in pc, used for gradients.
        dt: Time step in Myr.
        t_max: Last snapshot time in Myr.
        t_output: Time between snapshots in Myr. Must be a multiple of dt.
    """

    v_max: float = 240.0
    n_v: int = 2401
    dz: float = 2.0
    dt: float = 0.25
    t_max: float = 600.0
    t_output: float = 2.0

    def __post_init__(self) -> None:
        """Reject times that the time step cannot reach exactly."""
        for name, ratio in (
            ("t_output / dt", self.t_output / self.dt),
            ("t_max / t_output", self.t_max / self.t_output),
        ):
            if ratio < 1 or not np.isclose(ratio, round(ratio)):
                raise ValueError(f"{name} must be a whole number, not {ratio}")

    @property
    def velocities(self) -> NDArray[np.float64]:
        """Velocity grid in pc/Myr."""
        return np.linspace(-self.v_max, self.v_max, self.n_v)


@dataclass(frozen=True)
class Snapshots:
    """Phase-space density around chosen heights at a series of times.

    Attributes:
        f: Density with axes (time, height, offset, velocity). The three offsets
            are z - dz, z and z + dz.
        times: Snapshot times in Myr. The first is t = 0, just after the kick.
        heights: Heights in pc.
        velocities: Velocities in pc/Myr.
        dz: Height offset in pc.

    Raises:
        ValueError: If the velocity grid cuts off part of the population. Every
            estimator sums over velocity, so it would give a wrong answer.
    """

    f: NDArray[np.float64]
    times: NDArray[np.float64]
    heights: NDArray[np.float64]
    velocities: NDArray[np.float64]
    dz: float

    def __post_init__(self) -> None:
        """Reject velocity grids that are too narrow."""
        edge = np.maximum(self.f[..., 0], self.f[..., -1])
        peak = self.f.max(axis=-1)
        if np.any(edge > VELOCITY_EDGE_LIMIT * peak):
            worst = np.divide(edge, peak, out=np.zeros_like(peak), where=peak > 0).max()
            raise ValueError(
                f"the velocity grid ends at {self.velocities[-1]:g} pc/Myr, where the "
                f"density is still {worst:.1e} of its peak. The limit is "
                f"{VELOCITY_EDGE_LIMIT:g}. Use a larger Grid.v_max"
            )


def forcing_history(
    forcing: Forcing, heights: ArrayLike, times: NDArray[np.float64]
) -> NDArray[np.float64]:
    """Return a forcing's acceleration in pc/Myr², with axes (time, height).

    Add it to the potential's acceleration to get the total. Subtract it from a
    total to get the smooth part, without the spiral.
    """
    z = np.asarray(heights, dtype=float)
    return np.array([forcing(z, t) for t in times])


def simulate(
    sigma_kms: float,
    kick: Kick,
    potential: Potential,
    heights: Sequence[float] | NDArray[np.float64],
    grid: Grid | None = None,
    forcing: Forcing | None = None,
) -> Snapshots:
    """Kick an isothermal population at t = 0 and follow it.

    Args:
        sigma_kms: Velocity dispersion before the kick, in km/s.
        kick: Velocity change in pc/Myr as a function of height in pc.
        potential: Fixed potential. Stars do not feel each other's gravity.
        heights: Heights in pc at which to record the density.
        grid: Numerical settings.
        forcing: Extra acceleration from t = 0 onwards. Runs with one are much
            slower, because every output time needs its own backwards run.
    """
    grid = grid or Grid()
    z_centre = np.asarray(heights, dtype=float)
    offsets = grid.dz * np.array([-1.0, 0.0, 1.0])
    z, v = np.broadcast_arrays(
        (z_centre[:, None] + offsets)[..., None], grid.velocities
    )
    n_outputs = round(grid.t_max / grid.t_output)
    every = round(grid.t_output / grid.dt)
    times = np.arange(n_outputs + 1, dtype=float) * grid.t_output
    if isinstance(forcing, _SpiralForcing) and isinstance(potential, DiscHaloPotential):
        shape = (n_outputs + 1, *z.shape)
        z_all = np.broadcast_to(z, shape).copy()
        v_all = np.broadcast_to(v, shape).copy()
        trace_back_dischalo_forced_c(
            z_all,
            v_all,
            potential.surface_density,
            potential.scale_height,
            potential.halo_density,
            grid.dt,
            every,
            n_outputs,
            forcing.amplitude,
            forcing.frequency,
            1.0 / forcing.scale_height,
            forcing.phase,
            forcing.ramp,
        )
        f = isothermal(z_all, v_all - kick(z_all), sigma_kms, potential)
        return Snapshots(f, times, z_centre, grid.velocities, grid.dz)
    if forcing is None:
        origins = trace_back(z, v, potential, grid.dt, every, n_outputs)
    else:

        def acceleration(z: NDArray[np.float64], step: int) -> NDArray[np.float64]:
            return potential.acceleration(z) + forcing(z, step * grid.dt)

        origins = (
            trace_back_changing(z, v, acceleration, grid.dt, output * every)
            for output in range(n_outputs + 1)
        )
    f = np.empty((n_outputs + 1, *z.shape))
    for output, (z0, v0) in enumerate(origins):
        f[output] = isothermal(z0, v0 - kick(z0), sigma_kms, potential)
    return Snapshots(f, times, z_centre, grid.velocities, grid.dz)
