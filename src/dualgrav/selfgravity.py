"""A one-dimensional disc whose stars feel their own gravity.

In a fixed potential, a kicked disc swings around a mid-plane that stays put.
Real stars supply most of the gravity near the plane, so the mid-plane moves with
them. Here the disc's gravity follows its stars, and only the dark matter halo is
fixed.

The calculation has two stages:

1. Weighted particles move forwards in their own gravity, and the acceleration is
   stored at every step. In one dimension it depends only on the difference in
   mass above and below each height, so it is much less noisy than the density.
2. Orbits are traced back through the stored acceleration, as in
   ``simulation.simulate``. This gives a phase-space density with no particle
   noise of its own.

Both stages use the same leapfrog steps.
"""

from collections.abc import Sequence
from dataclasses import dataclass

import numpy as np
from numpy.typing import ArrayLike, NDArray

from dualgrav.disturbances import Forcing, Kick
from dualgrav.dynamics import trace_back_changing
from dualgrav.populations import COLD_SIGMA_KMS, HOT_SIGMA_KMS, isothermal
from dualgrav.simulation import Grid, Snapshots
from dualgrav.units import KMS_TO_PC_PER_MYR, G

SELF_GRAVITY_GRID = Grid(n_v=1201, dt=0.5, t_output=4.0)
"""Default numerical settings. Coarser than ``Grid()``, because every output time
needs its own backwards run when the potential changes."""


@dataclass(frozen=True)
class Table:
    """Evenly spaced heights, from -z_max to z_max, for storing the disc's gravity.

    Attributes:
        z_max: Largest height in pc. Nearly all the disc's mass must lie inside.
        n_z: Number of heights. Must be odd, so that the plane is included. A
            finer table follows particle noise more closely, which adds error.
    """

    z_max: float = 6000.0
    n_z: int = 2401

    def __post_init__(self) -> None:
        """Reject tables that miss the plane."""
        if self.n_z < 3 or self.n_z % 2 == 0:
            raise ValueError(f"n_z must be odd and at least 3, not {self.n_z}")

    @property
    def heights(self) -> NDArray[np.float64]:
        """Heights in pc."""
        return np.linspace(-self.z_max, self.z_max, self.n_z)

    @property
    def spacing(self) -> float:
        """Step between heights in pc."""
        return 2 * self.z_max / (self.n_z - 1)

    def locate(
        self, z: NDArray[np.float64]
    ) -> tuple[NDArray[np.intp], NDArray[np.float64]]:
        """Return the index below each height, and the fraction of a step above it.

        Heights outside the table are moved to its edge.
        """
        position = np.clip((z + self.z_max) / self.spacing, 0, self.n_z - 1)
        index = np.minimum(position.astype(np.intp), self.n_z - 2)
        return index, position - index

    def interpolate(
        self, values: NDArray[np.float64], z: NDArray[np.float64]
    ) -> NDArray[np.float64]:
        """Interpolate linearly, holding the edge values outside the table."""
        index, fraction = self.locate(z)
        lower = values[index]
        return lower + fraction * (values[index + 1] - lower)


def halo_acceleration(z: ArrayLike, halo_density: float) -> NDArray[np.float64]:
    """Return the acceleration in pc/Myr² from a halo of uniform density."""
    return -4 * np.pi * G * halo_density * np.asarray(z, dtype=float)


def disc_acceleration(mass: NDArray[np.float64]) -> NDArray[np.float64]:
    """Return the disc's acceleration in pc/Myr² at each height of a table.

    Each thin layer pulls with 2πG times its surface density, whatever its
    distance. The net pull is therefore set by the mass above minus the mass below.

    Args:
        mass: Surface density in M⊙/pc² assigned to each height.
    """
    below = np.cumsum(mass) - mass / 2
    return 2 * np.pi * G * (mass.sum() - 2 * below)


@dataclass(frozen=True)
class EquilibriumPotential:
    """The steady state that the disc starts from. Implements ``Potential``.

    Attributes:
        table: Heights at which the disc's gravity is stored.
        disc: Disc acceleration in pc/Myr² at those heights.
        disc_potential: Disc potential in pc²/Myr² at those heights.
        halo_density: Dark matter density in M⊙/pc³.
    """

    table: Table
    disc: NDArray[np.float64]
    disc_potential: NDArray[np.float64]
    halo_density: float

    def acceleration(self, z: ArrayLike) -> NDArray[np.float64]:
        """Return the vertical acceleration in pc/Myr² at height z in pc."""
        z = np.asarray(z, dtype=float)
        disc = self.table.interpolate(self.disc, z)
        return disc + halo_acceleration(z, self.halo_density)

    def potential(self, z: ArrayLike) -> NDArray[np.float64]:
        """Return the potential in pc²/Myr², which is zero at the plane."""
        z = np.asarray(z, dtype=float)
        disc = self.table.interpolate(self.disc_potential, z)
        # Outside the table there is no more disc mass, so its pull is constant.
        outside = np.maximum(np.abs(z) - self.table.z_max, 0)
        return (
            disc
            + abs(self.disc[0]) * outside
            + 2 * np.pi * G * self.halo_density * z**2
        )


@dataclass(frozen=True)
class SelfGravitatingDisc:
    """Isothermal populations that together supply the disc's gravity.

    Attributes:
        sigmas_kms: Velocity dispersion of each population in km/s.
        surface_densities: Surface density of each population in M⊙/pc².
        halo_density: Dark matter density in M⊙/pc³. The halo does not respond.
    """

    sigmas_kms: tuple[float, ...] = (COLD_SIGMA_KMS, HOT_SIGMA_KMS)
    surface_densities: tuple[float, ...] = (26.5, 26.5)
    halo_density: float = 0.0084

    def __post_init__(self) -> None:
        """Require one surface density for each dispersion."""
        if not self.sigmas_kms or len(self.sigmas_kms) != len(self.surface_densities):
            raise ValueError("give one surface density for each velocity dispersion")

    def equilibrium(self, table: Table | None = None) -> EquilibriumPotential:
        """Find the potential in which every population is steady.

        A steady isothermal population has density ∝ exp(-Φ/σ²), and Φ depends on
        the density. The two are updated in turn until they agree.
        """
        table = table or Table()
        z, step = table.heights, table.spacing
        halo = 2 * np.pi * G * self.halo_density * z**2
        sigmas = np.array(self.sigmas_kms) * KMS_TO_PC_PER_MYR
        mean_square = np.average(sigmas**2, weights=self.surface_densities)
        total = 2 * np.pi * G * sum(self.surface_densities)
        disc_potential = total * np.abs(z)
        for _ in range(1000):
            mass = np.zeros_like(z)
            for sigma, surface in zip(sigmas, self.surface_densities, strict=True):
                density = np.exp(-(disc_potential + halo) / sigma**2)
                mass += surface * density / density.sum()
            disc = disc_acceleration(mass)
            integral = np.cumsum((disc[1:] + disc[:-1]) / 2) * step
            updated = -np.concatenate([[0.0], integral])
            updated -= updated[table.n_z // 2]
            change = np.abs(updated - disc_potential).max()
            # Half steps stop the disc from alternating between thick and thin.
            disc_potential = (disc_potential + updated) / 2
            if change < 1e-10 * mean_square:
                return EquilibriumPotential(table, disc, updated, self.halo_density)
        raise RuntimeError("the equilibrium did not converge")


@dataclass(frozen=True)
class GravityHistory:
    """The disc's gravity at every time step.

    Attributes:
        table: Heights at which the disc's gravity is stored.
        disc: Disc acceleration in pc/Myr², with axes (step, height).
        dt: Time step in Myr. The first entry is just after the kick.
        halo_density: Dark matter density in M⊙/pc³.
        forcing: Outside force that acted on the disc, if any.
    """

    table: Table
    disc: NDArray[np.float64]
    dt: float
    halo_density: float
    forcing: Forcing | None = None

    def acceleration(self, z: ArrayLike, step: int) -> NDArray[np.float64]:
        """Return the total acceleration in pc/Myr² at heights z in pc."""
        z = np.asarray(z, dtype=float)
        disc = self.table.interpolate(self.disc[step], z)
        total = disc + halo_acceleration(z, self.halo_density)
        if self.forcing is not None:
            total += self.forcing(z, step * self.dt)
        return total


def _particles(
    sigma_kms: float,
    surface_density: float,
    potential: EquilibriumPotential,
    n_particles: int,
) -> tuple[NDArray[np.float64], NDArray[np.float64], NDArray[np.float64]]:
    """Place weighted particles evenly over phase space, with no random numbers.

    Each row of constant velocity is shifted by a different fraction of the height
    step, so particles do not line up in layers. Every particle has a partner at
    (-z, -v), so the disc starts exactly symmetric.

    Returns:
        Heights in pc, velocities in pc/Myr and surface densities in M⊙/pc².
    """
    sigma = sigma_kms * KMS_TO_PC_PER_MYR
    reach = 5.5  # in units of σ. The density there is below 1e-6 of its peak
    heights = potential.table.heights
    inside = potential.potential(heights) < (reach * sigma) ** 2 / 2
    z_max = heights[inside].max()
    n_z = round(np.sqrt(n_particles))
    n_v = round(n_particles / n_z / 2)
    row = np.arange(n_v)
    shift = (row * (np.sqrt(5) - 1) / 2) % 1
    z = (((np.arange(n_z) + shift[:, None]) / n_z * 2 - 1) * z_max).ravel()
    v = np.repeat((row + 0.5) / n_v * reach * sigma, n_z)
    weight = isothermal(z, v, sigma_kms, potential)
    weight *= surface_density / (2 * weight.sum())
    return np.append(z, -z), np.append(v, -v), np.append(weight, weight)


def evolve(
    disc: SelfGravitatingDisc,
    kick: Kick,
    dt: float,
    n_steps: int,
    table: Table | None = None,
    n_particles: int = 400_000,
    forcing: Forcing | None = None,
) -> GravityHistory:
    """Kick the disc at t = 0 and record how its gravity changes.

    Args:
        disc: The disc before the kick.
        kick: Velocity change in pc/Myr as a function of height in pc.
        dt: Time step in Myr.
        n_steps: Number of steps.
        table: Heights at which to store the gravity.
        n_particles: Approximate number of particles per population.
        forcing: Extra acceleration from outside the disc, from t = 0 onwards. The
            disc's own gravity responds to it.
    """
    table = table or Table()
    equilibrium = disc.equilibrium(table)
    populations = [
        _particles(sigma, surface, equilibrium, n_particles)
        for sigma, surface in zip(disc.sigmas_kms, disc.surface_densities, strict=True)
    ]
    z, v, weight = (np.concatenate(parts) for parts in zip(*populations, strict=True))
    v += kick(z)
    history = np.empty((n_steps + 1, table.n_z))
    for step in range(n_steps + 1):
        if step > 0:
            z += v * dt
        # Share each particle between the two nearest heights.
        index, fraction = table.locate(z)
        upper = np.bincount(index, weight * fraction, table.n_z)
        mass = np.bincount(index, weight, table.n_z) - upper
        mass[1:] += upper[:-1]
        gravity = history[step] = disc_acceleration(mass)
        lower = gravity[index]
        acceleration = lower + fraction * (gravity[index + 1] - lower)
        acceleration += halo_acceleration(z, disc.halo_density)
        if forcing is not None:
            acceleration += forcing(z, step * dt)
        # Velocities are half a step ahead of heights after the first step.
        v += acceleration * (dt / 2 if step == 0 else dt)
    return GravityHistory(table, history, dt, disc.halo_density, forcing)


@dataclass(frozen=True)
class SelfGravitatingRun:
    """Every population in one kicked disc.

    Attributes:
        snapshots: Phase-space density of each population, by dispersion in km/s.
        true_acceleration: Total acceleration in pc/Myr² at that moment, with axes
            (time, height). It changes as the disc moves, and includes any forcing.
    """

    snapshots: dict[float, Snapshots]
    true_acceleration: NDArray[np.float64]


def follow_populations(
    disc: SelfGravitatingDisc,
    kick: Kick,
    history: GravityHistory,
    heights: Sequence[float] | NDArray[np.float64],
    grid: Grid,
) -> SelfGravitatingRun:
    """Trace orbits back through a stored history to find every population.

    Args:
        disc: The disc before the kick. Must be the one that made the history.
        kick: The kick that made the history.
        history: The disc's gravity from ``evolve``, covering ``grid.t_max``. It
            includes any forcing.
        heights: Heights in pc at which to record the density.
        grid: Numerical settings. Its time step must be that of the history.
    """
    if grid.dt != history.dt:
        raise ValueError(f"the history has a step of {history.dt}, not {grid.dt}")
    every = round(grid.t_output / grid.dt)
    n_outputs = round(grid.t_max / grid.t_output)

    z_centre = np.asarray(heights, dtype=float)
    offsets = grid.dz * np.array([-1.0, 0.0, 1.0])
    shape = (n_outputs + 1, z_centre.size, 3, grid.n_v)
    z_all = np.broadcast_to((z_centre[:, None] + offsets)[..., None], shape).copy()
    v_all = np.broadcast_to(grid.velocities, shape).copy()
    # One output time at a time, so that the arrays fit in the processor's cache.
    for output in range(n_outputs + 1):
        z_all[output], v_all[output] = trace_back_changing(
            z_all[output], v_all[output], history.acceleration, grid.dt, output * every
        )

    equilibrium = disc.equilibrium(history.table)
    v_all -= kick(z_all)
    times = np.arange(n_outputs + 1, dtype=float) * grid.t_output
    snapshots = {
        sigma: Snapshots(
            isothermal(z_all, v_all, sigma, equilibrium),
            times,
            z_centre,
            grid.velocities,
            grid.dz,
        )
        for sigma in disc.sigmas_kms
    }
    truth = [history.acceleration(z_centre, i * every) for i in range(n_outputs + 1)]
    return SelfGravitatingRun(snapshots, np.array(truth))


def simulate_self_gravitating(
    disc: SelfGravitatingDisc,
    kick: Kick,
    heights: Sequence[float],
    grid: Grid | None = None,
    table: Table | None = None,
    n_particles: int = 400_000,
    forcing: Forcing | None = None,
) -> SelfGravitatingRun:
    """Kick a self-gravitating disc at t = 0 and follow its populations.

    Args:
        disc: The disc before the kick.
        kick: Velocity change in pc/Myr as a function of height in pc.
        heights: Heights in pc at which to record the density. They are fixed in
            space, and do not move with the disc.
        grid: Numerical settings. The default is ``SELF_GRAVITY_GRID``.
        table: Heights at which to store the disc's gravity.
        n_particles: Approximate number of particles per population.
        forcing: Extra acceleration from outside the disc, from t = 0 onwards.
    """
    grid = grid or SELF_GRAVITY_GRID
    n_steps = round(grid.t_max / grid.t_output) * round(grid.t_output / grid.dt)
    history = evolve(disc, kick, grid.dt, n_steps, table, n_particles, forcing)
    return follow_populations(disc, kick, history, heights, grid)
