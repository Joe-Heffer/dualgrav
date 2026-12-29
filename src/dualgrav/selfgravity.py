"""A one-dimensional disc whose stars feel their own gravity.

In a fixed potential, a kicked disc swings around a mid-plane that stays put.
Real stars supply most of the gravity near the plane, so the mid-plane moves with
them. Here the disc's gravity follows its stars, and only the dark matter halo is
fixed.

The calculation has two stages:

1. Particles of equal mass move forwards in their own gravity, and the acceleration is
   stored at every step. In one dimension it depends only on the difference in
   mass above and below each height, so it is much less noisy than the density.
2. Orbits are traced back through the stored acceleration, as in
   ``simulation.simulate``. This gives a phase-space density with no particle
   noise of its own.

Both stages use the same leapfrog steps.
"""

from collections.abc import Iterator, Sequence
from dataclasses import dataclass

import numpy as np
from numpy.typing import ArrayLike, NDArray

from dualgrav._kernels import evolve_particles_c, trace_back_history_c
from dualgrav.disturbances import Forcing, Kick, _SpiralForcing
from dualgrav.dynamics import trace_back_changing
from dualgrav.populations import COLD_SIGMA_KMS, HOT_SIGMA_KMS, isothermal
from dualgrav.simulation import Grid, Snapshots
from dualgrav.units import KMS_TO_PC_PER_MYR, G

_ForcingParams = tuple[int, float, float, float, float, float]


def _forcing_params(forcing: Forcing | None) -> _ForcingParams | None:
    """Return C kernel forcing parameters, or None for custom callables."""
    if forcing is None:
        return (0, 0.0, 0.0, 0.0, 0.0, 0.0)
    if isinstance(forcing, _SpiralForcing):
        return (
            1,
            forcing.amplitude,
            forcing.frequency,
            1.0 / forcing.scale_height,
            forcing.phase,
            forcing.ramp,
        )
    return None


SELF_GRAVITY_GRID = Grid(n_v=1201, dt=0.5, t_output=4.0)
"""Default numerical settings. Coarser than ``Grid()``, because every output time
needs its own backwards run when the potential changes."""

EDGE_LIMIT = 1e-4
"""Largest density at the ends of a height table, as a fraction of its peak. It is
also the largest fraction of the mass that may reach the ends during a run. A disc
of 53 M⊙/pc² that loses this much changes its pull by 0.00015 km/s/Myr, well below
the limit in docs/methods/convergence.md."""


@dataclass(frozen=True)
class Table:
    """Evenly spaced heights, from -z_max to z_max, for storing the disc's gravity.

    Attributes:
        z_max: Largest height in pc. Nearly all the disc's mass must lie inside.
            A ``ValueError`` is raised if it does not. See ``EDGE_LIMIT``.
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


def _check_reach(sigma_kms: float, potential: EquilibriumPotential) -> None:
    """Reject a height table that cuts off part of a population."""
    z_max = potential.table.z_max
    sigma = sigma_kms * KMS_TO_PC_PER_MYR
    edge = np.exp(-potential.potential(z_max) / sigma**2)
    if edge > EDGE_LIMIT:
        raise ValueError(
            f"the height table ends at {z_max:g} pc, where the density of the "
            f"{sigma_kms:g} km/s population is still {edge:.1e} of its peak. The "
            f"limit is {EDGE_LIMIT:g}. Use a larger Table.z_max"
        )


@dataclass(frozen=True)
class SelfGravitatingDisc:
    """Isothermal populations that together supply the disc's gravity.

    Attributes:
        sigmas_kms: Velocity dispersion of each population in km/s.
        surface_densities: Surface density of each population in M⊙/pc².
        halo_density: Dark matter density in M⊙/pc³. The halo does not respond.
        tracer_sigmas_kms: Dispersions of further populations, too small to add any
            gravity. They start steady in the same potential and get the same kick.
    """

    sigmas_kms: tuple[float, ...] = (COLD_SIGMA_KMS, HOT_SIGMA_KMS)
    surface_densities: tuple[float, ...] = (26.5, 26.5)
    halo_density: float = 0.0084
    tracer_sigmas_kms: tuple[float, ...] = ()

    def __post_init__(self) -> None:
        """Require one surface density for each dispersion, and no repeats."""
        if not self.sigmas_kms or len(self.sigmas_kms) != len(self.surface_densities):
            raise ValueError("give one surface density for each velocity dispersion")
        if set(self.tracer_sigmas_kms) & set(self.sigmas_kms):
            raise ValueError("a tracer has the same dispersion as part of the disc")

    @property
    def followed_kms(self) -> tuple[float, ...]:
        """Dispersion of every population in km/s, with the tracers last."""
        return self.sigmas_kms + self.tracer_sigmas_kms

    def equilibrium(self, table: Table | None = None) -> EquilibriumPotential:
        """Find the potential in which every population is steady.

        A steady isothermal population has density ∝ exp(-Φ/σ²), and Φ depends on
        the density. The two are updated in turn until they agree.

        Raises:
            ValueError: If the table is too short to hold every population.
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
                result = EquilibriumPotential(table, disc, updated, self.halo_density)
                for sigma_kms in self.followed_kms:
                    _check_reach(sigma_kms, result)
                return result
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


def _quantiles(
    x: NDArray[np.float64], density: NDArray[np.float64], share: NDArray[np.float64]
) -> NDArray[np.float64]:
    """Return the points that have the given shares of a distribution below them."""
    cumulative = np.concatenate([[0.0], np.cumsum((density[1:] + density[:-1]) / 2)])
    return np.interp(share, cumulative / cumulative[-1], x)


def _particles(
    sigma_kms: float,
    surface_density: float,
    potential: EquilibriumPotential,
    n_particles: int,
) -> tuple[NDArray[np.float64], NDArray[np.float64], NDArray[np.float64]]:
    """Place particles of equal mass in the steady state, with no random numbers.

    In an isothermal population, height and velocity are independent. Evenly spaced
    points in a unit square are therefore turned into heights and velocities by
    inverting the two cumulative distributions. The points form a golden-ratio
    lattice, which leaves no large gaps. Every particle has a partner at (-z, -v),
    so the disc starts exactly symmetric.

    Returns:
        Heights in pc, velocities in pc/Myr and surface densities in M⊙/pc².
    """
    _check_reach(sigma_kms, potential)
    sigma = sigma_kms * KMS_TO_PC_PER_MYR
    pairs = round(n_particles / 2)
    row = np.arange(pairs) + 0.5
    # Only cover heights that hold stars, so that the fine grid is not wasted.
    heights = potential.table.heights
    inside = potential.potential(heights) < 40 * sigma**2
    z_grid = np.linspace(-1, 1, 40_001) * heights[inside].max()
    v_grid = np.linspace(0, 9 * sigma, 40_001)
    z_density = np.exp(-potential.potential(z_grid) / sigma**2)
    v_density = np.exp(-(v_grid**2) / (2 * sigma**2))
    z = _quantiles(z_grid, z_density, row / pairs)
    v = _quantiles(v_grid, v_density, row * (np.sqrt(5) - 1) / 2 % 1)
    weight = np.full(2 * pairs, surface_density / (2 * pairs))
    return np.append(z, -z), np.append(v, -v), weight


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

    Raises:
        ValueError: If the table is too short for the disc, at the start or later.
    """
    table = table or Table()
    equilibrium = disc.equilibrium(table)
    populations = [
        _particles(sigma, surface, equilibrium, n_particles)
        for sigma, surface in zip(disc.sigmas_kms, disc.surface_densities, strict=True)
    ]
    z, v, weight = (np.concatenate(parts) for parts in zip(*populations, strict=True))
    v += kick(z)
    return evolve_particles(
        z, v, weight, disc.halo_density, dt, n_steps, table, forcing
    )


def evolve_particles(
    z: NDArray[np.float64],
    v: NDArray[np.float64],
    weight: NDArray[np.float64],
    halo_density: float,
    dt: float,
    n_steps: int,
    table: Table | None = None,
    forcing: Forcing | None = None,
) -> GravityHistory:
    """Move particles in their own gravity and a fixed halo, and record the gravity.

    Args:
        z: Starting heights in pc.
        v: Starting velocities in pc/Myr.
        weight: Surface density in M⊙/pc² of each particle.
        halo_density: Dark matter density in M⊙/pc³.
        dt: Time step in Myr.
        n_steps: Number of steps.
        table: Heights at which to store the gravity.
        forcing: Extra acceleration from outside the disc, from t = 0 onwards.

    Raises:
        ValueError: If too much of the mass reaches the ends of the table.
    """
    table = table or Table()
    z = np.array(z, dtype=float, copy=True, order="C")
    v = np.array(v, dtype=float, copy=True, order="C")
    weight_arr = np.ascontiguousarray(weight, dtype=float)
    total = weight_arr.sum()
    history = np.empty((n_steps + 1, table.n_z))
    params = _forcing_params(forcing)
    if params is not None and z.shape == v.shape and z.shape == weight_arr.shape:
        bad_step = evolve_particles_c(
            z,
            v,
            weight_arr,
            history,
            halo_density,
            dt,
            n_steps,
            table.z_max,
            EDGE_LIMIT,
            *params,
        )
        if bad_step > 0:
            index, fraction = table.locate(z)
            upper = np.bincount(index, weight_arr * fraction, table.n_z)
            mass = np.bincount(index, weight_arr, table.n_z) - upper
            mass[1:] += upper[:-1]
            lost = (mass[0] + mass[-1]) / total
            elapsed = (bad_step - 1) * dt
            raise ValueError(
                f"{lost:.1e} of the disc's mass reached the ends of the height table "
                f"at {table.z_max:g} pc after {elapsed:g} Myr. The limit is "
                f"{EDGE_LIMIT:g}. Use a larger Table.z_max"
            )
        return GravityHistory(table, history, dt, halo_density, forcing)
    for step in range(n_steps + 1):
        if step > 0:
            z += v * dt
        # Share each particle between the two nearest heights.
        index, fraction = table.locate(z)
        upper = np.bincount(index, weight_arr * fraction, table.n_z)
        mass = np.bincount(index, weight_arr, table.n_z) - upper
        mass[1:] += upper[:-1]
        # Stars past the ends are counted there. That is exact for the pull on
        # stars inside, but wrong for the stars that have left.
        lost = (mass[0] + mass[-1]) / total
        if lost > EDGE_LIMIT:
            raise ValueError(
                f"{lost:.1e} of the disc's mass reached the ends of the height table "
                f"at {table.z_max:g} pc after {step * dt:g} Myr. The limit is "
                f"{EDGE_LIMIT:g}. Use a larger Table.z_max"
            )
        gravity = history[step] = disc_acceleration(mass)
        lower = gravity[index]
        acceleration = lower + fraction * (gravity[index + 1] - lower)
        acceleration += halo_acceleration(z, halo_density)
        if forcing is not None:
            acceleration += forcing(z, step * dt)
        # Velocities are half a step ahead of heights after the first step.
        v += acceleration * (dt / 2 if step == 0 else dt)
    return GravityHistory(table, history, dt, halo_density, forcing)


def follow_particles(
    z: NDArray[np.float64],
    v: NDArray[np.float64],
    history: GravityHistory,
    steps_per_output: int,
) -> Iterator[tuple[NDArray[np.float64], NDArray[np.float64]]]:
    """Move particles that add no gravity forwards through a stored history.

    Yields:
        Heights in pc and velocities in pc/Myr at step 0, and then after every
        ``steps_per_output`` steps, up to the end of the history.
    """
    z, v = z.copy(), v.copy()
    pull = history.acceleration(z, 0)
    yield z.copy(), v.copy()
    for step in range(1, len(history.disc)):
        v += pull * history.dt / 2
        z += v * history.dt
        pull = history.acceleration(z, step)
        v += pull * history.dt / 2
        if step % steps_per_output == 0:
            yield z.copy(), v.copy()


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
    params = _forcing_params(history.forcing)
    if params is not None:
        trace_back_history_c(
            z_all,
            v_all,
            np.ascontiguousarray(history.disc, dtype=float),
            history.halo_density,
            grid.dt,
            every,
            n_outputs,
            history.table.z_max,
            *params,
        )
    else:
        for output in range(n_outputs + 1):
            z_all[output], v_all[output] = trace_back_changing(
                z_all[output],
                v_all[output],
                history.acceleration,
                grid.dt,
                output * every,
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
        for sigma in disc.followed_kms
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
