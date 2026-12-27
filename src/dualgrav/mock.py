"""Mock star samples with a known acceleration.

Stars are drawn at random from the toy model, kicked and moved along their
orbits. Unlike ``simulation``, which gives the smooth density, this gives a
finite list of stars with sampling noise, as a survey would. There are no
selection effects. ``observe`` turns the stars into Gaia measurements, with
measurement errors, so that they can go through the same code as real stars.
"""

from dataclasses import dataclass

import numpy as np
from numpy.typing import NDArray

from dualgrav.disturbances import Kick
from dualgrav.dynamics import leapfrog
from dualgrav.kinematics import MAS_PER_YEAR_TO_KMS, SUN_VERTICAL_VELOCITY_KMS
from dualgrav.potentials import Potential
from dualgrav.sample import LONGITUDE_RANGE, PLANAR_DISTANCE_RANGE_PC, SUN_HEIGHT_PC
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


@dataclass(frozen=True)
class MeasurementErrors:
    """Standard deviations of the Gaussian errors added to mock measurements.

    Attributes:
        parallax: In mas.
        proper_motion: In mas/yr, for each of the two directions.
        radial_velocity: In km/s.
    """

    parallax: float = 0.0
    proper_motion: float = 0.0
    radial_velocity: float = 0.0


# Axes of Galactic coordinates in Gaia's coordinates: rows point towards the
# Galactic centre, along rotation, and to the north Galactic pole.
_CENTRE_RA, _CENTRE_DEC = np.radians([266.40499, -28.93617])
_POLE_RA, _POLE_DEC = np.radians([192.85948, 27.12825])
_TO_CENTRE, _TO_POLE = (
    np.array([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)])
    for ra, dec in ((_CENTRE_RA, _CENTRE_DEC), (_POLE_RA, _POLE_DEC))
)
_GALACTIC_AXES = np.array([_TO_CENTRE, np.cross(_TO_POLE, _TO_CENTRE), _TO_POLE])

SUN_RADIUS_PC = 8200.0
ROTATION_KMS = 230.0
SUN_HORIZONTAL_KMS = (11.1, 12.24)
"""Rounded Galactic values. They only set the horizontal motions of mock stars,
which should have no effect on vertical results unless distances are wrong."""


def observe(
    stars: Stars,
    horizontal_sigma_kms: float,
    errors: MeasurementErrors,
    rng: np.random.Generator,
    planar_range_pc: tuple[float, float] = PLANAR_DISTANCE_RANGE_PC,
) -> dict[str, NDArray[np.float64]]:
    """Place stars in the development slice and measure them as Gaia would.

    Stars are spread evenly over the area of the slice between two distances
    along the plane, whatever their height. They circle the Galaxy at one speed,
    with random horizontal motions added.

    Args:
        stars: Heights and vertical velocities.
        horizontal_sigma_kms: Spread of each horizontal velocity in km/s.
        errors: Measurement errors to add.
        rng: Source of random numbers.
        planar_range_pc: Smallest and largest distance along the plane. Use a
            wider range than the sample, so that errors move stars both in and out.

    Returns:
        Gaia-like columns, in Gaia units. ``parallax`` needs no zero point.
    """
    n = stars.z.size
    longitude = np.radians(rng.uniform(*LONGITUDE_RANGE, n))
    nearest, farthest = planar_range_pc
    distance = np.sqrt(rng.uniform(nearest**2, farthest**2, n))
    x, y = distance * np.cos(longitude), distance * np.sin(longitude)
    position = np.column_stack([x, y, stars.z - SUN_HEIGHT_PC])
    # Circular motion about the Galactic centre, seen from the moving Sun.
    radius = np.hypot(SUN_RADIUS_PC - x, y)
    motion = np.column_stack(
        [
            ROTATION_KMS * y / radius - SUN_HORIZONTAL_KMS[0],
            ROTATION_KMS * ((SUN_RADIUS_PC - x) / radius - 1) - SUN_HORIZONTAL_KMS[1],
            stars.v / KMS_TO_PC_PER_MYR - SUN_VERTICAL_VELOCITY_KMS,
        ]
    )
    motion[:, :2] += rng.normal(0.0, horizontal_sigma_kms, (n, 2))

    position, motion = position @ _GALACTIC_AXES, motion @ _GALACTIC_AXES
    range_pc = np.linalg.norm(position, axis=1)
    away = position / range_pc[:, None]
    ra, dec = np.arctan2(away[:, 1], away[:, 0]), np.arcsin(away[:, 2])
    along_ra = np.column_stack([-np.sin(ra), np.cos(ra), np.zeros(n)])
    along_dec = np.cross(away, along_ra)
    parallax = 1000 / range_pc

    def noisy(values: NDArray[np.float64], sigma: float) -> NDArray[np.float64]:
        return values + rng.normal(0.0, sigma, n)

    def across(direction: NDArray[np.float64]) -> NDArray[np.float64]:
        return (motion * direction).sum(axis=1) * parallax / MAS_PER_YEAR_TO_KMS

    return {
        "ra": np.degrees(ra) % 360,
        "dec": np.degrees(dec),
        "l": np.degrees(longitude),
        "b": np.degrees(np.arcsin((stars.z - SUN_HEIGHT_PC) / range_pc)),
        "parallax": noisy(parallax, errors.parallax),
        "pmra": noisy(across(along_ra), errors.proper_motion),
        "pmdec": noisy(across(along_dec), errors.proper_motion),
        "radial_velocity": noisy((motion * away).sum(axis=1), errors.radial_velocity),
        "parallax_error": np.full(n, errors.parallax),
        "pmra_error": np.full(n, errors.proper_motion),
        "pmdec_error": np.full(n, errors.proper_motion),
        "radial_velocity_error": np.full(n, errors.radial_velocity),
    }
