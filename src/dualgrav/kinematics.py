"""Vertical velocities of real stars from Gaia measurements.

Gaia measures motion along the line of sight as a Doppler shift, and motion
across the sky as an angle per year. A distance turns the angle into a speed.
The vertical velocity is the part of the total that points out of the plane.
"""

import numpy as np
from numpy.typing import NDArray

SUN_VERTICAL_VELOCITY_KMS = 7.25
"""Vertical velocity of the Sun, from Schönrich, Binney and Dehnen (2010)."""

MAS_PER_YEAR_TO_KMS = 4.74047
"""Speed in km/s of a star at 1 kpc that moves by 1 mas per year."""

# North Galactic pole in Gaia's coordinates, in degrees.
_POLE_RA, _POLE_DEC = 192.85948, 27.12825


def _pole_components(
    ra_deg: NDArray[np.float64], dec_deg: NDArray[np.float64]
) -> tuple[NDArray[np.float64], NDArray[np.float64], NDArray[np.float64]]:
    """Return the parts of three unit vectors that point out of the plane.

    The vectors at each star point away from the Sun, along increasing right
    ascension, and along increasing declination.
    """
    dec, pole_dec = np.radians(dec_deg), np.radians(_POLE_DEC)
    offset = np.radians(np.asarray(ra_deg) - _POLE_RA)
    away = np.sin(dec) * np.sin(pole_dec) + np.cos(dec) * np.cos(pole_dec) * np.cos(
        offset
    )
    along_ra = -np.cos(pole_dec) * np.sin(offset)
    along_dec = np.cos(dec) * np.sin(pole_dec) - np.sin(dec) * np.cos(
        pole_dec
    ) * np.cos(offset)
    return away, along_ra, along_dec


def vertical_velocity(
    ra_deg: NDArray[np.float64],
    dec_deg: NDArray[np.float64],
    parallax: NDArray[np.float64],
    pmra: NDArray[np.float64],
    pmdec: NDArray[np.float64],
    radial_velocity: NDArray[np.float64],
) -> NDArray[np.float64]:
    """Vertical velocity relative to the Galactic plane, in km/s.

    Args:
        ra_deg: Right ascension in degrees.
        dec_deg: Declination in degrees.
        parallax: Corrected parallax in mas. The distance is its inverse.
        pmra: Proper motion in right ascension, including the cos(dec) factor,
            in mas/yr.
        pmdec: Proper motion in declination, in mas/yr.
        radial_velocity: Velocity away from the Sun in km/s.
    """
    away, along_ra, along_dec = _pole_components(ra_deg, dec_deg)
    across = MAS_PER_YEAR_TO_KMS / parallax * (pmra * along_ra + pmdec * along_dec)
    return radial_velocity * away + across + SUN_VERTICAL_VELOCITY_KMS


def vertical_velocity_variance(
    ra_deg: NDArray[np.float64],
    dec_deg: NDArray[np.float64],
    parallax: NDArray[np.float64],
    pmra: NDArray[np.float64],
    pmdec: NDArray[np.float64],
    parallax_error: NDArray[np.float64],
    pmra_error: NDArray[np.float64],
    pmdec_error: NDArray[np.float64],
    radial_velocity_error: NDArray[np.float64],
) -> NDArray[np.float64]:
    """Variance of ``vertical_velocity`` from measurement errors, in (km/s)².

    This is the first-order result. It treats the errors as independent, and
    leaves out the errors in the Sun's velocity and in the zero point.
    """
    away, along_ra, along_dec = _pole_components(ra_deg, dec_deg)
    scale = MAS_PER_YEAR_TO_KMS / parallax
    across = scale * (pmra * along_ra + pmdec * along_dec)
    return (
        (away * radial_velocity_error) ** 2
        + (scale * along_ra * pmra_error) ** 2
        + (scale * along_dec * pmdec_error) ** 2
        + (across * parallax_error / parallax) ** 2
    )
