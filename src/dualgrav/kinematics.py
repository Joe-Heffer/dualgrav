"""Velocities of real stars from Gaia measurements.

Gaia measures motion along the line of sight as a Doppler shift, and motion
across the sky as an angle per year. A distance turns the angle into a speed.
The vertical velocity is the part of the total that points out of the plane. The
Galactocentric radial velocity is the part that points away from the centre of the
Galaxy, and is needed only for the tilt term.
"""

from collections.abc import Mapping

import numpy as np
from numpy.typing import NDArray

SUN_VERTICAL_VELOCITY_KMS = 7.25
"""Vertical velocity of the Sun, from Schönrich, Binney and Dehnen (2010)."""

MAS_PER_YEAR_TO_KMS = 4.74047
"""Speed in km/s of a star at 1 kpc that moves by 1 mas per year."""

SUN_RADIUS_PC = 8200.0
"""Distance from the Sun to the centre of the Galaxy."""

SUN_HEIGHT_PC = 20.8
"""Height of the Sun above the plane, as fixed in docs/methods/sample.md."""

ROTATION_KMS = 230.0
SUN_HORIZONTAL_KMS = (11.1, 12.24)
"""Rounded Galactic values. The Sun's motion is parallel to the plane, towards the
centre and along rotation, relative to a circular orbit. They set the horizontal
motions of mock stars, and convert those of real stars. An error in them adds a
nearly constant velocity in a small region, so it hardly changes a dispersion or a
cross term."""

# North Galactic pole in Gaia's coordinates, in degrees.
_POLE_RA, _POLE_DEC = 192.85948, 27.12825
_CENTRE_RA, _CENTRE_DEC = 266.40499, -28.93617


def _direction(ra_deg: float, dec_deg: float) -> NDArray[np.float64]:
    """Unit vector towards one point on the sky, in Gaia's coordinates."""
    ra, dec = np.radians([ra_deg, dec_deg])
    return np.array([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)])


_TO_CENTRE, _TO_POLE = (
    _direction(_CENTRE_RA, _CENTRE_DEC),
    _direction(_POLE_RA, _POLE_DEC),
)
# The published directions are rounded, and are about 1e-7 from a right angle. Move
# the centre by that much, so that the axes are an exact rotation.
_TO_CENTRE = _TO_CENTRE - (_TO_CENTRE @ _TO_POLE) * _TO_POLE
_TO_CENTRE /= np.linalg.norm(_TO_CENTRE)
GALACTIC_AXES = np.array([_TO_CENTRE, np.cross(_TO_POLE, _TO_CENTRE), _TO_POLE])
"""Axes of Galactic coordinates in Gaia's coordinates. The rows point towards the
Galactic centre, along rotation, and to the north Galactic pole."""

_TILT_SIN = SUN_HEIGHT_PC / SUN_RADIUS_PC
_TILT_COS = np.sqrt(1 - _TILT_SIN**2)
PLANE_TILT = np.array(
    [[_TILT_COS, 0.0, _TILT_SIN], [0.0, 1.0, 0.0], [-_TILT_SIN, 0.0, _TILT_COS]]
)
"""Rotation from Galactic coordinates to axes parallel and normal to the plane.

Galactic latitude zero points from the Sun to the Galactic centre. The Sun is above
the plane, so that line runs down into it, at an angle of arcsin(height / distance)
or 0.15°. This is the rotation in ``astropy.coordinates.Galactocentric``."""

PLANE_AXES = PLANE_TILT @ GALACTIC_AXES
"""Axes of the plane in Gaia's coordinates. The rows point towards the centre and
along rotation, both parallel to the plane, and along its northern normal."""

SUN_PLANAR_RADIUS_PC = SUN_RADIUS_PC * _TILT_COS
"""Distance from the Sun to the centre, measured along the plane."""

_NORMAL_RA = np.degrees(np.arctan2(PLANE_AXES[2, 1], PLANE_AXES[2, 0]))
_NORMAL_DEC = np.degrees(
    np.arctan2(PLANE_AXES[2, 2], np.hypot(PLANE_AXES[2, 0], PLANE_AXES[2, 1]))
)


def _normal_components(
    ra_deg: NDArray[np.float64], dec_deg: NDArray[np.float64]
) -> tuple[NDArray[np.float64], NDArray[np.float64], NDArray[np.float64]]:
    """Return the parts of three unit vectors that point out of the plane.

    The vectors at each star point away from the Sun, along increasing right
    ascension, and along increasing declination.
    """
    dec, normal_dec = np.radians(dec_deg), np.radians(_NORMAL_DEC)
    offset = np.radians(np.asarray(ra_deg) - _NORMAL_RA)
    away = np.sin(dec) * np.sin(normal_dec) + np.cos(dec) * np.cos(normal_dec) * np.cos(
        offset
    )
    along_ra = -np.cos(normal_dec) * np.sin(offset)
    along_dec = np.cos(dec) * np.sin(normal_dec) - np.sin(dec) * np.cos(
        normal_dec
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
    away, along_ra, along_dec = _normal_components(ra_deg, dec_deg)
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
    away, along_ra, along_dec = _normal_components(ra_deg, dec_deg)
    scale = MAS_PER_YEAR_TO_KMS / parallax
    across = scale * (pmra * along_ra + pmdec * along_dec)
    return (
        (away * radial_velocity_error) ** 2
        + (scale * along_ra * pmra_error) ** 2
        + (scale * along_dec * pmdec_error) ** 2
        + (across * parallax_error / parallax) ** 2
    )


def galactocentric_motion(
    ra_deg: NDArray[np.float64],
    dec_deg: NDArray[np.float64],
    parallax: NDArray[np.float64],
    pmra: NDArray[np.float64],
    pmdec: NDArray[np.float64],
    radial_velocity: NDArray[np.float64],
) -> dict[str, NDArray[np.float64]]:
    """Position and velocity about the centre of the Galaxy.

    The arguments are those of ``vertical_velocity``.

    Returns:
        ``radius`` in pc along the plane, ``azimuth`` in radians from the direction
        of the Sun towards rotation, and ``v_radius`` and ``v_z`` in km/s.
        ``v_radius`` is positive away from the centre.
    """
    ra, dec = np.radians(ra_deg), np.radians(dec_deg)
    zero = np.zeros_like(ra)
    away = np.stack([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)])
    along_ra = np.stack([-np.sin(ra), np.cos(ra), zero])
    along_dec = np.stack(
        [-np.sin(dec) * np.cos(ra), -np.sin(dec) * np.sin(ra), np.cos(dec)]
    )
    scale = MAS_PER_YEAR_TO_KMS / np.asarray(parallax)
    x, y, _ = PLANE_AXES @ away * 1000 / parallax
    towards_centre, along_rotation, up = PLANE_AXES @ (
        away * radial_velocity + scale * (along_ra * pmra + along_dec * pmdec)
    )
    towards_centre = towards_centre + SUN_HORIZONTAL_KMS[0]
    along_rotation = along_rotation + ROTATION_KMS + SUN_HORIZONTAL_KMS[1]
    inward = SUN_PLANAR_RADIUS_PC - x
    radius = np.hypot(inward, y)
    return {
        "radius": radius,
        "azimuth": np.arctan2(y, inward),
        "v_radius": (along_rotation * y - towards_centre * inward) / radius,
        "v_z": up + SUN_VERTICAL_VELOCITY_KMS,
    }


def radial_noise(
    stars: Mapping[str, NDArray[np.float64]],
) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    """Effect of measurement errors on the radial velocity, in (km/s)².

    One wrong parallax changes both velocities of a star, so errors alone can make
    radial and vertical motion look coupled. This is the first-order result. As in
    ``vertical_velocity_variance``, the errors are treated as independent.

    Args:
        stars: The arguments of ``galactocentric_motion`` by name, with ``ra`` and
            ``dec`` for the position, and an ``_error`` for each measurement.

    Returns:
        The variance of ``v_radius``, and its covariance with ``v_z``.
    """
    position = (stars["ra"], stars["dec"])
    names = ("parallax", "pmra", "pmdec", "radial_velocity")
    variance = np.zeros_like(stars["parallax"])
    covariance = np.zeros_like(variance)
    for changed in names:
        moved = [
            galactocentric_motion(
                *position,
                *(
                    stars[name] + (sign * stars[f"{name}_error"] * (name == changed))
                    for name in names
                ),
            )
            for sign in (1, -1)
        ]
        radial, vertical = (
            (moved[0][name] - moved[1][name]) / 2 for name in ("v_radius", "v_z")
        )
        variance += radial**2
        covariance += radial * vertical
    return variance, covariance
