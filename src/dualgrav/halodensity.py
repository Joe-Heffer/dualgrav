"""Turn an error in the vertical pull into an error in local dark matter density.

In one dimension, the pull at height z comes from all the matter between -z and z.
Take the visible matter as known, and the halo as having the same density at every
height. Whatever pull is left over is then read as dark matter. The method is set
out in docs/methods/dark-matter-error.md.
"""

import numpy as np
from numpy.typing import ArrayLike, NDArray

from dualgrav.units import G


def halo_density_error(
    acceleration_error: ArrayLike, height: ArrayLike
) -> NDArray[np.float64]:
    """Return the error in halo density, in M⊙/pc³, from an error in acceleration.

    It is ``-Δa / (4πGz)``, with the visible matter held fixed. A pull towards the
    plane that is estimated too strong gives a density that is too high, so the
    result is positive.

    Args:
        acceleration_error: Estimate minus true acceleration, in pc/Myr². Negative
            values point down.
        height: Height above the plane in pc. Negative values are below it.
    """
    z = np.asarray(height, dtype=float)
    if np.any(z == 0.0):
        raise ValueError("the halo has no pull at the plane, so height cannot be 0")
    return -np.asarray(acceleration_error, dtype=float) / (4 * np.pi * G * z)


def visible_matter_density_error(
    surface_density_error: ArrayLike, height: ArrayLike, scale_height: float
) -> NDArray[np.float64]:
    """Return the size of the halo density error from error in the visible matter.

    The error in the whole surface density is shared out in proportion to the
    matter, which has a sech² profile. Only the part between -z and z pulls at z,
    and the halo has ``2ρz`` there. Too much visible matter leaves too little dark
    matter, but only the size is returned. The scale height is taken as known.

    Args:
        surface_density_error: Standard error of the total, in M⊙/pc².
        height: Height in pc, on either side of the plane.
        scale_height: Scale height of the visible matter in pc.
    """
    z = np.abs(np.asarray(height, dtype=float))
    error = np.asarray(surface_density_error, dtype=float)
    if np.any(z == 0.0):
        raise ValueError("the halo has no pull at the plane, so height cannot be 0")
    if scale_height <= 0.0 or np.any(error < 0.0):
        raise ValueError(
            "scale_height must be positive, and the error must not be negative"
        )
    return error * np.tanh(z / scale_height) / (2 * z)
