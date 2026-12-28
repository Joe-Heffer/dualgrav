"""Size of two effects that the one-dimensional Jeans estimate leaves out.

**Tilt.** Away from the plane, stars that move outwards also tend to move away from
the plane. The full vertical Jeans equation, for a steady and axisymmetric disc, is

    a = (1/ν) ∂(ν σ_z²)/∂z + (1/(R ν)) ∂(R ν C)/∂R

where C is the covariance of radial and vertical velocity. This assumes axisymmetry
(∂/∂φ = 0) and zero mean radial and vertical velocities (u_R = u_z = 0), so it leaves
out radial and azimuthal advection (-u_R ∂u_z/∂R and -(u_φ/R) ∂u_z/∂φ) and the
azimuthal cross-covariance term -(1/(R ν)) ∂(ν σ_φz²)/∂φ. The last term above is the
tilt term. If ν and C fall exponentially with radius R, on lengths h_density and
h_cross, it is C (1/R - 1/h_density - 1/h_cross). The estimate without it is wrong by
minus this amount.

**Mean radius.** Gravity is stronger nearer the centre of the Galaxy. Populations with
different mean radii measure it in different places. The pull of the disc falls faster
with radius than that of the dark matter halo.

Velocities here are in km/s, lengths in pc and accelerations in km/s/Myr.
"""

from collections.abc import Sequence
from dataclasses import dataclass

import numpy as np
from numpy.typing import ArrayLike, NDArray

from dualgrav.estimators import _window
from dualgrav.units import KMS_TO_PC_PER_MYR


@dataclass(frozen=True)
class Measured:
    """A value and its standard error."""

    value: float
    error: float


@dataclass(frozen=True)
class ScaleLengths:
    """Lengths in pc over which quantities fall by a factor of e with radius.

    Attributes:
        density: For the number density of stars.
        cross: For the covariance of radial and vertical velocity.
    """

    density: Measured
    cross: Measured


def window_mean(
    values: NDArray[np.float64],
    z: NDArray[np.float64],
    height: float,
    half_width: float,
) -> Measured:
    """Average over stars with the weights that ``jeans_from_stars`` uses.

    The error covers sampling noise only.
    """
    kernel, _ = _window(z, height, half_width)
    mean = (kernel * values).sum() / kernel.sum()
    error = np.sqrt(np.sum((kernel * (values - mean)) ** 2)) / kernel.sum()
    return Measured(float(mean), float(error))


def remove_flow(
    v: NDArray[np.float64], positions: list[NDArray[np.float64]]
) -> NDArray[np.float64]:
    """Subtract a mean velocity that changes linearly with each position.

    Without this, a mean flow that changes across the sample would count as spread.
    """
    columns = [(x - x.mean()) / x.std() for x in positions]
    design = np.column_stack([np.ones_like(v), *columns])
    return v - design @ np.linalg.lstsq(design, v, rcond=None)[0]


def tilt_term(
    cross: Measured, radius: float, lengths: ScaleLengths
) -> tuple[float, float, float]:
    """Acceleration from the tilt term, in km/s/Myr.

    Args:
        cross: Covariance of radial and vertical velocity in (km/s)².
        radius: Distance from the centre of the Galaxy in pc.
        lengths: How density and covariance fall with radius.

    Returns:
        The term, its error from ``cross``, and its error from the scale lengths, to
        first order. The two lengths are treated as independent.
    """
    factor = 1 / radius - 1 / lengths.density.value - 1 / lengths.cross.value
    factor_error = np.hypot(
        lengths.density.error / lengths.density.value**2,
        lengths.cross.error / lengths.cross.value**2,
    )
    # (km/s)²/pc becomes km/s/Myr, because 1 km/s is KMS_TO_PC_PER_MYR pc/Myr.
    return (
        cross.value * factor * KMS_TO_PC_PER_MYR,
        abs(cross.error * factor) * KMS_TO_PC_PER_MYR,
        float(abs(cross.value) * factor_error * KMS_TO_PC_PER_MYR),
    )


def aligned_cross_term(
    radial_variance: ArrayLike,
    vertical_variance: ArrayLike,
    radius: ArrayLike,
    z: ArrayLike,
) -> NDArray[np.float64]:
    """Covariance if the velocity ellipsoid points at the Galactic centre.

    The longest axis of the spread in velocity then lies along the line from the
    centre to the star. Observations near the Sun are close to this.

    Args:
        radial_variance: Variance of the velocity along the plane, in any units.
        vertical_variance: Variance of the vertical velocity, in the same units.
        radius: Distance from the centre along the plane.
        z: Height, in the same units as ``radius``.
    """
    angle = np.arctan2(z, radius)
    difference = np.asarray(radial_variance) - np.asarray(vertical_variance)
    return difference * np.tan(2 * angle) / 2


def radius_effect(
    accelerations: Sequence[float], offset: Measured, lengths: Sequence[Measured]
) -> tuple[float, float]:
    """Change in acceleration between two mean radii, in the units given.

    The acceleration is a sum of parts, such as the disc and the halo. Each part is
    taken to fall exponentially with radius, on its own length.

    Args:
        accelerations: Vertical acceleration of each part at the second
            population's radius.
        offset: Mean radius of the first population minus that of the second, in pc.
        lengths: Scale length of each part in pc.

    Returns:
        The first population's acceleration minus the second's, and its error to
        first order. The lengths are treated as independent. The offset is shared,
        so its effects on the parts add up before they are squared.
    """
    change, from_offset, from_lengths = 0.0, 0.0, 0.0
    for part, length in zip(accelerations, lengths, strict=True):
        exponent = -offset.value / length.value
        change += part * np.expm1(exponent)
        moved = part * np.exp(exponent) / length.value
        from_offset += moved * offset.error
        from_lengths += (moved * offset.value * length.error / length.value) ** 2
    return float(change), float(np.hypot(from_offset, np.sqrt(from_lengths)))


def matching_weights(
    x: NDArray[np.float64],
    wanted: NDArray[np.float64],
    edges: NDArray[np.float64],
    x_weights: NDArray[np.float64],
    wanted_weights: NDArray[np.float64],
) -> NDArray[np.float64]:
    """Weight one sample so that its histogram matches that of another.

    Args:
        x: Values for the sample to be weighted, such as radii.
        wanted: The same quantity for the sample to be matched.
        edges: Edges of the bins. Values outside them get no weight.
        x_weights: Weight that each entry of ``x`` already has.
        wanted_weights: Weight of each entry of ``wanted``.

    Returns:
        Factors that multiply ``x_weights``. Bins that hold only one of the two
        samples cannot be matched.

    Raises:
        ValueError: If a bin holds weight from ``wanted`` and none from ``x``.
    """
    have = np.histogram(x, edges, weights=x_weights)[0]
    want = np.histogram(wanted, edges, weights=wanted_weights)[0]
    if np.any((want > 0) & (have <= 0)):
        raise ValueError("a bin has nothing to be matched with")
    ratio = np.divide(want, have, out=np.zeros_like(have), where=have > 0)
    # As in np.histogram, the last bin includes its upper edge.
    index = np.searchsorted(edges, x, side="right") - 1
    index[x == edges[-1]] = len(ratio) - 1
    inside = (index >= 0) & (index < len(ratio))
    return np.where(inside, ratio[np.clip(index, 0, len(ratio) - 1)], 0.0)
