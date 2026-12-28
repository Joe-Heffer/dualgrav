"""Steady-state fits that use other losses, or leave out part of the data.

``estimators.least_squares`` penalises the square of the leftover rate of change in
the Boltzmann equation. The fits here change one thing each, to show how much the
error depends on the method. Several populations can share one fit.

Densities have axes (..., offset, velocity), as in ``estimators``. Results are in
pc/Myr². See docs/methods/estimators.md.
"""

from collections.abc import Sequence

import numpy as np
from numpy.typing import NDArray

from dualgrav.estimators import gradients


def _pieces(
    populations: Sequence[NDArray[np.float64]],
    velocities: NDArray[np.float64],
    dz: float,
) -> tuple[NDArray[np.float64], NDArray[np.float64], NDArray[np.float64]]:
    """Return f, v ∂f/∂z and ∂f/∂v, with the populations joined along velocity."""
    slopes = [gradients(f, velocities, dz) for f in populations]
    return (
        np.concatenate([f[..., 1, :] for f in populations], axis=-1),
        np.concatenate([velocities * df_dz for df_dz, _ in slopes], axis=-1),
        np.concatenate([df_dv for _, df_dv in slopes], axis=-1),
    )


def least_absolute(
    populations: Sequence[NDArray[np.float64]],
    velocities: NDArray[np.float64],
    dz: float,
) -> NDArray[np.float64]:
    """Minimise the mean absolute rate of change, averaged over the stars.

    The loss is Σ f |v ∂f/∂z + a ∂f/∂v|. Its minimum is a weighted median of the
    pointwise estimates, with weights f |∂f/∂v|. It is the limit of
    ``least_arcsinh`` for a small ``alpha``.

    Args:
        populations: One density for each population that shares the acceleration.
            Their relative scales matter, because the loss is not a square.
        velocities: Velocities in pc/Myr.
        dz: Height step in pc.
    """
    f, flow, slope = _pieces(populations, velocities, dz)
    weight = f * np.abs(slope)
    estimate = np.divide(-flow, slope, out=np.zeros_like(flow), where=slope != 0)
    order = np.argsort(estimate, axis=-1)
    estimate = np.take_along_axis(estimate, order, axis=-1)
    cumulative = np.cumsum(np.take_along_axis(weight, order, axis=-1), axis=-1)
    half = cumulative[..., -1:] / 2
    low = (cumulative < half).sum(axis=-1)
    high = np.minimum((cumulative <= half).sum(axis=-1), estimate.shape[-1] - 1)
    return (
        np.take_along_axis(estimate, low[..., None], axis=-1)[..., 0]
        + np.take_along_axis(estimate, high[..., None], axis=-1)[..., 0]
    ) / 2


def least_arcsinh(
    populations: Sequence[NDArray[np.float64]],
    velocities: NDArray[np.float64],
    dz: float,
    alpha: float,
    *,
    logarithmic: bool = False,
) -> float:
    """Minimise the first term of Deep Potential's loss at one height and time.

    The loss is Σ f arcsinh(α |∂f/∂t|), where ∂f/∂t = -(v ∂f/∂z + a ∂f/∂v). Between
    two neighbouring pointwise estimates every term is concave in a, so the minimum
    is always at a pointwise estimate. All of them are tried.

    Args:
        populations: One density for each population, with axes (offset, velocity).
        velocities: Velocities in pc/Myr.
        dz: Height step in pc.
        alpha: Rate of change at which the loss turns from linear to logarithmic,
            as an inverse, in Myr per unit of f. With ``logarithmic``, in Myr.
        logarithmic: Use ∂(ln f)/∂t in place of ∂f/∂t.
    """
    if alpha <= 0:
        raise ValueError("alpha must be positive")
    if any(p.ndim != 2 for p in populations):
        raise ValueError("each population must have axes (offset, velocity)")
    f, flow, slope = _pieces(populations, velocities, dz)
    # Stars this rare cannot move the minimum by a noticeable amount.
    used = (f > 1e-9 * f.max()) & (slope != 0)
    f, flow, slope = f[used], flow[used], slope[used]
    trials = -flow / slope
    if logarithmic:
        flow, slope = flow / f, slope / f
    rates = np.abs(flow + trials[:, None] * slope)
    loss = np.arcsinh(alpha * rates) @ f
    return float(trials[np.argmin(loss)])


def least_squares_free_density(
    f: NDArray[np.float64], velocities: NDArray[np.float64], dz: float
) -> NDArray[np.float64]:
    """Fit the acceleration and the density gradient together, by least squares.

    This is a conditional fit. It uses the shape of the velocity distribution at
    each height, and not the number of stars there. An unknown density gradient s
    adds a term v s f, so the fit minimises Σ (v ∂f/∂z + s v f + a ∂f/∂v)² / f.

    A Gaussian velocity distribution has ∂f/∂v proportional to v f, so the two
    unknowns cannot be told apart. The result is NaN if they are that close.
    """
    df_dz, df_dv = gradients(f, velocities, dz)
    centre = f[..., 1, :]
    weight = 1 / np.maximum(centre, 1e-12 * centre.max(axis=-1, keepdims=True))
    drift = velocities * centre
    # Remove the part of ∂f/∂v that a density gradient could imitate.
    drift_square = (weight * drift**2).sum(axis=-1)
    overlap = (weight * df_dv * drift).sum(axis=-1) / drift_square
    distinct = df_dv - overlap[..., None] * drift
    bottom = (weight * distinct**2).sum(axis=-1)
    total = (weight * df_dv**2).sum(axis=-1)
    top = (weight * velocities * df_dz * distinct).sum(axis=-1)
    # Below this, rounding and the velocity step supply most of the difference.
    solvable = bottom > 1e-6 * total
    return np.divide(-top, bottom, out=np.full_like(top, np.nan), where=solvable)


def abundance_least_squares(
    poor: NDArray[np.float64],
    rich: NDArray[np.float64],
    velocities: NDArray[np.float64],
    dz: float,
) -> NDArray[np.float64]:
    """Estimate the acceleration from mean abundance, and not from star counts.

    Give each population one abundance. The mean abundance m at a height and
    velocity then depends only on the rich fraction. Stars keep their abundance, so
    in a steady state v ∂m/∂z + a ∂m/∂v = 0. The fit minimises the squared remainder,
    weighted by the number of stars.

    Args:
        poor: Density of one population.
        rich: Density of the other, on the same scale of star numbers.
        velocities: Velocities in pc/Myr.
        dz: Height step in pc.
    """
    total = poor + rich
    mean = np.divide(rich, total, out=np.zeros_like(rich), where=total > 0)
    dm_dz, dm_dv = gradients(mean, velocities, dz)
    weight = total[..., 1, :]
    top = (weight * velocities * dm_dz * dm_dv).sum(axis=-1)
    return -top / (weight * dm_dv**2).sum(axis=-1)
