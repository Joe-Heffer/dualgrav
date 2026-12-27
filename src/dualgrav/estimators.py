"""Estimates of vertical acceleration that assume a steady state.

Each function takes one or more snapshots of the phase-space density and returns
the acceleration that would hold them steady. If the population is still
settling after a disturbance, the answer is wrong. That error is what this
project studies.

The density ``f`` has axes (..., offset, velocity), where the three offsets are
z - dz, z and z + dz. Its overall scale does not matter. Results are in pc/Myr².

``jeans_from_stars`` works on a list of stars instead. ``window_average`` gives the
noise-free value to compare it with.

Compare populations using the same estimator, because the error depends on both.
"""

import numpy as np
from numpy.typing import NDArray

from dualgrav.simulation import Snapshots
from dualgrav.units import KMS_TO_PC_PER_MYR


def _gradients(
    f: NDArray[np.float64], velocities: NDArray[np.float64], dz: float
) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    """Return ∂f/∂z and ∂f/∂v at the central height."""
    df_dz = (f[..., 2, :] - f[..., 0, :]) / (2 * dz)
    df_dv = np.gradient(f[..., 1, :], velocities, axis=-1)
    return df_dz, df_dv


def pointwise(
    f: NDArray[np.float64], velocities: NDArray[np.float64], dz: float
) -> NDArray[np.float64]:
    """Estimate acceleration at every velocity, as -v (∂f/∂z)/(∂f/∂v).

    The result keeps the velocity axis. It is unreliable where ∂f/∂v is close to
    zero, and is NaN where ∂f/∂v is exactly zero.
    """
    df_dz, df_dv = _gradients(f, velocities, dz)
    return np.divide(
        -velocities * df_dz, df_dv, out=np.full_like(df_dv, np.nan), where=df_dv != 0
    )


def least_squares(
    f: NDArray[np.float64], velocities: NDArray[np.float64], dz: float
) -> NDArray[np.float64]:
    """Fit one acceleration per height to the steady-state Boltzmann equation.

    The steady state requires v ∂f/∂z + a ∂f/∂v = 0. The fit minimises the squared
    remainder over velocity, with weight 1/f. That is the weighting for star
    counts, whose variance is proportional to f.
    """
    df_dz, df_dv = _gradients(f, velocities, dz)
    centre = f[..., 1, :]
    # Far from the peak f underflows, so a floor keeps the weight finite.
    floor = 1e-12 * centre.max(axis=-1, keepdims=True)
    weight = 1 / np.maximum(centre, floor)
    numerator = (weight * velocities * df_dz * df_dv).sum(axis=-1)
    return -numerator / (weight * df_dv**2).sum(axis=-1)


def jeans(
    f: NDArray[np.float64], velocities: NDArray[np.float64], dz: float
) -> NDArray[np.float64]:
    """Apply the vertical Jeans equation, a = (1/ν) ∂(ν⟨v²⟩)/∂z.

    Here ν is the number density of stars. ⟨v²⟩ is the mean squared velocity,
    without subtracting the mean velocity first. Subtracting it would change the
    error for a population in motion.
    """
    # The velocity step cancels, so plain sums stand in for integrals.
    pressure = (f * velocities**2).sum(axis=-1)
    number = f[..., 1, :].sum(axis=-1)
    return (pressure[..., 2] - pressure[..., 0]) / (2 * dz) / number


ESTIMATORS = {"least_squares": least_squares, "jeans": jeans}
"""Estimators that give one acceleration per height, by name."""


def acceleration_error(
    snapshots: Snapshots, true_acceleration: NDArray[np.float64], estimator: str
) -> NDArray[np.float64]:
    """Return the estimate minus the truth in km/s/Myr, by (time, height).

    Args:
        snapshots: Simulated population.
        true_acceleration: Acceleration at each height, in pc/Myr².
        estimator: A key of ``ESTIMATORS``.
    """
    estimate = ESTIMATORS[estimator](snapshots.f, snapshots.velocities, snapshots.dz)
    return (estimate - true_acceleration) / KMS_TO_PC_PER_MYR


def _window(
    z: NDArray[np.float64], height: float, half_width: float
) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    """Return the window K = 1 - x² and dK/dz, where x = (z - height)/half_width.

    Both are zero outside the window, where |x| > 1.
    """
    x = (z - height) / half_width
    inside = np.abs(x) < 1
    return np.where(inside, 1 - x**2, 0.0), np.where(inside, -2 * x / half_width, 0.0)


def jeans_from_stars(
    z: NDArray[np.float64], v: NDArray[np.float64], height: float, half_width: float
) -> tuple[float, float]:
    """Apply the vertical Jeans equation to a list of stars.

    The stars near one height give a noisy density, and its gradient is noisier
    still. Multiplying the Jeans equation by a smooth window K(z) and integrating
    by parts moves the gradient on to K, which is known exactly:

        a = ∫ K ∂(ν⟨v²⟩)/∂z dz / ∫ K ν dz = -Σ v² K'(z) / Σ K(z)

    The result is the average of the ``jeans`` estimate over the window, weighted
    by K and the number of stars.

    Args:
        z: Heights in pc.
        v: Vertical velocities in pc/Myr.
        height: Centre of the window in pc.
        half_width: Distance in pc from the centre to the edge of the window.

    Returns:
        The acceleration and its standard error, in pc/Myr². The error covers
        sampling noise only. It assumes independent stars and needs many in the
        window. It does not cover disequilibrium.
    """
    z, v = np.asarray(z, dtype=float), np.asarray(v, dtype=float)
    inside = np.abs(z - height) < half_width
    if np.count_nonzero(inside) < 2:
        raise ValueError(f"fewer than two stars within {half_width} pc of {height} pc")
    kernel, slope = _window(z[inside], height, half_width)
    pull = -(v[inside] ** 2) * slope
    estimate = pull.sum() / kernel.sum()
    # First-order error of a ratio of sums. Stars outside the window add zero.
    error = np.sqrt(np.sum((pull - estimate * kernel) ** 2)) / kernel.sum()
    return float(estimate), float(error)


def window_average(
    values: NDArray[np.float64], snapshots: Snapshots, height: float, half_width: float
) -> NDArray[np.float64]:
    """Average over the same window as ``jeans_from_stars``, without noise.

    Average the ``jeans`` estimate to get the value that ``jeans_from_stars``
    approaches for many stars. Average the true acceleration to get the value that
    it should have found.

    Args:
        values: Values by (time, height), or by height alone.
        snapshots: Simulated population. Its heights must be evenly spaced and
            cover the window, including both edges.
        height: Centre of the window in pc.
        half_width: Distance in pc from the centre to the edge of the window.

    Returns:
        One average for each snapshot time.
    """
    heights = snapshots.heights
    if not np.allclose(np.diff(heights), heights[1] - heights[0]):
        raise ValueError("snapshot heights must be evenly spaced")
    if heights[0] > height - half_width or heights[-1] < height + half_width:
        raise ValueError("snapshot heights do not cover the window")
    kernel, _ = _window(heights, height, half_width)
    weight = kernel * snapshots.f[..., 1, :].sum(axis=-1)
    return (weight * values).sum(axis=-1) / weight.sum(axis=-1)
