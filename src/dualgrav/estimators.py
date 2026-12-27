"""Estimates of vertical acceleration that assume a steady state.

Each function takes one or more snapshots of the phase-space density and returns
the acceleration that would hold them steady. If the population is still
settling after a disturbance, the answer is wrong. That error is what this
project studies.

The density ``f`` has axes (..., offset, velocity), where the three offsets are
z - dz, z and z + dz. Its overall scale does not matter. Results are in pc/Myr².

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
