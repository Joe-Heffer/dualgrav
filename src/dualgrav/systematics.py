"""Sizes of effects that make steady populations disagree.

Missing stars, measurement errors and smoothing each bias a steady-state estimate,
by an amount that depends on the velocity dispersion. These functions give the size
of each for an isothermal population. See docs/methods/errors-and-selection.md.

Velocities here are in km/s, heights in pc and accelerations in km/s/Myr.
"""

import numpy as np
from numpy.typing import ArrayLike, NDArray

from dualgrav.potentials import Potential
from dualgrav.units import KMS_TO_PC_PER_MYR


def selection_error(
    sigma_kms: ArrayLike, gradient_per_kpc: float
) -> NDArray[np.float64]:
    """False acceleration from a loss of stars that the model leaves out.

    It is σ² d(ln S)/dz, where S is the true share of stars seen divided by the
    share assumed.

    Args:
        sigma_kms: Vertical velocity dispersion.
        gradient_per_kpc: d(ln S)/dz per kpc, such as 0.1 for 10% per kpc.
    """
    sigma = np.asarray(sigma_kms, dtype=float)
    return sigma**2 * gradient_per_kpc / 1000 * KMS_TO_PC_PER_MYR


def velocity_error_share(error_kms: ArrayLike, sigma_kms: float) -> float:
    """Share of the pull added by velocity errors that are not corrected.

    Errors raise σ² by their mean square s². If s is the same at every height, the
    pull of a steady population rises by s²/σ². The share is the same for any
    potential.

    Args:
        error_kms: Standard error of each star's vertical velocity.
        sigma_kms: True dispersion.
    """
    return float(np.mean(np.square(error_kms)) / sigma_kms**2)


def smoothing_share(
    potential: Potential,
    sigma_kms: float,
    heights: ArrayLike,
    smooth_z: float,
    smooth_v_kms: float,
    step: float = 2.0,
) -> NDArray[np.float64]:
    """Fractional change in a steady state's estimate when f is smoothed.

    A trained flow blurs the distribution by an unknown amount. Here the blur is a
    Gaussian in height and velocity. Smoothing in velocity adds to σ². Smoothing in
    height changes the slope of the density.

    Args:
        potential: Fixed potential.
        sigma_kms: Dispersion before smoothing.
        heights: Heights in pc, within 4 kpc of the plane.
        smooth_z: Standard deviation of the smoothing in height, in pc. At most 200.
        smooth_v_kms: Standard deviation of the smoothing in velocity.
        step: Spacing of the grid in height, in pc.
    """
    heights = np.asarray(heights, dtype=float)
    grid = np.arange(-6000.0, 6000.0 + step / 2, step)
    sigma = sigma_kms * KMS_TO_PC_PER_MYR
    log_density = -potential.potential(grid) / sigma**2
    density = np.exp(log_density - log_density.max())
    if smooth_z > 0:
        reach = np.arange(-round(6 * smooth_z / step), round(6 * smooth_z / step) + 1)
        kernel = np.exp(-((reach * step / smooth_z) ** 2) / 2)
        density = np.convolve(density, kernel / kernel.sum(), "same")
    slope = np.gradient(np.log(np.maximum(density, 1e-300)), grid)
    variance = sigma**2 + (smooth_v_kms * KMS_TO_PC_PER_MYR) ** 2
    estimate = variance * np.interp(heights, grid, slope)
    return estimate / potential.acceleration(heights) - 1


def fit_sigma_squared(
    sigma_kms: ArrayLike, estimates: ArrayLike
) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    """Fit one acceleration and one selection gradient to several populations.

    The model is a_k = a + σ_k² d(ln S)/dz, with equal weights. With two populations
    the fit is exact. It removes a selection error that all share. It does not
    remove disequilibrium, which does not follow this form.

    Args:
        sigma_kms: Dispersion of each population.
        estimates: Accelerations in km/s/Myr, with populations on the first axis.

    Returns:
        The acceleration, and the gradient per kpc, on the remaining axes.
    """
    estimates = np.asarray(estimates, dtype=float)
    per_gradient = selection_error(sigma_kms, 1.0)
    design = np.column_stack([np.ones_like(per_gradient), per_gradient])
    flat = estimates.reshape(len(estimates), -1)
    solution = np.linalg.lstsq(design, flat, rcond=None)[0]
    shape = estimates.shape[1:]
    return solution[0].reshape(shape), solution[1].reshape(shape)
