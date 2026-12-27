"""Smooth models of star counts against height, for checking the real sample.

A steady disc has the same number of stars at equal distances above and below its
mid-plane. If the assumed mid-plane is wrong, one side seems to have more stars.
These functions fit counts on both sides at once, to test that explanation.
"""

from dataclasses import dataclass

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import root

from dualgrav.estimators import _window


@dataclass(frozen=True)
class CountFit:
    """A symmetric density fitted to star counts.

    Attributes:
        offset: Height of the mid-plane that was assumed, in pc.
        coefficients: Terms of ln(density) in powers of the distance from the
            mid-plane in kpc, constant first. The density is in stars per pc.
            With ``free_sides``, the last term is ln(north/south).
        expected: Expected count in each bin.
        deviance: Poisson deviance. For a good model it is close to the number of
            bins minus the number of fitted parameters.
    """

    offset: float
    coefficients: NDArray[np.float64]
    expected: NDArray[np.float64]
    deviance: float


def _deviance(counts: NDArray[np.float64], expected: NDArray[np.float64]) -> float:
    """Poisson deviance, taking 0 ln 0 as zero."""
    ratio = np.divide(counts, expected, out=np.ones_like(expected), where=counts > 0)
    return float(2 * np.sum(counts * np.log(ratio) - counts + expected))


def fit_symmetric(
    low: NDArray[np.float64],
    high: NDArray[np.float64],
    counts: NDArray[np.float64],
    offset: float = 0.0,
    degree: int = 2,
    free_sides: bool = False,
) -> CountFit:
    """Fit counts with a density that is symmetric about a mid-plane.

    ln(density) is a polynomial in the distance from the mid-plane. The fit
    maximises the Poisson likelihood. The density is taken at the middle of each
    bin, so bins must be narrow compared with the scale height.

    Args:
        low: Lower edge of each bin in pc.
        high: Upper edge of each bin in pc.
        counts: Stars in each bin.
        offset: Height of the mid-plane in pc.
        degree: Highest power of distance.
        free_sides: Whether the side above the mid-plane has its own overall number
            of stars. This stands for a loss of stars on one side that does not
            depend on height.
    """
    low, high, counts = (np.asarray(x, dtype=float) for x in (low, high, counts))
    middle = (low + high) / 2
    distance = np.abs(middle - offset) / 1000
    columns = [distance**power for power in range(degree + 1)]
    if free_sides:
        columns.append((middle > offset).astype(float))
    design = np.column_stack(columns)
    width = np.log(high - low)

    # The likelihood is highest where its gradient is zero. There is only one such
    # point. The search starts from a straight fit to the logarithms.
    def gradient(coefficients: NDArray[np.float64]) -> NDArray[np.float64]:
        return design.T @ (np.exp(design @ coefficients + width) - counts)

    def curvature(coefficients: NDArray[np.float64]) -> NDArray[np.float64]:
        return (design.T * np.exp(design @ coefficients + width)) @ design

    start = np.linalg.lstsq(design, np.log(np.maximum(counts, 0.5)) - width)[0]
    solution = root(gradient, start, jac=curvature, method="lm", tol=1e-12)
    if not solution.success:
        raise RuntimeError("the fit to the counts did not converge")
    coefficients = solution.x
    expected = np.exp(design @ coefficients + width)
    return CountFit(offset, coefficients, expected, _deviance(counts, expected))


def fit_offset(
    low: NDArray[np.float64],
    high: NDArray[np.float64],
    counts: list[NDArray[np.float64]],
    offsets: NDArray[np.float64],
    degree: int = 2,
) -> tuple[float, float, float, list[CountFit]]:
    """Find the one mid-plane that best fits the counts of several populations.

    Each population has its own density. Pass one population to fit it alone.

    Args:
        low: Lower edge of each bin in pc.
        high: Upper edge of each bin in pc.
        counts: Counts in each bin, one array for each population.
        offsets: Mid-plane heights to try, in pc, in increasing order.
        degree: Highest power of distance in ln(density).

    Returns:
        The best offset, the lowest and highest offsets whose deviance is within 1
        of the best (one standard error), and the best fit of each population.
    """
    fits = [[fit_symmetric(low, high, c, x, degree) for c in counts] for x in offsets]
    total = np.array([sum(fit.deviance for fit in row) for row in fits])
    best = int(total.argmin())
    if best in (0, len(offsets) - 1):
        raise ValueError("the best offset is at the edge of the range tried")
    near = np.asarray(offsets)[total < total[best] + 1]
    return float(offsets[best]), float(near[0]), float(near[-1]), fits[best]


def weighted_pull(
    z: NDArray[np.float64],
    squares: NDArray[np.float64],
    height: float,
    half_width: float,
    weights: NDArray[np.float64] | None = None,
) -> tuple[float, float]:
    """Repeat ``jeans_from_stars`` with a weight for each star.

    A weight of 1/c stands for a star seen where only a share c of stars are kept.
    Without weights, this is the same calculation as ``jeans_from_stars``.

    Args:
        z: Heights in pc.
        squares: Squared velocity of each star about the mean, less its error
            variance, in (pc/Myr)². One constant for every star gives the part of
            the estimate that comes from the fall in star numbers alone.
        height: Centre of the window in pc.
        half_width: Distance in pc from the centre to the edge of the window.
        weights: Weight of each star. The error treats the weights as exact.

    Returns:
        The acceleration and its standard error from sampling noise, in pc/Myr².
    """
    weights = np.ones_like(z) if weights is None else weights
    kernel, slope = _window(z, height, half_width)
    total = np.sum(weights * kernel)
    pull = -squares * slope
    estimate = np.sum(weights * pull) / total
    error = np.sqrt(np.sum((weights * (pull - estimate * kernel)) ** 2)) / total
    return float(estimate), float(error)
