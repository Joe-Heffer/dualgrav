"""Effects added to a steady mock for Null Test 2.

Null Test 2 asks how much two populations disagree in a steady Galaxy when real
measurement and selection effects are present. These functions add the effects that
``mock``, ``tilt`` and ``systematics`` do not cover: a pull that falls with radius,
unresolved binaries, and stars that carry weights. The choices are in
docs/methods/null-test-2.md.

Heights and radii are in pc. Velocities are in pc/Myr unless named ``_kms``.
"""

from collections.abc import Sequence
from dataclasses import dataclass

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import brentq

from dualgrav.counts import weighted_pull
from dualgrav.estimators import _window
from dualgrav.potentials import Potential

EARTH_SPEED_KMS = 29.78
"""Mean speed of the Earth around the Sun, which sets the scale of orbital speeds."""

DAYS_PER_YEAR = 365.25


def mixture_window_truth(
    potential: Potential,
    sigmas: Sequence[float],
    shares: Sequence[float],
    height: float,
    half_width: float,
) -> float:
    """Average true acceleration for a steady mixture of isothermal populations.

    Like ``isothermal_window_truth``, but for several dispersions at once. Two
    populations weight the heights in a window differently, so these averages differ
    slightly even with perfect data.

    Args:
        potential: Potential that the stars are in equilibrium with.
        sigmas: Dispersion of each part in pc/Myr.
        shares: Share of the stars in each part, summed over all heights.
        height: Centre of the window in pc.
        half_width: Distance in pc from the centre to the edge of the window.
    """
    column = np.linspace(-20_000.0, 20_000.0, 40_001)
    z = np.linspace(height - half_width, height + half_width, 2001)
    density = np.zeros_like(z)
    for sigma, share in zip(sigmas, shares, strict=True):
        # The spacing of ``column`` is 1 pc, so its sum is the integral.
        total = np.exp(-potential.potential(column) / sigma**2).sum()
        density += share * np.exp(-potential.potential(z) / sigma**2) / total
    weight = _window(z, height, half_width)[0] * density
    return float((weight * potential.acceleration(z)).sum() / weight.sum())


def radial_weights(
    z: NDArray[np.float64],
    radius: NDArray[np.float64],
    sigma: NDArray[np.float64],
    parts: Sequence[tuple[Potential, float]],
    reference_radius: float,
) -> NDArray[np.float64]:
    """Weights that make stars steady in a pull that falls with radius.

    The stars are drawn in the potential at the reference radius. Each part of that
    potential, such as the disc or the halo, falls exponentially with radius on its
    own length. The weight is the steady density at the star's radius divided by the
    density it was drawn from, exp(-ΔΦ/σ²), where ΔΦ is the change in potential.

    This treats each radius as a separate one-dimensional problem. It leaves out tilt
    and does not normalise the column at each radius, so the weights also change the
    number of stars with radius. Estimates in a narrow range of radius do not depend
    on that.

    Args:
        z: Heights in pc.
        radius: Distance of each star from the Galactic centre in pc.
        sigma: Dispersion of the population each star belongs to, in pc/Myr.
        parts: Each part of the potential, with its length in pc.
        reference_radius: Radius in pc where the parts have their given strength.
    """
    change = np.zeros_like(z)
    for potential, length in parts:
        factor = np.expm1(-(radius - reference_radius) / length)
        change += potential.potential(z) * factor
    return np.exp(-change / sigma**2)


def shift_mean(
    x: NDArray[np.float64], weights: NDArray[np.float64], mean: float
) -> NDArray[np.float64]:
    """Factors that move a weighted mean to a chosen value.

    The factors are exp(g x), with g solved for. Of all the changes that give the
    chosen mean, this one stays closest to the starting weights, in the sense of
    relative entropy.

    Args:
        x: Values, such as radii.
        weights: Weights before the change. At least two values need weight.
        mean: Mean wanted. It must lie inside the range of the weighted values.

    Returns:
        Factors that multiply ``weights``, with a weighted mean of one.
    """
    used = x[weights > 0]
    if used.size == 0 or not used.min() < mean < used.max():
        raise ValueError(f"no weights can give a mean of {mean}")
    scale = used.std()
    y = (x - mean) / scale

    def factors(slope: float) -> NDArray[np.float64]:
        exponent = slope * y
        return np.exp(exponent - exponent[weights > 0].max())

    def miss(slope: float) -> float:
        product = weights * factors(slope)
        return float((product @ y) / product.sum())

    limit = 1.0
    while miss(-limit) > 0 or miss(limit) < 0:
        limit *= 2
    result = factors(brentq(miss, -limit, limit, xtol=1e-12))
    return result * weights.sum() / (weights @ result)


def match_shares(
    x: NDArray[np.float64],
    weights: NDArray[np.float64],
    edges: NDArray[np.float64],
    shares: NDArray[np.float64],
) -> NDArray[np.float64]:
    """Factors that give weighted values a chosen share in each bin.

    Bins that have a share and no weight are left out, and the others keep their
    proportions. Values outside the edges get zero.

    Args:
        x: Values, such as radii.
        weights: Weights before the change.
        edges: Bin edges, one more than the number of bins.
        shares: Share wanted in each bin, in any units.

    Returns:
        Factors that multiply ``weights``, keeping their sum.
    """
    index = np.searchsorted(edges, x, side="right") - 1
    inside = (index >= 0) & (index < shares.size)
    have = np.bincount(index[inside], weights[inside], minlength=shares.size)
    ratio = np.divide(shares, have, out=np.zeros(shares.size), where=have > 0)
    result = np.where(inside, ratio[np.clip(index, 0, shares.size - 1)], 0.0)
    return result * weights.sum() / (weights @ result)


@dataclass(frozen=True)
class BinaryModel:
    """Unresolved companions of giant stars.

    Attributes:
        fraction: Share of stars with a companion.
        log_period_mean: Mean of log10 of the period in days.
        log_period_spread: Standard deviation of the same.
        min_period_days: Shortest period. A close companion would have been
            swallowed when the star became a giant.
        primary_mass: Mass of the star in solar masses.
        min_mass_ratio: Smallest companion mass over the star's. Ratios are spread
            evenly from here to one.
        baseline_days: Time over which the survey averages the velocity.
    """

    fraction: float
    log_period_mean: float
    log_period_spread: float
    min_period_days: float
    primary_mass: float
    min_mass_ratio: float
    baseline_days: float


def binary_velocities_kms(
    n_stars: int, model: BinaryModel, rng: np.random.Generator
) -> NDArray[np.float64]:
    """Velocity along one axis that companions add to each star, in km/s.

    Orbits are circular and point in random directions. Averaging over a time T
    multiplies the velocity by sin(x)/x with x = πT/P, so orbits much shorter than
    the survey add little. The companion's light is ignored, and no star is removed
    for a poor astrometric fit. Both make the effect larger than it would be.
    """
    periods = 10 ** rng.normal(model.log_period_mean, model.log_period_spread, n_stars)
    ratio = rng.uniform(model.min_mass_ratio, 1.0, n_stars)
    # The part of a random direction along one axis is spread evenly from -1 to 1.
    direction = rng.uniform(-1.0, 1.0, n_stars)
    # A period below the limit means that the pair no longer exists.
    present = (rng.random(n_stars) < model.fraction) & (periods > model.min_period_days)
    mass = model.primary_mass * (1 + ratio)
    # Kepler's third law, for the relative speed of a circular orbit.
    relative = EARTH_SPEED_KMS * np.cbrt(mass * DAYS_PER_YEAR / periods)
    star = relative * ratio / (1 + ratio)
    averaged = np.sinc(model.baseline_days / periods)
    return np.where(present, star * averaged * direction, 0.0)


def weighted_jeans(
    z: NDArray[np.float64],
    v: NDArray[np.float64],
    height: float,
    half_width: float,
    weights: NDArray[np.float64],
    noise_variance: NDArray[np.float64],
) -> tuple[float, float]:
    """``jeans_from_stars``, with the mean subtracted, for stars with weights.

    ``counts.weighted_pull`` takes squared velocities about a known mean. This also
    fits the mean, as a straight line in height, with the same weights.

    Args:
        z: Heights in pc.
        v: Vertical velocities in pc/Myr.
        height: Centre of the window in pc.
        half_width: Distance in pc from the centre to the edge of the window.
        weights: Number of stars that each entry stands for.
        noise_variance: Variance of the error in each velocity, in (pc/Myr)².

    Returns:
        The acceleration and its standard error from sampling noise, in pc/Myr².
    """
    inside = (np.abs(z - height) < half_width) & (weights > 0)
    if np.count_nonzero(inside) < 3:
        raise ValueError(
            f"fewer than three stars within {half_width} pc of {height} pc"
        )
    z, v, weights = z[inside], v[inside], weights[inside]
    design = np.column_stack([np.ones_like(z), (z - height) / half_width])
    root = np.sqrt(weights)
    line = np.linalg.lstsq(design * root[:, None], v * root, rcond=None)[0]
    squares = (v - design @ line) ** 2 - noise_variance[inside]
    return weighted_pull(z, squares, height, half_width, weights)
