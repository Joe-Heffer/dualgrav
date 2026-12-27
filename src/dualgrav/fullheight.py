"""Steady-state estimates that use a wide range of heights at once.

``jeans_from_stars`` measures the acceleration near one height and assumes nothing
about other heights. The functions here assume that the shape of the potential is
known, and find only its strength. They use many more stars, so sampling noise is
smaller, but the answer is wrong if the assumptions are.

Each star may carry a weight, the number of stars that it stands for. A smooth
model on an even grid of height and velocity can then be used as if it were a list
of stars, which gives the answer without sampling noise.
"""

from collections.abc import Sequence
from dataclasses import dataclass

import numpy as np
from numpy.typing import NDArray

from dualgrav.estimators import _window
from dualgrav.potentials import Potential


@dataclass(frozen=True)
class PotentialFit:
    """A potential made of known parts with fitted strengths.

    Attributes:
        parts: Potentials with known shapes. Φ is the sum of each times its strength.
        strengths: Fitted strength of each part.
        covariance: Covariance of the strengths, from sampling noise only.
    """

    parts: tuple[Potential, ...]
    strengths: NDArray[np.float64]
    covariance: NDArray[np.float64]

    def acceleration(self, z: float) -> tuple[float, float]:
        """Return the acceleration at one height and its standard error, in pc/Myr²."""
        each = np.array([float(part.acceleration(z)) for part in self.parts])
        return float(each @ self.strengths), float(
            np.sqrt(each @ self.covariance @ each)
        )


def _residuals(
    x: NDArray[np.float64], v: NDArray[np.float64], weights: NDArray[np.float64]
) -> NDArray[np.float64]:
    """Subtract the weighted straight-line fit of v against x."""
    total = weights.sum()
    x = x - (weights @ x) / total
    v = v - (weights @ v) / total
    return v - x * (weights @ (x * v)) / (weights @ x**2)


def _density_exponents(
    target: NDArray[np.float64], phi: NDArray[np.float64]
) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    """Find λ so that a density ∝ exp(-λ·φ) has the wanted mean of φ.

    This is the maximum of the likelihood, which has a single peak. Newton's method
    is used, with shorter steps if a full one makes the fit worse.

    Args:
        target: Mean of each φ over the stars.
        phi: Each φ on an even grid of height, with axes (part, height).

    Returns:
        λ, and the covariance of φ in the fitted density.
    """

    def loss(exponents: NDArray[np.float64]) -> float:
        power = -exponents @ phi
        top = power.max()
        return float(exponents @ target + top + np.log(np.exp(power - top).mean()))

    exponents = np.zeros(len(phi))
    current = loss(exponents)
    for _ in range(200):
        power = -exponents @ phi
        density = np.exp(power - power.max())
        density /= density.sum()
        centred = phi - (phi @ density)[:, None]
        covariance = (centred * density) @ centred.T
        gradient = target - phi @ density
        step = -np.linalg.solve(covariance, gradient)
        # Half the squared Newton step is the loss still to be gained.
        if -gradient @ step < 1e-18:
            return exponents, covariance
        size = 1.0
        while (updated := loss(exponents + size * step)) > current and size > 1e-6:
            size /= 2
        exponents, current = exponents + size * step, updated
    raise RuntimeError("the fit to the density did not converge")


def fit_isothermal(
    z: NDArray[np.float64],
    v: NDArray[np.float64],
    parts: Sequence[Potential],
    height_range: tuple[float, float],
    weights: NDArray[np.float64] | None = None,
) -> PotentialFit:
    """Fit a steady isothermal population to heights and velocities.

    The model is that of ``populations.isothermal``: the number density is
    proportional to exp(-Φ/σ²) and velocities are Gaussian with one dispersion σ.
    The likelihood splits in two. Velocities give σ², and heights give Φ/σ².

    Both sides of the plane are used. Every part must be symmetric about z = 0. The
    ratio of north to south stars then has no effect, so the result does not change
    if one side loses the same share of stars at every height. The mean velocity is
    a straight line in height.

    Args:
        z: Heights in pc. Stars outside the range are ignored.
        v: Vertical velocities in pc/Myr.
        parts: Potentials with known shapes, whose strengths are fitted.
        height_range: Smallest and largest distance from the plane in pc.
        weights: Number of stars that each entry stands for. The default is one.

    Returns:
        The fit. Its covariance allows for a model that is wrong, by using the
        scatter of the stars and not that of the model. It does not cover the bias
        that a wrong model causes.
    """
    low, high = height_range
    distance = np.abs(z)
    inside = (distance > low) & (distance < high)
    z, v, distance = z[inside], v[inside], distance[inside]
    w = np.ones_like(z) if weights is None else weights[inside]
    total = w.sum()

    squares = _residuals(z, v, w) ** 2
    variance = (w @ squares) / total

    step = (high - low) / 4000
    grid = np.arange(low + step / 2, high, step)
    phi = np.array([part.potential(grid) for part in parts])
    zero, scale = phi.mean(axis=1), phi.std(axis=1)
    phi = (phi - zero[:, None]) / scale[:, None]
    stars = np.array([part.potential(distance) for part in parts])
    stars = (stars - zero[:, None]) / scale[:, None]
    mean = stars @ w / total
    exponents, curvature = _density_exponents(mean, phi)

    # Effect of each star on the strengths λσ², through λ and through σ².
    effect = -variance * np.linalg.solve(curvature, stars - mean[:, None])
    effect += exponents[:, None] * (squares - variance)
    effect /= scale[:, None] * total
    return PotentialFit(
        tuple(parts), exponents * variance / scale, (effect * w) @ effect.T
    )


def jeans_strength(
    z: NDArray[np.float64],
    v: NDArray[np.float64],
    potential: Potential,
    height: float,
    half_width: float,
    sides: Sequence[int] = (-1, 1),
    weights: NDArray[np.float64] | None = None,
) -> tuple[float, float]:
    """Find the strength of a known potential with the vertical Jeans equation.

    This is ``jeans_from_stars`` with an acceleration A a(z), where a(z) is known
    and A is one number for all the windows:

        A = -Σ s (v - u)² K'(z) / Σ s K(z) a(z),   s = 1 north and -1 south

    The population need not be isothermal. The mean velocity u is a separate
    straight line in each window.

    Args:
        z: Heights in pc.
        v: Vertical velocities in pc/Myr.
        potential: Potential whose strength is found.
        height: Distance in pc from the plane to the centre of each window.
        half_width: Distance in pc from the centre to the edge of each window.
        sides: 1 for the north, -1 for the south, or both.
        weights: Number of stars that each entry stands for. The default is one.

    Returns:
        A and its standard error from sampling noise. A is 1 if the potential is
        right and the population is steady.
    """
    weights = np.ones_like(z) if weights is None else weights
    pull, pattern, kept = [], [], []
    for side in sides:
        centre = side * height
        inside = np.abs(z - centre) < half_width
        w = weights[inside]
        kernel, slope = _window(z[inside], centre, half_width)
        # Gravity reverses across the plane, so the south is turned over before
        # the two sides are added.
        pull.append(-side * _residuals(z[inside], v[inside], w) ** 2 * slope)
        pattern.append(side * kernel * potential.acceleration(z[inside]))
        kept.append(w)
    pulls, patterns, w = map(np.concatenate, (pull, pattern, kept))
    total = w @ patterns
    strength = (w @ pulls) / total
    error = np.sqrt(w @ (pulls - strength * patterns) ** 2) / abs(total)
    return float(strength), float(error)
