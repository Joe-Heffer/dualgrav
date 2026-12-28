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
from scipy.optimize import minimize_scalar, root
from scipy.special import logsumexp, softmax

from dualgrav.estimators import _window
from dualgrav.potentials import KuijkenGilmorePotential, Potential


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

    This is the maximum of the likelihood, which has a single peak.

    Args:
        target: Mean of each φ over the stars.
        phi: Each φ on an even grid of height, with axes (part, height).

    Returns:
        λ, and the covariance of φ in the fitted density.
    """

    def excess(exponents: NDArray[np.float64]) -> NDArray[np.float64]:
        return target - phi @ softmax(-exponents @ phi)

    def covariance(exponents: NDArray[np.float64]) -> NDArray[np.float64]:
        density = softmax(-exponents @ phi)
        centred = phi - (phi @ density)[:, None]
        return (centred * density) @ centred.T

    solution = root(excess, np.zeros(len(phi)), jac=covariance, method="lm", tol=1e-12)
    if not solution.success:
        raise RuntimeError("the fit to the density did not converge")
    return solution.x, covariance(solution.x)


def fit_isothermal(
    z: NDArray[np.float64],
    v: NDArray[np.float64],
    parts: Sequence[Potential],
    height_range: tuple[float, float],
    weights: NDArray[np.float64] | None = None,
    noise_variance: NDArray[np.float64] | None = None,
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
        noise_variance: Variance of the measurement error in each velocity, in
            (pc/Myr)². It is subtracted, because errors add to ⟨v²⟩. Without it,
            the velocities are taken to be exact.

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
    if noise_variance is not None:
        squares = squares - np.asarray(noise_variance, dtype=float)[inside]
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
    noise_variance: NDArray[np.float64] | None = None,
) -> tuple[float, float]:
    """Find the strength of a known potential with the vertical Jeans equation.

    This is ``jeans_from_stars`` with an acceleration A a(z), where a(z) is known.
    On each side of the plane, A is one number:

        A = -Σ (v - u)² K'(z) / Σ K(z) a(z)

    The population need not be isothermal. The mean velocity u is a separate
    straight line in each window.

    Both sides count equally, however many stars each has. A disc that moves up or
    down as a whole gives errors of opposite sign on the two sides. They cancel in
    an equal average, to first order. If the stars were pooled instead, the side
    with more stars would win. The price is more sampling noise if the numbers of
    stars are very unequal.

    Args:
        z: Heights in pc.
        v: Vertical velocities in pc/Myr.
        potential: Potential whose strength is found.
        height: Distance in pc from the plane to the centre of each window.
        half_width: Distance in pc from the centre to the edge of each window.
        sides: 1 for the north, -1 for the south, or both.
        weights: Number of stars that each entry stands for. The default is one.
        noise_variance: Variance of the measurement error in each velocity, in
            (pc/Myr)². It is subtracted, because errors add to ⟨v²⟩. Without it,
            the velocities are taken to be exact.

    Returns:
        A and its standard error from sampling noise. A is 1 if the potential is
        right and the population is steady.

    Raises:
        ValueError: If a side has no stars in its window.
    """
    weights = np.ones_like(z) if weights is None else weights
    noise = None if noise_variance is None else np.asarray(noise_variance, dtype=float)
    strengths, errors = [], []
    for side in sides:
        centre = side * height
        inside = np.abs(z - centre) < half_width
        w = weights[inside]
        if not w.any():
            raise ValueError(f"no stars in the window at {centre:g} pc")
        kernel, slope = _window(z[inside], centre, half_width)
        squares = _residuals(z[inside], v[inside], w) ** 2
        if noise is not None:
            squares = squares - noise[inside]
        pulls = -squares * slope
        patterns = kernel * potential.acceleration(z[inside])
        total = w @ patterns
        strength = (w @ pulls) / total
        strengths.append(strength)
        errors.append(np.sqrt(w @ (pulls - strength * patterns) ** 2) / abs(total))
    # The two sides share no stars, so their errors are independent.
    return float(np.mean(strengths)), float(np.linalg.norm(errors) / len(errors))


def _fit_strengths(
    shapes: NDArray[np.float64], share: NDArray[np.float64], max_steps: int = 100
) -> tuple[float, NDArray[np.float64]]:
    """Fit a density ∝ exp(-Σ s_k shape_k) to the share of stars at each height.

    There are two strengths, and neither can be negative. The loss is convex, so
    Newton's method finds the one minimum. Each step solves the local quadratic
    exactly, by trying every choice of which strengths are zero.

    Args:
        shapes: Two potentials, with axes (potential, height).
        share: Share of the stars at each height. Adds up to one.
        max_steps: Largest number of Newton steps.

    Returns:
        Minus the mean log likelihood, and the two strengths.

    Raises:
        RuntimeError: If the steps do not settle.
    """
    # einsum uses one thread. Threads cost more than they save on small arrays.
    scale = np.einsum("kz,z", shapes, share)
    shapes = shapes / scale[:, None]
    mean = np.ones(2)  # The mean of each scaled shape over the stars.

    def loss(x: NDArray[np.float64]) -> float:
        return float(x.sum() + logsumexp(-np.einsum("k,kz", x, shapes)))

    x = np.array([0.5, 0.5])
    value = loss(x)
    for _ in range(max_steps):
        model = softmax(-np.einsum("k,kz", x, shapes))
        expected = np.einsum("kz,z", shapes, model)
        slope = mean - expected
        offset = shapes - expected[:, None]
        (a, b), (_, d) = np.einsum("iz,jz,z", offset, offset, model)
        # Minimise slope·(y - x) + (y - x)·curve·(y - x)/2 over y ≥ 0.
        pull = np.array([a * x[0] + b * x[1], b * x[0] + d * x[1]]) - slope
        trials = [np.zeros(2), np.array([pull[0] / a, 0]), np.array([0, pull[1] / d])]
        area = a * d - b * b
        if area > 1e-14 * a * d:
            both = np.array([d * pull[0] - b * pull[1], a * pull[1] - b * pull[0]])
            trials.append(both / area)
        allowed = [y for y in trials if y.min() >= 0]
        target = min(
            allowed,
            key=lambda y: (
                (a * y[0] ** 2 + d * y[1] ** 2) / 2 + b * y[0] * y[1] - y @ pull
            ),
        )
        step = target - x
        if np.abs(step).max() < 1e-10:
            return value, x / scale
        length = 1.0
        while (new := loss(x + length * step)) > value + 1e-14 and length > 1e-6:
            length /= 2
        x, value = x + length * step, new
    raise RuntimeError("the fit of the strengths did not settle")


def fit_kuijken_gilmore(
    z: NDArray[np.float64],
    v: NDArray[np.float64],
    weights: NDArray[np.float64],
    reach: float = 12_000.0,
    n_grid: int = 6000,
) -> tuple[KuijkenGilmorePotential, float]:
    """Fit a steady isothermal population, with all four parameters free.

    This is the likelihood of Banik et al. (2017), section 3. The surface density,
    scale height, halo density and velocity dispersion are free, and the first
    three cannot be negative. The mean velocity is taken to be zero, as they do. All
    heights are used.

    They sampled the probability of the parameters. This returns its peak, which is
    where the average of the samples tends as the number of stars grows.

    Args:
        z: Heights in pc.
        v: Vertical velocities in pc/Myr.
        weights: Number of stars that each entry stands for.
        reach: Largest distance from the plane in pc. Stars must not pass it.
        n_grid: Number of heights at which the density is added up.

    Returns:
        The potential, and the velocity dispersion in pc/Myr.
    """
    distance, total = np.abs(z), weights.sum()
    if distance.max() >= reach:
        raise ValueError(f"stars reach {distance.max():.0f} pc. Use a larger reach")
    # The velocities alone fix σ, because the density depends only on Φ/σ².
    variance = float(weights @ v**2 / total)
    grid = (np.arange(n_grid) + 0.5) * reach / n_grid
    # Share each star between the two nearest grid heights.
    position = np.clip(distance / reach * n_grid - 0.5, 0, n_grid - 1 - 1e-9)
    index = position.astype(np.intp)
    above = position - index
    share = np.bincount(index, weights * (1 - above), n_grid)
    share += np.bincount(index + 1, weights * above, n_grid)
    share /= total

    def best(log_height: float) -> tuple[float, NDArray[np.float64]]:
        """Return the lowest loss at one scale height, and the strengths there."""
        h = float(np.exp(log_height))
        parts = (
            KuijkenGilmorePotential(1.0, h, 0.0),
            KuijkenGilmorePotential(0.0, h, 1.0),
        )
        shapes = np.array([part.potential(grid) for part in parts])
        value, strengths = _fit_strengths(shapes, share)
        return value, strengths * variance

    # The likelihood is nearly flat in h, so look at the whole range first.
    trial = np.linspace(np.log(20.0), np.log(3000.0), 26)
    values = [best(value)[0] for value in trial]
    middle = int(np.clip(np.argmin(values), 1, len(trial) - 2))
    refined = minimize_scalar(
        lambda value: best(value)[0],
        bounds=(trial[middle - 1], trial[middle + 1]),
        method="bounded",
        options={"xatol": 1e-5},
    )
    surface, halo = best(refined.x)[1]
    fitted = KuijkenGilmorePotential(
        float(surface), float(np.exp(refined.x)), float(halo)
    )
    return fitted, float(np.sqrt(variance))
