"""Share of stars that a catalogue keeps, by position on the sky and by dust.

A Jeans estimate uses the slope of star numbers with height. If the share of stars
kept changes with height, the slope is wrong. These functions fit that share, so that
each star can be given a weight of one over it. See docs/methods/selection-model.md.
"""

import numpy as np
from numpy.typing import NDArray


def smoothed_share(
    kept: NDArray[np.bool_],
    cell: NDArray[np.int64],
    parent: NDArray[np.int64],
    n_cells: int,
    strength: float,
    weights: NDArray[np.float64] | None = None,
) -> NDArray[np.float64]:
    """Share of stars kept in each cell, pulled towards a larger cell around it.

    A cell with few stars has a noisy share. Adding ``strength`` stars that have the
    share of the surrounding cell steadies it.

    Args:
        kept: Whether each star was kept.
        cell: Cell of each star.
        parent: Surrounding cell of every cell, by cell number.
        n_cells: Number of cells.
        strength: Number of stars added to each cell.
        weights: Number of times to count each star. The default is one.

    Returns:
        The share by cell. Where the surrounding cell has no stars, it is the share
        of all stars.
    """
    w = np.ones(kept.size) if weights is None else weights
    total = np.bincount(cell, w, n_cells)
    good = np.bincount(cell, w * kept, n_cells)
    n_parents = int(parent.max()) + 1
    around = np.bincount(parent, total, n_parents)
    around_share = np.divide(
        np.bincount(parent, good, n_parents),
        around,
        out=np.full(n_parents, good.sum() / total.sum()),
        where=around > 0,
    )
    return (good + strength * around_share[parent]) / (total + strength)


def fit_logistic(
    design: NDArray[np.float64],
    outcome: NDArray[np.bool_],
    weights: NDArray[np.float64] | None = None,
    ridge: float = 1e-2,
) -> NDArray[np.float64]:
    """Fit a logistic regression by Newton's method.

    The chance of the outcome is 1/(1 + exp(-X β)). A small penalty, ``ridge``/2
    times the sum of β², keeps the fit finite if a group of stars all have the same
    outcome.

    Args:
        design: X, by (star, term).
        outcome: Whether each star has the outcome.
        weights: Number of times to count each star. The default is one.
        ridge: Size of the penalty. It is worth less than one star.

    Returns:
        β, one value for each term.
    """
    w = np.ones(outcome.size) if weights is None else weights
    beta = np.zeros(design.shape[1])

    def loss(values: NDArray[np.float64]) -> float:
        eta = design @ values
        likelihood = w @ (outcome * eta - np.logaddexp(0.0, eta))
        return float(ridge / 2 * values @ values - likelihood)

    current = loss(beta)
    for _ in range(100):
        chance = logistic(design @ beta)
        slope = design.T @ (w * (outcome - chance)) - ridge * beta
        curve = (design * (w * chance * (1 - chance))[:, None]).T @ design
        step = np.linalg.solve(curve + ridge * np.eye(beta.size), slope)
        # The loss is convex, so a short enough step always lowers it.
        size = 1.0
        while loss(beta + size * step) > current and size > 1e-8:
            size /= 2
        beta = beta + size * step
        current = loss(beta)
        if np.abs(size * step).max() < 1e-8:
            return beta
    raise RuntimeError("the logistic fit did not converge")


def logistic(x: NDArray[np.float64]) -> NDArray[np.float64]:
    """Return 1/(1 + exp(-x)), without overflow."""
    return np.exp(-np.logaddexp(0.0, -x))


def cluster_ratio(
    found: NDArray[np.float64],
    predicted: NDArray[np.float64],
    cluster: NDArray[np.int64],
) -> tuple[float, float]:
    """Ratio of what was found to what was predicted, and its standard error.

    Stars in one patch of sky share their dust, so they are not independent. The
    error comes from the scatter between patches.

    Args:
        found: One for each star with the outcome, and zero for the rest.
        predicted: Predicted chance of the outcome for each star.
        cluster: Patch of sky of each star.
    """
    _, index = np.unique(cluster, return_inverse=True)
    n = int(index.max()) + 1
    if n < 2:
        raise ValueError("at least two patches are needed")
    ratio = found.sum() / predicted.sum()
    left = np.bincount(index, found - ratio * predicted, n)
    error = np.sqrt(n / (n - 1) * np.sum(left**2)) / predicted.sum()
    return float(ratio), float(error)
