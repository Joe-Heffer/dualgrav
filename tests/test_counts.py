"""Checks on the smooth models of star counts against height."""

import numpy as np
import pytest

from dualgrav.counts import fit_offset, fit_symmetric, weighted_pull
from dualgrav.estimators import jeans_from_stars

EDGES = np.arange(200.0, 1201.0, 50.0)
LOW = np.concatenate([-EDGES[:0:-1], EDGES[:-1]])
HIGH = np.concatenate([-EDGES[-2::-1], EDGES[1:]])
OFFSETS = np.arange(-100.0, 101.0, 1.0)


def exponential(scale, offset=0.0, stars_per_pc=100.0):
    """Expected counts for an exponential disc, at the middle of each bin."""
    middle = (LOW + HIGH) / 2
    return stars_per_pc * np.exp(-np.abs(middle - offset) / scale) * (HIGH - LOW)


def test_exact_exponential_is_recovered():
    counts = exponential(300.0)
    fit = fit_symmetric(LOW, HIGH, counts)
    assert fit.deviance == pytest.approx(0, abs=1e-8)
    assert fit.expected == pytest.approx(counts)
    assert fit.coefficients == pytest.approx([np.log(100), -1000 / 300, 0], abs=1e-6)


def test_loss_on_one_side_is_recovered():
    counts = exponential(300.0) * np.where(LOW > 0, 1.3, 1.0)
    fit = fit_symmetric(LOW, HIGH, counts, free_sides=True)
    assert fit.deviance == pytest.approx(0, abs=1e-8)
    assert fit.coefficients[-1] == pytest.approx(np.log(1.3))
    assert fit_symmetric(LOW, HIGH, counts).deviance > 100


@pytest.mark.parametrize("offset", [-300.0, 300.0])
def test_sides_are_split_at_the_assumed_mid_plane(offset):
    # Two bin centres lie between z = 0 and each offset.
    north = (LOW + HIGH) / 2 > offset
    counts = exponential(300.0, offset) * np.where(north, 1.3, 1.0)
    fit = fit_symmetric(LOW, HIGH, counts, offset=offset, free_sides=True)
    assert fit.deviance == pytest.approx(0, abs=1e-8)
    assert fit.coefficients[-1] == pytest.approx(np.log(1.3))


def test_empty_bins_are_allowed():
    counts = exponential(300.0)
    counts[0] = 0
    assert np.isfinite(fit_symmetric(LOW, HIGH, counts).deviance)


def test_shared_offset_is_recovered_from_two_populations():
    counts = [exponential(scale, 40.0) for scale in (250.0, 900.0)]
    best, low, high, fits = fit_offset(LOW, HIGH, counts, OFFSETS)
    assert best == 40
    assert low < 40 < high
    assert len(fits) == 2


def test_offset_error_bar_matches_the_scatter():
    rng = np.random.default_rng(1)
    expected = exponential(300.0, 30.0, 10.0)
    results = np.array(
        [
            fit_offset(LOW, HIGH, [rng.poisson(expected)], OFFSETS, degree=1)[:3]
            for _ in range(100)
        ]
    )
    best, low, high = results.T
    assert best.mean() == pytest.approx(30, abs=4 * best.std() / 10)
    assert ((high - low) / 2).mean() == pytest.approx(best.std(), rel=0.25)


def test_offset_at_the_edge_is_an_error():
    with pytest.raises(ValueError, match="edge"):
        fit_offset(LOW, HIGH, [exponential(300.0, 50.0)], np.arange(-10.0, 11.0))


def test_unweighted_pull_matches_the_jeans_estimate():
    rng = np.random.default_rng(1)
    z, v = rng.uniform(200, 600, 5000), rng.normal(0, 20, 5000)
    assert weighted_pull(z, v**2, 400.0, 200.0) == pytest.approx(
        jeans_from_stars(z, v, 400.0, 200.0, subtract_mean=False)
    )


def test_weights_undo_a_known_loss():
    # With one dispersion and density exp(-z/h), the true value is -sigma^2/h.
    rng = np.random.default_rng(1)
    sigma, scale = 20.0, 300.0
    z = 200 - scale * np.log(rng.uniform(np.exp(-400 / scale), 1, 400_000))
    kept_share = 0.4 + 0.6 * (z - 200) / 400
    kept = rng.random(z.size) < kept_share
    squares = np.full(kept.sum(), sigma**2)
    truth = -(sigma**2) / scale
    lossy, _ = weighted_pull(z[kept], squares, 400.0, 200.0)
    estimate, error = weighted_pull(
        z[kept], squares, 400.0, 200.0, 1 / kept_share[kept]
    )
    assert abs(lossy - truth) > 20 * error
    assert estimate == pytest.approx(truth, abs=4 * error)
