"""The fits with other losses must agree with known answers and limits."""

import numpy as np
import pytest

from dualgrav.disturbances import breathing_kick, uniform_kick
from dualgrav.estimators import gradients, least_squares
from dualgrav.losses import (
    abundance_least_squares,
    least_absolute,
    least_arcsinh,
    least_squares_free_density,
)
from dualgrav.metrics import difference_correlation, windowed_rms
from dualgrav.populations import isothermal
from dualgrav.potentials import DiscHaloPotential
from dualgrav.simulation import Grid, simulate
from dualgrav.units import KMS_TO_PC_PER_MYR

V = np.linspace(-240, 240, 2401)
DZ = 2.0
OFFSETS = 400.0 + DZ * np.array([-1.0, 0.0, 1.0])
POTENTIAL = DiscHaloPotential()
TRUTH = float(POTENTIAL.acceleration(400.0))
LIMIT = 0.002 * KMS_TO_PC_PER_MYR


def steady(sigma):
    return isothermal(OFFSETS[:, None], V, sigma, POTENTIAL)


def leaning(sigma_kms, pull):
    """Return a population that looks steady under an acceleration of ``pull``."""
    sigma = sigma_kms * KMS_TO_PC_PER_MYR
    offsets = (OFFSETS - 400.0)[:, None]
    f = np.exp((pull * offsets - V**2 / 2) / sigma**2)
    return f / f[1].sum()


@pytest.fixture(scope="module")
def disturbed():
    grid = Grid(n_v=1201, dt=0.5, t_max=200.0, t_output=200.0)
    return [
        simulate(sigma, breathing_kick(), POTENTIAL, [400.0], grid)
        for sigma in (12.0, 25.0)
    ]


def test_steady_populations_give_the_true_acceleration():
    cold, hot = steady(12.0), steady(25.0)
    for alpha, logarithmic in ((1.0, False), (1e4, False), (100.0, True)):
        estimate = least_arcsinh([cold, hot], V, DZ, alpha, logarithmic=logarithmic)
        assert estimate == pytest.approx(TRUTH, abs=LIMIT)
    assert least_absolute([cold, hot], V, DZ) == pytest.approx(TRUTH, abs=LIMIT)
    assert abundance_least_squares(cold, hot, V, DZ) == pytest.approx(TRUTH, abs=LIMIT)


def test_free_density_needs_velocities_that_are_not_gaussian():
    assert np.isnan(least_squares_free_density(steady(25.0), V, DZ))
    # A mixture is steady and not Gaussian, so it has an answer.
    mixture = steady(12.0) + steady(25.0)
    estimate = least_squares_free_density(mixture, V, DZ)
    assert estimate == pytest.approx(TRUTH, abs=5 * LIMIT)


def test_free_density_ignores_selection_by_height(disturbed):
    """A selection gradient of 10% per kpc changes least squares, and not this fit.

    The two fits see the gradient through a difference over 2 dz. What is left is
    the curvature of f over that step times the selection, about 1e-6 of the answer.
    """
    hot = disturbed[1]
    kept = 1 + 1e-4 * hot.dz * np.array([-1.0, 0.0, 1.0])[:, None]
    (before, after), (plain, biased) = (
        [fit(f, hot.velocities, hot.dz)[0] for f in (hot.f[-1], hot.f[-1] * kept)]
        for fit in (least_squares_free_density, least_squares)
    )
    assert after == pytest.approx(before, rel=1e-6)
    assert biased - plain > 0.05 * KMS_TO_PC_PER_MYR


@pytest.mark.parametrize("logarithmic", [False, True])
def test_exact_minimum_beats_a_fine_scan(disturbed, logarithmic):
    cold, hot = disturbed
    pair = [run.f[-1, 0] / run.f[-1, 0, 1].sum() for run in (cold, hot)]
    v, dz = cold.velocities, cold.dz
    f = np.concatenate([p[1] for p in pair])
    slopes = [gradients(p, v, dz) for p in pair]
    flow = np.concatenate([v * dz_part for dz_part, _ in slopes])
    slope = np.concatenate([dv_part for _, dv_part in slopes])
    if logarithmic:
        used = f > 1e-9 * f.max()
        f, flow, slope = f[used], flow[used] / f[used], slope[used] / f[used]

    def loss(a, alpha):
        return (f * np.arcsinh(alpha * np.abs(flow + a * slope))).sum()

    for alpha in (10.0, 1e4):
        best = loss(least_arcsinh(pair, v, dz, alpha, logarithmic=logarithmic), alpha)
        assert best <= min(loss(a, alpha) for a in np.linspace(-4, 0, 2001)) + 1e-12


def test_abundance_ignores_selection_by_height(disturbed):
    cold, hot = (run.f[-1, 0] for run in disturbed)
    v, dz = disturbed[0].velocities, disturbed[0].dz
    kept = 1 + 1e-4 * dz * np.array([-1.0, 0.0, 1.0])[:, None]
    before = abundance_least_squares(cold, hot, v, dz)
    after = abundance_least_squares(cold * kept, hot * kept, v, dz)
    assert after == pytest.approx(before, rel=1e-12)


def test_least_arcsinh_rejects_invalid_inputs():
    pair = [steady(12.0)]
    with pytest.raises(ValueError, match="alpha must be positive"):
        least_arcsinh(pair, V, DZ, 0.0)
    with pytest.raises(ValueError, match="alpha must be positive"):
        least_arcsinh(pair, V, DZ, -1.0)
    with pytest.raises(ValueError, match="offset, velocity"):
        least_arcsinh([steady(12.0)[None, ...]], V, DZ, 1.0)


def test_small_alpha_gives_the_absolute_loss(disturbed):
    cold, hot = (run.f[-1, 0] for run in disturbed)
    v, dz = disturbed[0].velocities, disturbed[0].dz
    assert least_arcsinh([cold, hot], v, dz, 1e-6) == pytest.approx(
        float(least_absolute([cold, hot], v, dz)), abs=LIMIT
    )


@pytest.mark.parametrize("logarithmic", [False, True])
@pytest.mark.parametrize("alpha", [1e-3, 10.0, 1e5])
def test_joint_fit_picks_the_cold_answer_and_not_an_average(alpha, logarithmic):
    pulls = -1.4, -1.6
    pair = [leaning(12.0, pulls[0]), leaning(25.0, pulls[1])]
    joint = least_arcsinh(pair, V, DZ, alpha, logarithmic=logarithmic)
    assert joint == pytest.approx(pulls[0], abs=5 * LIMIT)
    # With few enough cold stars, the hot population decides.
    pair[0] = pair[0] / 100
    joint = least_arcsinh(pair, V, DZ, alpha, logarithmic=logarithmic)
    assert joint == pytest.approx(pulls[1], abs=5 * LIMIT)


def test_unrelated_errors_correlate_with_their_difference_as_expected():
    rng = np.random.default_rng(5)
    first, second = 3 * rng.normal(size=100_000), rng.normal(size=100_000)
    actual, expected = difference_correlation(first, second)
    assert expected == pytest.approx(3 / np.sqrt(10), abs=0.005)
    assert actual == pytest.approx(expected, abs=0.005)
    # Errors that are the same apart from size are far from unrelated.
    shared, expected = difference_correlation(first, first / 2)
    assert shared == pytest.approx(1.0)
    assert expected < 0.9


@pytest.mark.parametrize(
    ("kick", "spacing", "expected"),
    [
        ("uniform", 2.0, {"absolute": 0.174, "abundance": 0.20}),
        ("breathing", 2.0, {"absolute": 0.124}),
        # The early script's time between snapshots is not known. 4 Myr was found
        # to fit, after 2 Myr did not.
        ("breathing", 4.0, {"free, hot": 0.230, "free, cold": 0.451}),
    ],
)
def test_early_figures_are_reproduced(kick, spacing, expected):
    """The tolerance is that of docs/methods/estimators.md. Never loosen it."""
    grid = Grid(n_v=1201, t_max=300.0, t_output=spacing)
    push = {"uniform": uniform_kick(), "breathing": breathing_kick()}[kick]
    cold, hot = (simulate(s, push, POTENTIAL, [400.0], grid) for s in (12.0, 25.0))
    v, dz = hot.velocities, hot.dz
    heights = np.linspace(-8000, 8000, 16_001)
    # Velocity integrals of the two differ by the ratio of their dispersions.
    totals = [
        s * np.exp(-POTENTIAL.potential(heights) / (s * KMS_TO_PC_PER_MYR) ** 2).sum()
        for s in (12.0, 25.0)
    ]
    estimates = {
        "absolute": lambda: least_absolute([hot.f], v, dz),
        "abundance": lambda: abundance_least_squares(
            cold.f / totals[0], hot.f / totals[1], v, dz
        ),
        "free, hot": lambda: least_squares_free_density(hot.f, v, dz),
        "free, cold": lambda: least_squares_free_density(cold.f, v, dz),
    }
    for name, early in expected.items():
        errors = (estimates[name]()[:, 0] - TRUTH) / KMS_TO_PC_PER_MYR
        rounding = 0.005 if name == "abundance" else 0.0005
        actual = windowed_rms(errors, hot.times, (100.0, 300.0))
        assert actual == pytest.approx(early, abs=0.002 + rounding), name
