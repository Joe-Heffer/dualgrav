"""Check the main findings of the Banik et al. (2017) comparison, at a faster setting.

Some of the paper's values are not reproduced. The last test records which. See
docs/results/toy-models.md.
"""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

import banik_figures as study

FAST = study.Settings(
    dt=1.0, spacing=20.0, disc_particles=100_000, tracer_particles=50_000
)
FITTED_EPSILON = 0.0506
"""From the run described in docs/results/toy-models.md."""


@pytest.fixture(scope="module")
def steady():
    return study.simulate_mode(0.0, FAST, study.MAIN_SIGMAS, fit=False)[0]


@pytest.fixture(scope="module")
def fitted():
    return study.simulate_mode(FITTED_EPSILON, FAST, study.SIGMAS, fit=True)


def test_stated_strength_swings_too_far(steady):
    moments, _ = study.simulate_mode(study.EPSILON, FAST, study.MAIN_SIGMAS, fit=False)
    model = study.swings(moments, steady)
    for sigma in study.MAIN_SIGMAS:
        paper = study.FIGURE_3["height", sigma][0]
        assert model["height", sigma][0] > 2.5 * paper


def test_fitted_strength_gives_the_hot_swings(steady, fitted):
    rows = study.compare_swings("fitted", study.swings(fitted[0], steady))
    hot = [row for row in rows if row["sigma_kms"] == 50.0]
    assert len(hot) == 16
    assert all(row["matches"] for row in hot)


def test_populations_err_together_at_100_and_150_myr(fitted):
    at = {
        time: [
            row["error_percent"]
            for row in fitted[1]
            if row["time_myr"] == time and row["height_pc"] == study.HEIGHT
        ]
        for time in (100.0, 150.0)
    }
    assert max(at[100.0]) < -5
    assert min(at[150.0]) > 0
    assert np.ptp(at[100.0]) < 5


def test_main_claim_is_not_reproduced(fitted):
    """The coldest population is almost right, not 10% high."""
    claim = study.main_claim(fitted[1])
    assert not claim["reproduced"]
    cold, warm, hot = claim["errors_percent"]
    assert cold < 5
    assert 5 < warm < 15
    assert 5 < hot < 15
