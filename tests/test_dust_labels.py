"""Checks of the label test on mock stars with a known answer."""

import sys
from pathlib import Path

import numpy as np
import pytest

from dualgrav.selection import logistic

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

import dust_labels as labels


def giants(n: int, kept_behind_dust: float, seed: int = 1) -> labels.Table:
    """High-α stars that keep their label less often behind thick dust.

    Dusty stars also lie nearer the dividing line, where labels change easily.
    """
    rng = np.random.default_rng(seed)
    dust_class = rng.choice(3, n, p=[0.8, 0.1, 0.1])
    above = rng.uniform(0.0, 0.12, n) / (1 + 2 * (dust_class == labels.THICK))
    m_h = rng.uniform(-0.8, 0.0, n)
    chance = logistic(-1.0 + 4.0 * above / 0.1)
    chance *= np.where(dust_class == labels.THICK, kept_behind_dust, 1.0)
    return {
        "m_h": m_h,
        "above_line": above,
        "g_mag": rng.uniform(9, 14, n),
        "dust_class": dust_class,
        "seen_high": rng.random(n) < chance,
        "patch": rng.integers(0, 60, n),
    }


@pytest.mark.parametrize("truth", [0.27, 1.0])
@pytest.mark.parametrize("with_brightness", [False, True])
def test_ratio_recovers_the_effect_of_dust_alone(truth, with_brightness):
    stars = giants(200_000, truth)
    found = labels.label_ratio(stars, with_brightness=with_brightness)
    assert found == pytest.approx(truth, abs=0.03)
    # The plain ratio is wrong, because dusty stars are nearer the line.
    thick, clear = (stars["dust_class"] == k for k in (labels.THICK, 0))
    plain = stars["seen_high"][thick].mean() / stars["seen_high"][clear].mean()
    assert plain < truth - 0.03


def test_medium_dust_has_no_effect_in_the_mock():
    stars = giants(200_000, 0.27)
    assert labels.label_ratio(stars, 1) == pytest.approx(1.0, abs=0.03)


def test_small_samples_can_tell_the_two_extremes_apart():
    """About as many dusty stars as the main test has."""
    for truth, expected in (
        (0.27, "wrong labels are the main cause"),
        (1.0, "wrong labels are not the main cause"),
    ):
        stars = giants(400, truth)
        stars["above_line"] += 0.1
        rng = np.random.default_rng(2)
        thick = stars["dust_class"] == labels.THICK
        stars["seen_high"] = rng.random(400) < np.where(thick, truth, 1.0) * 0.97
        low, high, empty = labels.interval(stars, 200, 1)
        assert low < high
        assert empty == 0
        assert labels.reading(low, high) == expected


def test_reading_follows_the_rule():
    assert labels.reading(0.1, 0.63) == "wrong labels are the main cause"
    assert labels.reading(0.65, 1.1) == "wrong labels are not the main cause"
    assert labels.reading(0.5, 0.8) == "undecided"
