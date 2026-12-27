"""Checks on the cuts, the parallax correction and the chemical split."""

import numpy as np
import pytest

from dualgrav.kinematics import SUN_HEIGHT_PC, SUN_RADIUS_PC
from dualgrav.sample import (
    DividingLine,
    cut_masks,
    density_minimum,
    fit_dividing_line,
    galactic_position,
    parallax_zero_point,
)


def test_zero_point_matches_the_published_table():
    # Lindegren et al. (2021), Tables 9 and 10, at G = 12.9. A colour of 1.48 on
    # the ecliptic leaves only the first term and -1/3 of the third.
    result = parallax_zero_point(
        np.full(2, 12.9),
        np.array([1.48, np.nan]),
        np.array([np.nan, 1.48]),
        np.zeros(2),
        np.array([31, 95]),
    )
    expected = [(-19.53 - 15.86 / 3) / 1000, (-18.99 - 15.90 / 3) / 1000]
    assert result == pytest.approx(expected, abs=1e-6)


def test_zero_point_keeps_its_reference_values():
    # Values from gaiadr3-zeropoint 0.1.0, in mas.
    result = parallax_zero_point(
        np.array([9.0, 12.5, 12.0]),
        np.array([1.35, 1.45, np.nan]),
        np.array([np.nan, np.nan, 1.40]),
        np.array([60.0, 30.0, -20.0]),
        np.array([31, 31, 95]),
    )
    assert result == pytest.approx([-0.027152, -0.015299, -0.014813], abs=1e-6)


def test_zero_point_is_missing_outside_its_range():
    result = parallax_zero_point(
        np.array([5.0, 12.0, 12.0]),
        np.array([1.45, 1.95, 1.45]),
        np.full(3, np.nan),
        np.zeros(3),
        np.array([31, 31, 3]),
    )
    assert np.isnan(result).all()


def test_stars_without_a_zero_point_do_not_affect_others():
    # The package itself raises an error for a two-parameter solution (3).
    result = parallax_zero_point(
        np.array([12.9, 12.9, 5.0]),
        np.full(3, 1.48),
        np.full(3, np.nan),
        np.zeros(3),
        np.array([3, 31, 31]),
    )
    assert np.isnan(result).tolist() == [True, False, True]


def test_position_in_simple_directions():
    distance, height = galactic_position(
        1000 / np.array([SUN_RADIUS_PC, SUN_RADIUS_PC, 1000.0, 500.0]),
        np.array([0.0, 180.0, 90.0, 0.0]),
        np.array([0.0, 0.0, 0.0, 90.0]),
    )
    # The Sun, the centre and the point below the Sun make a right-angled triangle.
    # The centre is in the plane, and the point as far behind the Sun is twice as high.
    sine = SUN_HEIGHT_PC / SUN_RADIUS_PC
    cosine = np.sqrt(1 - sine**2)
    along = SUN_RADIUS_PC * cosine
    assert distance == pytest.approx([along, along, 1000, 500 * sine], abs=1e-9)
    assert height == pytest.approx(
        [0, 2 * SUN_HEIGHT_PC, SUN_HEIGHT_PC, 500 * cosine + SUN_HEIGHT_PC], abs=1e-9
    )


def test_each_cut_rejects_only_its_own_star():
    good = {
        "l_deg": 90.0,
        "planar_distance": 1000.0,
        "height": -400.0,
        "g_rvs": 11.0,
        "parallax": 1.0,
        "parallax_error": 0.02,
        "ruwe": 1.0,
    }
    bad = {
        "longitude": {"l_deg": 120.0},
        "distance": {"planar_distance": 2100.0},
        "height": {"height": 150.0},
        "brightness": {"g_rvs": 13.5},
        "parallax_error": {"parallax_error": 0.11},
        "ruwe": {"ruwe": 1.5},
    }
    stars = [good, *(good | change for change in bad.values())]
    masks = cut_masks(**{name: np.array([s[name] for s in stars]) for name in good})
    assert list(masks) == list(bad)
    for index, name in enumerate(bad, start=1):
        assert np.flatnonzero(~masks[name]).tolist() == [index]


def test_split_leaves_out_the_gap_and_is_level_outside_the_range():
    line = DividingLine(0.1, -0.1, (-0.5, 0.0))
    assert line.alpha(np.array([-1.0, -0.5, 0.0, 0.4])) == pytest.approx(
        [0.15, 0.15, 0.1, 0.1]
    )
    high, low = line.split(np.zeros(4), np.array([0.13, 0.12, 0.08, 0.07]))
    assert high.tolist() == [True, False, False, False]
    assert low.tolist() == [False, False, False, True]


def test_minimum_lies_midway_between_equal_peaks():
    rng = np.random.default_rng(1)
    alpha = np.concatenate([rng.normal(mean, 0.02, 100_000) for mean in (0.05, 0.25)])
    assert density_minimum(alpha) == pytest.approx(0.15, abs=0.01)


def test_one_population_has_no_minimum():
    assert density_minimum(np.random.default_rng(1).normal(0.1, 0.03, 100_000)) is None


def test_stray_stars_do_not_make_a_peak():
    rng = np.random.default_rng(1)
    groups = [rng.normal(0.03, 0.02, 10_000), np.full(20, -0.1)]
    assert density_minimum(np.concatenate(groups)) is None
    groups.append(rng.normal(0.2, 0.02, 2_000))
    assert 0.08 < density_minimum(np.concatenate(groups)) < 0.16


def test_fit_recovers_a_known_line():
    rng = np.random.default_rng(1)
    metallicity = rng.uniform(-0.8, 0.0, 400_000)
    offset = rng.choice([-0.08, 0.08], metallicity.size)
    alpha = 0.12 - 0.1 * metallicity + offset + rng.normal(0, 0.02, metallicity.size)
    line, points = fit_dividing_line(metallicity, alpha, np.linspace(-0.8, 0.0, 9))
    assert len(points) == 8
    assert line.intercept == pytest.approx(0.12, abs=0.01)
    assert line.slope == pytest.approx(-0.1, abs=0.02)
