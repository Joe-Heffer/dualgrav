"""Checks on the vertical velocities of stars."""

import numpy as np
import pytest

from dualgrav.kinematics import (
    CORRELATIONS,
    SUN_VERTICAL_VELOCITY_KMS,
    vertical_velocity,
    vertical_velocity_variance,
)
from dualgrav.mock import MeasurementErrors, Stars, observe
from dualgrav.sample import galactic_position
from dualgrav.units import KMS_TO_PC_PER_MYR

MOTION = ("ra", "dec", "parallax", "pmra", "pmdec")


def test_vertical_velocity_matches_astropy():
    # W relative to the Sun, from SkyCoord.galactic.velocity in astropy.
    result = vertical_velocity(
        np.array([320.0, 40.0, 350.0]),
        np.array([45.0, 60.0, 5.0]),
        1000 / np.array([1000.0, 1500.0, 800.0]),
        np.array([3.0, -5.0, 10.0]),
        np.array([-4.0, 2.0, 7.0]),
        np.array([-20.0, 35.0, -60.0]),
    )
    expected = np.array([-22.25753, -1.47633, 47.47819]) + SUN_VERTICAL_VELOCITY_KMS
    assert result == pytest.approx(expected, abs=2e-3)


def test_perfect_measurements_return_the_same_stars():
    """Height and vertical velocity survive the trip through Gaia coordinates."""
    rng = np.random.default_rng(1)
    stars = Stars(rng.uniform(-1200, 1200, 1000), rng.normal(0, 40, 1000))
    seen = observe(stars, 30.0, MeasurementErrors(), rng)
    velocity = vertical_velocity(
        *(seen[name] for name in MOTION), seen["radial_velocity"]
    )
    distance, height = galactic_position(seen["parallax"], seen["b"])
    assert height == pytest.approx(stars.z, abs=1e-6)
    assert velocity * KMS_TO_PC_PER_MYR == pytest.approx(stars.v, abs=1e-3)
    assert distance.min() > 500
    assert distance.max() < 2000


@pytest.mark.parametrize(
    "errors",
    [
        MeasurementErrors(parallax=0.01),
        MeasurementErrors(proper_motion=0.3),
        MeasurementErrors(radial_velocity=2.0),
    ],
)
def test_velocity_variance_matches_scatter(errors):
    """The first-order variance matches the scatter from each source of error."""
    n = 40_000
    rng = np.random.default_rng(1)
    stars = Stars(np.full(n, 700.0), rng.normal(0, 20, n))
    seen = observe(stars, 30.0, errors, rng)
    velocity = vertical_velocity(
        *(seen[name] for name in MOTION), seen["radial_velocity"]
    )
    error_names = ("parallax", "pmra", "pmdec", "radial_velocity")
    variance = vertical_velocity_variance(
        *(seen[name] for name in MOTION),
        *(seen[f"{name}_error"] for name in error_names),
    )
    scatter = np.mean((velocity - stars.v / KMS_TO_PC_PER_MYR) ** 2)
    assert scatter == pytest.approx(variance.mean(), rel=0.05)


@pytest.mark.parametrize("sign", [1, -1])
@pytest.mark.parametrize("name", CORRELATIONS)
def test_velocity_variance_matches_correlated_scatter(name, sign):
    """Each correlation changes the variance as it changes the scatter."""
    n = 100_000
    rng = np.random.default_rng(1)
    # A fast star with one position, so that every error matters.
    ra, dec, parallax, pmra, pmdec = 320.0, 45.0, 1.0, 12.0, 9.0
    true = np.array([parallax, pmra, pmdec])
    errors = np.array([0.01, 0.1, 0.1])
    correlation = 0.7 * sign
    matrix = np.eye(3)
    pair = [("parallax", "pmra", "pmdec").index(part) for part in name.split("_")[:2]]
    matrix[pair[0], pair[1]] = matrix[pair[1], pair[0]] = correlation
    seen = rng.multivariate_normal(true, matrix * np.outer(errors, errors), n).T
    velocity = vertical_velocity(ra, dec, *seen, np.zeros(n))
    arguments = (ra, dec, *true, *errors, 0.0)
    variance = vertical_velocity_variance(*arguments, **{name: correlation})
    # The variance of a Gaussian sample has a relative error of sqrt(2/n) = 0.45%.
    # The parallax error of 1% adds second-order terms of about 0.01%.
    assert velocity.var() == pytest.approx(variance, rel=0.02)
    # The check can tell the result from that for independent errors.
    independent = vertical_velocity_variance(*arguments)
    assert abs(velocity.var() / independent - 1) > 0.1
