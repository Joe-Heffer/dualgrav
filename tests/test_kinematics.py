"""Checks on the vertical velocities of stars."""

import numpy as np
import pytest

from dualgrav.kinematics import (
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
