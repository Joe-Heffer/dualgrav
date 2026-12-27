"""Checks on the size of the tilt term and of the difference in mean radius."""

import numpy as np
import pytest

from dualgrav.estimators import jeans_from_stars
from dualgrav.kinematics import (
    SUN_RADIUS_PC,
    galactocentric_motion,
    radial_noise,
    vertical_velocity,
)
from dualgrav.mock import MeasurementErrors, Stars, observe
from dualgrav.tilt import (
    Measured,
    ScaleLengths,
    aligned_cross_term,
    radius_effect,
    remove_flow,
    tilt_term,
    window_mean,
)
from dualgrav.units import KMS_TO_PC_PER_MYR

MEASUREMENTS = ("ra", "dec", "parallax", "pmra", "pmdec", "radial_velocity")


def test_motion_matches_astropy():
    # Made with SkyCoord.galactic in astropy and the constants in kinematics.
    arguments = (
        np.array([320.0, 40.0, 350.0]),
        np.array([45.0, 60.0, 5.0]),
        1000 / np.array([1000.0, 1500.0, 800.0]),
        np.array([3.0, -5.0, 10.0]),
        np.array([-4.0, 2.0, 7.0]),
        np.array([-20.0, 35.0, -60.0]),
    )
    motion = galactocentric_motion(*arguments)
    assert motion["radius"] == pytest.approx([8235.550, 9339.188, 8171.330], abs=0.05)
    assert motion["azimuth"] == pytest.approx([0.121484, 0.111568, 0.061405], abs=1e-5)
    assert motion["v_radius"] == pytest.approx([12.8349, 20.4187, 51.0065], abs=3e-3)
    assert motion["v_z"] == pytest.approx(vertical_velocity(*arguments), abs=1e-3)


def test_circular_orbits_have_no_radial_velocity():
    rng = np.random.default_rng(1)
    stars = Stars(rng.uniform(-1200, 1200, 1000), rng.normal(0, 40, 1000))
    seen = observe(stars, 0.0, MeasurementErrors(), rng)
    motion = galactocentric_motion(*(seen[name] for name in MEASUREMENTS))
    # The published axes are rounded, and are perpendicular only to about 1e-7.
    assert np.abs(motion["v_radius"]).max() < 1e-4


@pytest.mark.parametrize(
    "errors",
    [
        MeasurementErrors(parallax=0.01),
        MeasurementErrors(proper_motion=0.3),
        MeasurementErrors(radial_velocity=5.0),
    ],
)
def test_radial_noise_matches_scatter(errors):
    """The first-order variance and covariance match those from random errors."""
    n = 100_000
    stars = Stars(np.full(n, 700.0), np.random.default_rng(1).normal(0, 20, n))
    # The same random seed gives the same stars with and without errors.
    exact, seen = (
        observe(stars, 30.0, e, np.random.default_rng(2))
        for e in (MeasurementErrors(), errors)
    )
    true, found = (
        galactocentric_motion(*(columns[name] for name in MEASUREMENTS))
        for columns in (exact, seen)
    )
    radial, vertical = (found[name] - true[name] for name in ("v_radius", "v_z"))
    variance, covariance = radial_noise(seen)
    assert np.mean(radial**2) == pytest.approx(variance.mean(), rel=0.05)
    noise = np.std(radial * vertical) / np.sqrt(n)
    assert np.mean(radial * vertical) == pytest.approx(covariance.mean(), abs=4 * noise)
    assert abs(covariance.mean()) > 8 * noise  # the check can tell it from zero


def test_window_mean_uses_the_weights_of_the_jeans_estimate():
    """The tilt term can only be added to the estimate if the weights match.

    For stars with v² = z² + constant and uniform density, the Jeans estimate is the
    average of ∂v²/∂z = 2 z with those weights.
    """
    z = np.linspace(200.0, 600.0, 200_001)
    v = np.sqrt(z**2 + 1e6)
    estimate, _ = jeans_from_stars(z, v, 400.0, 200.0, subtract_mean=False)
    assert window_mean(2 * z, z, 400.0, 200.0).value == pytest.approx(
        estimate, rel=1e-4
    )


def test_window_mean_error_matches_scatter():
    rng = np.random.default_rng(1)
    results = [
        window_mean(rng.normal(3, 2, 400), rng.uniform(200, 600, 400), 400.0, 200.0)
        for _ in range(2000)
    ]
    values = np.array([result.value for result in results])
    assert values.mean() == pytest.approx(3, abs=0.02)
    assert values.std() == pytest.approx(
        np.mean([result.error for result in results]), rel=0.06
    )


def test_remove_flow_leaves_only_the_spread():
    rng = np.random.default_rng(1)
    x, y = rng.uniform(7000, 9000, 1000), rng.uniform(0, 0.3, 1000)
    flow = 5 + 0.01 * x - 30 * y
    assert remove_flow(flow, [x, y]) == pytest.approx(np.zeros(1000), abs=1e-9)
    assert np.abs(remove_flow(flow, [y])).max() > 1


def test_tilt_term_matches_numerical_gradient():
    """The formula equals (1/(R ν)) ∂(R ν C)/∂R for exponential ν and C."""
    lengths = ScaleLengths(Measured(2600.0, 0.0), Measured(4500.0, 0.0))

    def flux(radius):
        return radius * np.exp(-radius / 2600.0) * 40 * np.exp(-radius / 4500.0)

    radius = 8200.0
    numerical = (flux(radius + 1) - flux(radius - 1)) / 2
    numerical /= radius * np.exp(-radius / 2600.0)
    cross = Measured(40 * np.exp(-radius / 4500.0), 0.0)
    term, sampling, scale = tilt_term(cross, radius, lengths)
    # From (km/s)²/pc to km/s/Myr.
    assert term == pytest.approx(numerical * KMS_TO_PC_PER_MYR, rel=1e-6)
    assert sampling == scale == 0


def test_tilt_term_errors_match_scatter():
    rng = np.random.default_rng(1)
    cross = Measured(50.0, 5.0)
    lengths = ScaleLengths(Measured(2600.0, 50.0), Measured(4500.0, 100.0))
    _, sampling, scale = tilt_term(cross, 8200.0, lengths)
    draws = [
        tilt_term(
            Measured(rng.normal(50, 5), 0.0),
            8200.0,
            ScaleLengths(
                Measured(rng.normal(2600, 50), 0.0),
                Measured(rng.normal(4500, 100), 0.0),
            ),
        )[0]
        for _ in range(20_000)
    ]
    assert np.std(draws) == pytest.approx(np.hypot(sampling, scale), rel=0.03)


def test_aligned_cross_term_matches_rotated_velocities():
    rng = np.random.default_rng(1)
    z = 1500.0
    angle = np.arctan2(z, SUN_RADIUS_PC)
    along, across = rng.normal(0, 60, 400_000), rng.normal(0, 35, 400_000)
    v_radius = along * np.cos(angle) - across * np.sin(angle)
    v_z = along * np.sin(angle) + across * np.cos(angle)
    expected = aligned_cross_term(v_radius.var(), v_z.var(), SUN_RADIUS_PC, z)
    assert np.mean(v_radius * v_z) == pytest.approx(expected, rel=0.03)
    assert aligned_cross_term(1.0, 1.0, SUN_RADIUS_PC, z) == 0


def test_radius_effect():
    """One scale length further out, the pull is smaller by a factor of e."""
    exact = Measured(2600.0, 0.0)
    change, error = radius_effect(2.0, exact, exact)
    assert change == pytest.approx(2 * (np.exp(-1) - 1))
    assert error == 0
    change, error = radius_effect(1.5, Measured(-26.0, 13.0), exact)
    assert change == pytest.approx(0.015, rel=0.01)
    assert error == pytest.approx(0.0075, rel=0.02)
