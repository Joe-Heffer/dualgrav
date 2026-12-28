"""Checks on the sizes of selection, smoothing and velocity errors."""

import numpy as np
import pytest

from dualgrav.estimators import jeans_central
from dualgrav.kinematics import (
    vertical_velocity_variance,
    vertical_velocity_variance_parts,
)
from dualgrav.potentials import DiscHaloPotential
from dualgrav.systematics import (
    fit_sigma_squared,
    selection_error,
    smoothing_share,
    velocity_error_share,
)
from dualgrav.units import KMS_TO_PC_PER_MYR

POTENTIAL = DiscHaloPotential()
DZ = 0.5


def steady(sigma_kms, height, gradient_per_kpc=0.0):
    """Density by offset and velocity, seen with an exponential loss of stars."""
    v = np.linspace(-300, 300, 3001)
    z = height + DZ * np.array([-1.0, 0.0, 1.0])
    sigma = sigma_kms * KMS_TO_PC_PER_MYR
    f = np.exp(-(v**2 / 2 + POTENTIAL.potential(z)[:, None]) / sigma**2)
    return f * np.exp(gradient_per_kpc / 1000 * z)[:, None], v


def pull(f, v):
    return float(jeans_central(f, v, DZ)) / KMS_TO_PC_PER_MYR


@pytest.mark.parametrize("sigma", [12.0, 25.0, 37.0])
def test_selection_error_matches_the_estimator(sigma):
    seen = pull(*steady(sigma, 400.0, 0.1)) - pull(*steady(sigma, 400.0))
    assert selection_error(sigma, 0.1) == pytest.approx(seen, rel=1e-3)


@pytest.mark.parametrize("sigma", [12.0, 25.0])
def test_velocity_errors_raise_the_estimate(sigma):
    """Blurring the velocities changes the estimate by the share given."""
    error = 5.0
    f, v = steady(sigma, 400.0)
    kernel = np.exp(-((v / (error * KMS_TO_PC_PER_MYR)) ** 2) / 2)
    blurred = np.array([np.convolve(row, kernel, "same") for row in f])
    share = pull(blurred, v) / pull(f, v) - 1
    assert velocity_error_share(error, sigma) == pytest.approx(share, rel=1e-4)


def test_velocity_error_share_uses_the_mean_square():
    assert velocity_error_share(np.array([3.0, 5.0]), 10.0) == pytest.approx(0.17)


class Quadratic:
    """Potential of a uniform density, where a steady state is a Gaussian."""

    rate = 0.05

    def potential(self, z):
        """Return ω²z²/2."""
        return self.rate**2 * np.asarray(z) ** 2 / 2

    def acceleration(self, z):
        """Return -ω²z."""
        return -(self.rate**2) * np.asarray(z)


@pytest.mark.parametrize(("smooth_z", "smooth_v"), [(100, 4), (100, 0), (0, 4)])
def test_smoothing_in_a_uniform_density(smooth_z, smooth_v):
    """The Gaussian widens by the squares of both smoothings."""
    sigma = 15.0 * KMS_TO_PC_PER_MYR
    thickness = (sigma / Quadratic.rate) ** 2
    exact = (sigma**2 + (smooth_v * KMS_TO_PC_PER_MYR) ** 2) / (
        Quadratic.rate**2 * (thickness + smooth_z**2)
    ) - 1
    share = smoothing_share(Quadratic(), 15.0, [400.0, 800.0], smooth_z, smooth_v)
    assert share == pytest.approx(exact, abs=1e-5)


def test_no_smoothing_changes_nothing():
    assert smoothing_share(POTENTIAL, 12.0, 400.0, 0, 0) == pytest.approx(0, abs=1e-4)


def test_sigma_squared_fit_recovers_a_shared_selection_gradient():
    sigmas = np.array([12.0, 18.0, 25.0, 35.0])
    truth = np.array([[-1.5, -1.6], [1.4, 1.7]])
    gradient = np.array([[0.1, 0.0], [-0.2, 0.05]])
    seen = truth + selection_error(sigmas, 1.0)[:, None, None] * gradient
    acceleration, fitted = fit_sigma_squared(sigmas, seen)
    assert acceleration == pytest.approx(truth, abs=1e-12)
    assert fitted == pytest.approx(gradient, abs=1e-12)


def test_two_populations_give_the_quoted_weights():
    """12 and 25 km/s give 1.30 of the cold estimate minus 0.30 of the hot one."""
    cold, _ = fit_sigma_squared([12.0, 25.0], [1.0, 0.0])
    hot, _ = fit_sigma_squared([12.0, 25.0], [0.0, 1.0])
    assert float(cold) == pytest.approx(1.30, abs=0.005)
    assert float(hot) == pytest.approx(-0.30, abs=0.005)


def star(**changes):
    values = {
        "ra_deg": 320.0,
        "dec_deg": 45.0,
        "parallax": 1.0,
        "pmra": 3.0,
        "pmdec": -4.0,
        "parallax_error": 0.0,
        "pmra_error": 0.0,
        "pmdec_error": 0.0,
        "radial_velocity_error": 0.0,
    } | changes
    return {name: np.array([value]) for name, value in values.items()}


@pytest.mark.parametrize(
    ("changes", "source"),
    [
        ({"radial_velocity_error": 2.0}, "radial_velocity"),
        ({"pmra_error": 0.1, "pmdec_error": 0.2}, "proper_motion"),
        ({"parallax_error": 0.05}, "parallax"),
    ],
)
def test_each_measurement_fills_its_own_part(changes, source):
    parts = vertical_velocity_variance_parts(**star(**changes))
    total = vertical_velocity_variance(**star(**changes))
    assert total > 0
    assert parts.pop(source) == pytest.approx(total)
    assert all(part == 0 for part in parts.values())


def test_correlations_have_their_own_part():
    errors = {"parallax_error": 0.05, "pmra_error": 0.1, "parallax_pmra_corr": 0.5}
    parts = vertical_velocity_variance_parts(**star(**errors))
    alone = parts["parallax"] * parts["proper_motion"]
    assert abs(parts["correlations"]) == pytest.approx(np.sqrt(alone))
