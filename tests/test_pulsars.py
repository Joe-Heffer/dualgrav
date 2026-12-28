"""Tests for published pulsar timing constraints and shared-error detectability."""

import math

import numpy as np
import pytest
from scipy.stats import norm

from dualgrav.pulsars import (
    DONLON_2024_BINARY_SIGMAS_KMS_MYR,
    DONLON_2025_ASYMMETRY_F1,
    DONLON_2025_ASYMMETRY_F3,
    DONLON_2025_LORENTZIAN_SCATTER_KMS_MYR,
    MM_PER_S_PER_YR_TO_KMS_PER_MYR,
    PulsarConstraint,
    asymmetry_uncertainty,
    inverse_variance_precision,
    log10_relative_uncertainty,
    minimum_detectable_error,
    minimum_detectable_error_power,
    published_pulsar_constraints,
    required_pulsars_for_target,
)


def test_unit_identity_mm_s_yr_to_kms_myr():
    # 1 mm/s = 1e-6 km/s, 1 yr = 1e-6 Myr, so the ratio is exactly 1.
    assert MM_PER_S_PER_YR_TO_KMS_PER_MYR == (1e-6 / 1e-6)


def test_pulsar_constraint_methods_and_validation():
    c = PulsarConstraint(
        name="test",
        source="source",
        quantity="rho_0",
        value=0.10,
        stat_sigma=0.008,
        sys_sigma=0.006,
        unit="M_sun/pc^3",
        n_pulsars=40,
    )
    assert math.isclose(c.total_sigma(), 0.010, rel_tol=1e-12)
    assert math.isclose(c.relative_sigma(include_sys=False), 0.08, rel_tol=1e-12)
    assert math.isclose(c.relative_sigma(include_sys=True), 0.10, rel_tol=1e-12)

    zero = PulsarConstraint("z", "s", "q", 0.0, 0.1, 0.0, "u", 1)
    with pytest.raises(ValueError, match="zero"):
        zero.relative_sigma()


def test_log10_relative_uncertainty():
    assert math.isclose(
        log10_relative_uncertainty(0.06), math.log(10.0) * 0.06, rel_tol=1e-12
    )
    with pytest.raises(ValueError, match="non-negative"):
        log10_relative_uncertainty(-0.01)


def test_published_constraints_sanity():
    items = published_pulsar_constraints()
    names = {c.name for c in items}
    assert "d24_oort_limit" in names
    assert "d25_headline_rho0" in names
    assert "d26_divergence_50" in names
    assert len(DONLON_2024_BINARY_SIGMAS_KMS_MYR) == 26
    assert min(DONLON_2024_BINARY_SIGMAS_KMS_MYR) == 0.12
    assert DONLON_2025_LORENTZIAN_SCATTER_KMS_MYR == 1.6
    assert DONLON_2025_ASYMMETRY_F1 == (-0.5, 0.2)
    assert DONLON_2025_ASYMMETRY_F3 == (0.3, 0.5)

    by_name = {c.name: c for c in items}
    d25 = by_name["d25_headline_rho0"]
    assert math.isclose(d25.relative_sigma(include_sys=False), 0.008 / 0.108)
    assert math.isclose(
        d25.relative_sigma(include_sys=True), math.hypot(0.008, 0.011) / 0.108
    )


def test_minimum_detectable_error_and_power():
    assert math.isclose(minimum_detectable_error(0.04, 0.03, n_sigma=3.0), 0.15)
    with pytest.raises(ValueError, match="non-negative"):
        minimum_detectable_error(-0.1)
    with pytest.raises(ValueError, match="positive"):
        minimum_detectable_error(0.1, n_sigma=0.0)

    expected_mult = float(norm.ppf(0.975) + norm.ppf(0.80))
    assert math.isclose(
        minimum_detectable_error_power(0.10, 0.0, alpha=0.05, power=0.80),
        0.10 * expected_mult,
        rel_tol=1e-12,
    )
    with pytest.raises(ValueError, match="alpha"):
        minimum_detectable_error_power(0.1, alpha=1.0)
    with pytest.raises(ValueError, match="power"):
        minimum_detectable_error_power(0.1, power=0.0)


def test_inverse_variance_precision_limits():
    # Equal errors give σ / √N.
    assert math.isclose(inverse_variance_precision([2.0] * 16), 0.5, rel_tol=1e-12)
    # Large intrinsic scatter dominates and gives scatter / √N.
    assert math.isclose(
        inverse_variance_precision([0.01] * 25, scatter=10.0), 2.0, rel_tol=1e-4
    )
    # A zero-error measurement yields zero combined uncertainty.
    assert inverse_variance_precision([0.0, 1.0]) == 0.0
    with pytest.raises(ValueError, match="non-empty"):
        inverse_variance_precision([])
    with pytest.raises(ValueError, match="non-negative"):
        inverse_variance_precision([1.0, -1.0])


def test_asymmetry_uncertainty_envelope():
    assert float(asymmetry_uncertainty(0.0)) == 0.0
    z = np.array([400.0, 800.0])
    s_neg = asymmetry_uncertainty(z, rho_13=-1.0)
    s_zero = asymmetry_uncertainty(z, rho_13=0.0)
    s_pos = asymmetry_uncertainty(z, rho_13=1.0)
    assert np.all(s_neg <= s_zero)
    assert np.all(s_zero <= s_pos)
    # Check exact value at 1 kpc: sqrt(0.2^2 + 0.5^2).
    assert math.isclose(
        float(asymmetry_uncertainty(1000.0, 0.2, 0.5, 0.0)),
        math.hypot(0.2, 0.5),
        rel_tol=1e-12,
    )
    # Odd/even height symmetry.
    assert math.isclose(
        float(asymmetry_uncertainty(-400.0)), float(asymmetry_uncertainty(400.0))
    )
    with pytest.raises(ValueError, match="non-negative"):
        asymmetry_uncertainty(400.0, sigma_f1=-0.1)
    with pytest.raises(ValueError, match="rho_13"):
        asymmetry_uncertainty(400.0, rho_13=1.2)


def test_required_pulsars_for_target():
    # Halving the statistical error requires 4x as many pulsars with zero sys floor.
    req = required_pulsars_for_target(
        current_n=48, current_stat_rel=0.10, target_mde=0.15, sys_rel=0.0, n_sigma=3.0
    )
    assert math.isclose(req, 48 * 4, rel_tol=1e-12)
    # Systematic floor above target/n_sigma is unreachable.
    assert math.isinf(
        required_pulsars_for_target(
            current_n=48,
            current_stat_rel=0.074,
            target_mde=0.10,
            sys_rel=0.05,
            n_sigma=3.0,
        )
    )
    with pytest.raises(ValueError, match="positive"):
        required_pulsars_for_target(0, 0.1, 0.1)
    with pytest.raises(ValueError, match="non-negative"):
        required_pulsars_for_target(10, -0.1, 0.1)
    with pytest.raises(ValueError, match="positive"):
        required_pulsars_for_target(10, 0.1, 0.1, n_sigma=0.0)
