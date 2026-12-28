"""Tests for KuijkenGilmorePotential.from_frequencies and Li and Widrow (2021)."""

import math

import numpy as np
import pytest
from li_widrow_force_check import (
    KMS2_PER_KPC_TO_PC_PER_MYR2,
    TABLE2_FULL,
    TABLE3_COLD,
    TABLE3_HOT,
    compute_force_table,
    force_kms2_kpc,
    midplane_density_msun_pc3,
)

from dualgrav.potentials import KuijkenGilmorePotential
from dualgrav.units import KMS_TO_PC_PER_MYR


def test_from_frequencies_matches_analytic_force():
    omega1, d_kpc, omega2 = 52.8, 0.36, 31.4
    pot = KuijkenGilmorePotential.from_frequencies(omega1, d_kpc * 1000.0, omega2)
    z_pc = np.array([-1500.0, -400.0, 0.0, 400.0, 1000.0, 1500.0])
    computed_kms2_kpc = -pot.acceleration(z_pc) / KMS2_PER_KPC_TO_PC_PER_MYR2
    expected = np.array(
        [force_kms2_kpc(omega1, d_kpc, omega2, z / 1000.0) for z in z_pc]
    )
    np.testing.assert_allclose(computed_kms2_kpc, expected, rtol=1e-12)


def test_from_frequencies_small_and_large_z_limits():
    omega1, d_pc, omega2 = 60.0, 200.0, 30.0
    pot = KuijkenGilmorePotential.from_frequencies(omega1, d_pc, omega2)
    freq_to_myr = KMS_TO_PC_PER_MYR / 1000.0

    # Small z: harmonic restoring force -(ω₁² + ω₂²) z.
    z_small = 1e-3
    expected_small = -((omega1**2 + omega2**2) * freq_to_myr**2) * z_small
    assert math.isclose(float(pot.acceleration(z_small)), expected_small, rel_tol=1e-9)

    # Large z: disc approaches constant sheet pull ω₁² D, halo grows linearly ω₂² z.
    z_large = 1e6
    expected_large = -(
        (omega1**2 * (d_pc / 1000.0) + omega2**2 * (z_large / 1000.0))
        * KMS2_PER_KPC_TO_PC_PER_MYR2
    )
    assert math.isclose(float(pot.acceleration(z_large)), expected_large, rel_tol=1e-7)


def test_from_frequencies_validation():
    with pytest.raises(ValueError, match="non-negative"):
        KuijkenGilmorePotential.from_frequencies(-1.0, 200.0, 30.0)
    with pytest.raises(ValueError, match="non-negative"):
        KuijkenGilmorePotential.from_frequencies(50.0, 200.0, -1.0)
    with pytest.raises(ValueError, match="positive"):
        KuijkenGilmorePotential.from_frequencies(50.0, 0.0, 30.0)


def test_li_widrow_published_table2_and_table3_values():
    result = compute_force_table(
        heights_pc=(200.0, 500.0, 800.0, 1000.0, 1500.0), seed=2021, n_samples=1000
    )
    rows = {row["z_pc"]: row for row in result["rows"]}

    # Published Table 2 full-sample values: 1294, 1914, 2438 (km/s)²/kpc.
    assert abs(rows[500.0]["full_kms2_kpc"] - 1294.0) < 20.0
    assert abs(rows[1000.0]["full_kms2_kpc"] - 1914.0) < 20.0
    assert abs(rows[1500.0]["full_kms2_kpc"] - 2438.0) < 20.0

    # Published full-sample midplane density is 0.067 M⊙/pc³.
    rho_full = midplane_density_msun_pc3(TABLE2_FULL.omega1, TABLE2_FULL.omega2)
    assert abs(rho_full - 0.067) < 0.002

    # Table 3 cold vs hot checks quoted in docs/project/prior-work.md.
    cold_200 = force_kms2_kpc(
        TABLE3_COLD.omega1, TABLE3_COLD.scale_height_kpc, TABLE3_COLD.omega2, 0.2
    )
    hot_200 = force_kms2_kpc(
        TABLE3_HOT.omega1, TABLE3_HOT.scale_height_kpc, TABLE3_HOT.omega2, 0.2
    )
    assert math.isclose((cold_200 - hot_200) / hot_200, 0.239, abs_tol=0.005)
    assert math.isclose(rows[800.0]["diff_frac_over_hot"], -0.042, abs_tol=0.005)

    # Worst-case correlation envelope must bound the uncorrelated linear error.
    for row in rows.values():
        assert row["diff_sigma_env"] >= row["diff_sigma_uncorr"]
