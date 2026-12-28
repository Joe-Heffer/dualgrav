"""Tests for dualgrav.jointtest joint uniqueness and absorption diagnostics."""

import math

import numpy as np
import pytest

from dualgrav.jointtest import (
    false_acceleration_absorption,
    false_acceleration_vector,
    hermite_rate_basis,
    largest_combined_absorption,
    parity_split,
    rate_from_snapshots,
    svd_rate_basis,
)


def _gaussian_pair() -> tuple[
    list[np.ndarray], np.ndarray, np.ndarray, tuple[float, float]
]:
    z = np.linspace(-800.0, 800.0, 33)
    v = np.linspace(-100.0, 100.0, 81)
    zz, vv = np.meshgrid(z, v, indexing="ij")
    sigmas = (12.0, 25.0)
    f_list = [np.exp(-((zz / 300.0) ** 2 + (vv / s) ** 2) / 2.0) for s in sigmas]
    return f_list, z, v, sigmas


def test_false_acceleration_absorption_geometry():
    target = np.array([1.0, 0.0, 0.0])
    # Empty basis absorbs nothing.
    empty = false_acceleration_absorption(target, [])
    assert empty.absorption_fraction == 0.0
    assert empty.residual_fraction == 1.0
    assert empty.minimum_principal_angle_deg == 90.0

    # Target inside span is fully absorbed.
    in_span = false_acceleration_absorption(target, [np.array([2.0, 0.0, 0.0])])
    assert math.isclose(in_span.absorption_fraction, 1.0, abs_tol=1e-12)
    assert math.isclose(in_span.minimum_principal_angle_deg, 0.0, abs_tol=1e-6)

    # Orthogonal basis absorbs nothing.
    ortho = false_acceleration_absorption(target, [np.array([0.0, 1.0, 0.0])])
    assert math.isclose(ortho.absorption_fraction, 0.0, abs_tol=1e-12)
    assert math.isclose(ortho.minimum_principal_angle_deg, 90.0, abs_tol=1e-6)

    # 45-degree vector absorbs exactly 0.5.
    diag = false_acceleration_absorption(target, [np.array([1.0, 1.0, 0.0])])
    assert math.isclose(diag.absorption_fraction, 0.5, abs_tol=1e-12)
    assert math.isclose(diag.minimum_principal_angle_deg, 45.0, abs_tol=1e-6)

    # Zero-rank basis reports 0 absorption.
    zero_b = false_acceleration_absorption(target, [np.zeros(3)])
    assert zero_b.effective_rank == 0
    assert zero_b.absorption_fraction == 0.0

    # Weighted absorption reflects weights.
    w = np.array([1.0, 9.0, 0.0])
    w_res = false_acceleration_absorption(
        np.array([1.0, 1.0, 0.0]), [np.array([0.0, 1.0, 0.0])], weights=w
    )
    assert math.isclose(w_res.absorption_fraction, 0.9, abs_tol=1e-12)


def test_combined_absorption_exceeds_each_target_alone():
    # Each target is 45 degrees from the basis, but their sum lies inside it.
    x, y, z = np.eye(3)
    targets = [x + y, x - y]
    for target in targets:
        alone = false_acceleration_absorption(target, [x])
        assert math.isclose(alone.absorption_fraction, 0.5, abs_tol=1e-12)
    assert math.isclose(largest_combined_absorption(targets, [x]), 1.0, abs_tol=1e-12)
    assert math.isclose(largest_combined_absorption(targets, [z]), 0.0, abs_tol=1e-12)

    # One target gives the ordinary absorption, with or without weights.
    w = np.array([1.0, 9.0, 0.0])
    for weights, expected in ((None, 0.5), (w, 0.9)):
        single = largest_combined_absorption([x + y], [y], weights=weights)
        assert math.isclose(single, expected, abs_tol=1e-12)

    # Repeated targets add no new direction.
    assert math.isclose(
        largest_combined_absorption([x + y, 2.0 * (x + y)], [x]), 0.5, abs_tol=1e-12
    )

    assert largest_combined_absorption(targets, []) == 0.0
    assert largest_combined_absorption(targets, [np.zeros(3)]) == 0.0
    with pytest.raises(ValueError, match="non-empty"):
        largest_combined_absorption([], [x])
    with pytest.raises(ValueError, match="zero weighted norm"):
        largest_combined_absorption([np.zeros(3)], [x])
    with pytest.raises(ValueError, match="same shape"):
        largest_combined_absorption(targets, [np.ones(2)])


def test_false_acceleration_validation():
    f_list, _, v, _ = _gaussian_pair()
    b_z = np.ones(f_list[0].shape[0])
    with pytest.raises(ValueError, match="non-empty"):
        false_acceleration_vector([], v, b_z)
    with pytest.raises(ValueError, match="2D"):
        false_acceleration_vector([np.ones(4)], v, b_z)
    with pytest.raises(ValueError, match="shapes must match"):
        false_acceleration_vector(f_list, v[:-1], b_z)
    with pytest.raises(ValueError, match="same shape"):
        false_acceleration_vector([f_list[0], f_list[0][:, :-1]], v, b_z)
    with pytest.raises(ValueError, match="zero weighted norm"):
        false_acceleration_absorption(np.zeros(3), [np.ones(3)])
    with pytest.raises(ValueError, match="weights shape"):
        false_acceleration_absorption(np.ones(3), [], weights=np.ones(2))
    with pytest.raises(ValueError, match="non-negative"):
        false_acceleration_absorption(
            np.ones(3), [], weights=np.array([-1.0, 1.0, 1.0])
        )
    with pytest.raises(ValueError, match="basis element shape"):
        false_acceleration_absorption(np.ones(3), [np.ones(2)])


def test_parity_theorem_on_symmetric_grid():
    f_list, z, v, _ = _gaussian_pair()
    # Midplane-odd b(z) gives strictly inversion-even b ∂_v f.
    target_odd = false_acceleration_vector(f_list, v, z / 800.0)
    even, odd = parity_split(target_odd)
    np.testing.assert_allclose(even, target_odd, atol=1e-13)
    np.testing.assert_allclose(odd, 0.0, atol=1e-13)

    # Constant (even) b(z) gives strictly inversion-odd b ∂_v f.
    target_const = false_acceleration_vector(f_list, v, np.ones_like(z))
    even_c, odd_c = parity_split(target_const)
    np.testing.assert_allclose(even_c, 0.0, atol=1e-13)
    np.testing.assert_allclose(odd_c, target_const, atol=1e-13)

    with pytest.raises(ValueError, match="shape"):
        parity_split(np.ones(5))


def test_hermite_basis_n1_vs_n_ge_2():
    z = np.linspace(-800.0, 800.0, 33)
    v = np.linspace(-180.0, 180.0, 361)
    zz, vv = np.meshgrid(z, v, indexing="ij")
    sigmas = (12.0, 25.0)
    f_list = [np.exp(-((zz / 300.0) ** 2 + (vv / s) ** 2) / 2.0) for s in sigmas]
    target = false_acceleration_vector(f_list, v, z / 800.0)

    basis_n1 = hermite_rate_basis(
        f_list, v, sigmas, orders=[1], z_powers=[1], z_grid=z, shared=False
    )
    res_n1 = false_acceleration_absorption(target, basis_n1)
    assert res_n1.absorption_fraction > 0.999

    basis_n2 = hermite_rate_basis(
        f_list, v, sigmas, orders=[2, 3, 4], z_powers=[0, 1], z_grid=z, shared=False
    )
    # Under unweighted L², He_3 f overlaps He_1 f (strictly < 1, not zero).
    res_n2_unweighted = false_acceleration_absorption(target, basis_n2)
    assert res_n2_unweighted.absorption_fraction < 0.99

    # Under Poisson 1/f weighting, He_n f are orthogonal for distinct n.
    f_stack = np.stack(f_list, axis=0)
    poisson_weights = 1.0 / np.maximum(f_stack, 1e-14 * f_stack.max())
    poisson_weights[f_stack < 1e-12 * f_stack.max()] = 0.0
    res_n2_poisson = false_acceleration_absorption(
        target, basis_n2, weights=poisson_weights
    )
    assert res_n2_poisson.absorption_fraction < 1e-4

    # Shared mode with equal weights also works cleanly.
    basis_shared = hermite_rate_basis(
        f_list, v, sigmas, orders=[1], z_powers=[1], z_grid=z, shared=True
    )
    assert len(basis_shared) == 1

    with pytest.raises(ValueError, match="same length"):
        hermite_rate_basis(f_list, v, (12.0,), [1], [0], z)
    with pytest.raises(ValueError, match="positive"):
        hermite_rate_basis(f_list, v, (-1.0, 25.0), [1], [0], z)
    with pytest.raises(ValueError, match="non-negative"):
        hermite_rate_basis(f_list, v, sigmas, [-1], [0], z)


def test_multipopulation_linked_mode_passes_when_each_population_fails():
    f_list, z, v, _ = _gaussian_pair()
    b_z = z / 800.0
    target = false_acceleration_vector(f_list, v, b_z)

    # Linked mode with unequal weights (1, -1): each single population absorbs 100%,
    # yet jointly absorption is strictly below 1.
    linked = target.copy()
    linked[1] *= -1.0
    abs_cold = false_acceleration_absorption(target[:1], [linked[:1]])
    abs_hot = false_acceleration_absorption(target[1:], [linked[1:]])
    abs_joint = false_acceleration_absorption(target, [linked])
    assert math.isclose(abs_cold.absorption_fraction, 1.0, abs_tol=1e-12)
    assert math.isclose(abs_hot.absorption_fraction, 1.0, abs_tol=1e-12)
    assert abs_joint.absorption_fraction < 0.99


def test_rate_from_snapshots_and_svd_rate_basis():
    times = np.array([0.0, 2.0, 4.0])
    snaps = [np.array([[t**2]]) for t in times]
    assert math.isclose(float(rate_from_snapshots(snaps, times, 0)[0, 0]), 2.0)
    assert math.isclose(float(rate_from_snapshots(snaps, times, 1)[0, 0]), 4.0)
    assert math.isclose(float(rate_from_snapshots(snaps, times, 2)[0, 0]), 6.0)
    with pytest.raises(ValueError, match="at least two"):
        rate_from_snapshots(snaps[:1], times[:1], 0)
    with pytest.raises(IndexError, match="out of range"):
        rate_from_snapshots(snaps, times, 3)

    a = np.array([[1.0, 0.0], [0.0, 0.0]])
    b = np.array([[0.0, 0.0], [0.0, 2.0]])
    modes, svals = svd_rate_basis([a, b], max_modes=2)
    assert len(modes) == 2
    np.testing.assert_allclose(svals, [2.0, 1.0], atol=1e-12)
    assert math.isclose(float(np.sum(modes[0] * modes[1])), 0.0, abs_tol=1e-12)

    with pytest.raises(ValueError, match="non-empty"):
        svd_rate_basis([])
    with pytest.raises(ValueError, match="same shape"):
        svd_rate_basis([a, np.ones((1, 2))])
    with pytest.raises(ValueError, match="non-negative"):
        svd_rate_basis([a, b], max_modes=-1)
