"""Tests for the Stage 2 cause-budget decomposition and mock harness."""

import math
import sys
from pathlib import Path

import numpy as np
import pytest

from dualgrav.causebudget import (
    CAUSE_NAMES,
    DEFAULT_HEIGHTS_PC,
    MockScenario,
    PopulationSpec,
    _check_spd,
    _empirical_density_law_estimate,
    combined_cause_uncertainty,
    default_benchmark_scenarios,
    draw_star_mock_sample,
    effective_surface_density,
    evaluate_mock_disagreement,
    evaluate_mock_scenario,
    evaluate_star_mock_scenario,
    fit_template_cause_budget,
    mean_slab_density,
    monte_carlo_cause_budget,
    offset_centre_coverage,
    precompute_disequilibrium,
    rotation_curve_acceleration_shift,
    rotation_curve_density_shift,
    shapley_budget,
)
from dualgrav.estimators import isothermal_window_truth, jeans_from_stars
from dualgrav.mock import Stars
from dualgrav.potentials import DiscHaloPotential
from dualgrav.units import KMS_TO_PC_PER_MYR

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

from stage2_cause_budget_mock import (
    _budget_parameters,
    _scenario_with,
    run_benchmark,
)


def test_surface_and_slab_density_conversions():
    pot = DiscHaloPotential(surface_density=53.0, scale_height=250.0, halo_density=0.0)
    heights = np.array([200.0, 400.0, 800.0, 1200.0])
    acc_kms_myr = pot.acceleration(heights) / KMS_TO_PC_PER_MYR
    sigma = effective_surface_density(acc_kms_myr)
    expected_sigma = 53.0 * np.tanh(heights / 250.0)
    np.testing.assert_allclose(sigma, expected_sigma, rtol=1e-12)

    halo = DiscHaloPotential(surface_density=0.0, scale_height=250.0, halo_density=0.01)
    acc_halo = halo.acceleration(heights) / KMS_TO_PC_PER_MYR
    rho = mean_slab_density(acc_halo, heights)
    np.testing.assert_allclose(rho, np.full_like(heights, 0.01), rtol=1e-12)

    with pytest.raises(ValueError, match="strictly positive"):
        mean_slab_density(acc_halo, np.array([200.0, 0.0]))


def test_rotation_curve_shifts_match_known_benchmark():
    # docs/study/stages.md: dv_c/dR -1.7 -> -4.6 km/s/kpc shifts rho by ~0.003 M⊙/pc³.
    shift = rotation_curve_density_shift(229.0, 8122.0, -2.9)
    assert float(shift) == pytest.approx(0.003026, rel=1e-3)

    # Constant slope error integrates consistently to mean_slab_density.
    heights = np.array([200.0, 400.0, 800.0, 1200.0])
    acc_shift = rotation_curve_acceleration_shift(229.0, 8122.0, heights, -2.9)
    assert np.all(acc_shift < 0.0)
    np.testing.assert_allclose(
        mean_slab_density(acc_shift, heights),
        np.full_like(heights, float(shift)),
        rtol=1e-12,
    )

    # Non-zero vertical gradient adds quadratic z^2/2 term.
    acc_grad = rotation_curve_acceleration_shift(229.0, 8122.0, heights, -2.9, -1.5)
    assert np.all(acc_grad < acc_shift)

    with pytest.raises(ValueError, match="strictly positive"):
        rotation_curve_density_shift(229.0, 0.0, -2.9)
    with pytest.raises(ValueError, match="strictly positive"):
        rotation_curve_acceleration_shift(229.0, -8000.0, heights, -2.9)


def test_shapley_budget_additive_interaction_and_validation():
    # Additive game with a dummy cause.
    additive = {"a": 2.0, "b": -5.0, "dummy": 0.0}
    res_add = shapley_budget(
        ("a", "b", "dummy"), lambda s: 1.5 + sum(additive[k] for k in s)
    )
    assert res_add.closure_error < 1e-14
    np.testing.assert_allclose(res_add.baseline, 1.5)
    np.testing.assert_allclose(res_add.shapley, [2.0, -5.0, 0.0], atol=1e-14)
    np.testing.assert_allclose(res_add.solo, res_add.shapley, atol=1e-14)
    np.testing.assert_allclose(res_add.ablation, res_add.shapley, atol=1e-14)
    np.testing.assert_allclose(res_add.interactions, 0.0, atol=1e-14)

    # Three-way interaction game: v(S) = 2*x1 + 3*x2 + 4*x1*x2 + 6*x1*x2*x3.
    def game(active: frozenset[str]) -> float:
        x1 = 1.0 if "c1" in active else 0.0
        x2 = 1.0 if "c2" in active else 0.0
        x3 = 1.0 if "c3" in active else 0.0
        return 2.0 * x1 + 3.0 * x2 + 4.0 * x1 * x2 + 6.0 * x1 * x2 * x3

    res_int = shapley_budget(("c1", "c2", "c3"), game)
    assert res_int.closure_error < 1e-14
    np.testing.assert_allclose(res_int.shapley, [6.0, 7.0, 2.0], atol=1e-14)
    # Grabisch-Roubens: I_12 = b12 + b123/2 = 4 + 3 = 7; I_13 = I_23 = b123/2 = 3.
    np.testing.assert_allclose(res_int.interactions[0, 1], 7.0, atol=1e-14)
    np.testing.assert_allclose(res_int.interactions[0, 2], 3.0, atol=1e-14)
    np.testing.assert_allclose(res_int.interactions[1, 2], 3.0, atol=1e-14)
    np.testing.assert_allclose(np.diag(res_int.interactions), 0.0)

    # Single cause works with zero interaction matrix.
    res_one = shapley_budget(("only",), lambda s: 4.0 if "only" in s else 1.0)
    np.testing.assert_allclose(res_one.shapley, [3.0])
    np.testing.assert_allclose(res_one.interactions, [[0.0]])

    # Zero explained total yields NaN signed and magnitude shares.
    res_zero = shapley_budget(("a", "b"), lambda _: 5.0)
    assert np.all(np.isnan(res_zero.signed_shares))
    assert np.all(np.isnan(res_zero.magnitude_shares))

    # Rounding noise is not reported as a share either.
    res_noise = shapley_budget(("a", "b"), lambda s: 1e-16 * len(s))
    assert np.all(np.isnan(res_noise.magnitude_shares))

    with pytest.raises(ValueError, match="non-empty"):
        shapley_budget((), lambda _: 0.0)
    with pytest.raises(ValueError, match="unique"):
        shapley_budget(("a", "a"), lambda _: 0.0)
    with pytest.raises(ValueError, match="at most"):
        shapley_budget([f"c{i}" for i in range(13)], lambda _: 0.0)


def test_pairwise_interaction_four_causes_and_recursive_axiom():
    """Verify 4-cause Grabisch-Roubens interaction, recursion, and shift invariance."""
    b0 = 7.5
    b1, b2, b3, b4 = 1.2, -0.8, 2.3, -1.7
    b12, b13, b14, b23, b24, b34 = 4.0, -1.5, 0.7, 2.2, -0.9, 3.1
    b123, b124, b134, b234 = 6.0, -3.0, 1.4, -2.5
    b1234 = 9.0

    def game(active: frozenset[str], shift: float = 0.0) -> float:
        x1 = 1.0 if "c1" in active else 0.0
        x2 = 1.0 if "c2" in active else 0.0
        x3 = 1.0 if "c3" in active else 0.0
        x4 = 1.0 if "c4" in active else 0.0
        return (
            b0
            + shift
            + b1 * x1
            + b2 * x2
            + b3 * x3
            + b4 * x4
            + b12 * x1 * x2
            + b13 * x1 * x3
            + b14 * x1 * x4
            + b23 * x2 * x3
            + b24 * x2 * x4
            + b34 * x3 * x4
            + b123 * x1 * x2 * x3
            + b124 * x1 * x2 * x4
            + b134 * x1 * x3 * x4
            + b234 * x2 * x3 * x4
            + b1234 * x1 * x2 * x3 * x4
        )

    res = shapley_budget(("c1", "c2", "c3", "c4"), game)
    expected_01 = b12 + 0.5 * (b123 + b124) + b1234 / 3.0
    np.testing.assert_allclose(res.interactions[0, 1], expected_01, atol=1e-14)
    np.testing.assert_allclose(res.interactions[1, 0], expected_01, atol=1e-14)
    np.testing.assert_allclose(np.diag(res.interactions), 0.0)

    # Recursive axiom: I_12(v) = φ_1(v_with_2) - φ_1(v_without_2).
    with_c2 = shapley_budget(("c1", "c3", "c4"), lambda s: game(s | {"c2"}))
    without_c2 = shapley_budget(("c1", "c3", "c4"), game)
    np.testing.assert_allclose(
        res.interactions[0, 1], with_c2.shapley[0] - without_c2.shapley[0], atol=1e-14
    )

    # Constant baseline shift cancels identically in the interaction matrix.
    res_shifted = shapley_budget(("c1", "c2", "c3", "c4"), lambda s: game(s, 100.0))
    np.testing.assert_allclose(res_shifted.interactions, res.interactions, atol=1e-13)


def test_smooth_benchmark_scenarios_isolation_and_physics():
    scenarios = default_benchmark_scenarios()
    diseq = precompute_disequilibrium(scenarios["full_eight_causes"])

    # Null steady mock gives exact zero across all observables with all 8 causes active.
    null_ev = evaluate_mock_scenario(scenarios["steady_null"], frozenset(CAUSE_NAMES))
    np.testing.assert_allclose(null_ev.delta_a_kms_per_myr, 0.0, atol=1e-14)
    np.testing.assert_allclose(null_ev.delta_sigma_msun_pc2, 0.0, atol=1e-14)
    np.testing.assert_allclose(null_ev.delta_rho_msun_pc3, 0.0, atol=1e-14)

    # Full-Jeans steady mixture gives exact zero disagreement.
    mix_full = evaluate_mock_scenario(
        scenarios["single_mixed_populations"], frozenset({"mixed_populations"})
    )
    np.testing.assert_allclose(mix_full.delta_a_kms_per_myr, 0.0, atol=1e-14)

    # Isothermal assumption on steady mixture gives non-zero bias.
    mix_iso = evaluate_mock_scenario(
        scenarios["single_mixed_populations_isothermal"],
        frozenset({"mixed_populations"}),
    )
    assert np.max(np.abs(mix_iso.delta_a_kms_per_myr)) > 1e-2

    # 1D approximation matches docs/methods/error-formulae.md: 30 km/s * 1 km/s/kpc.
    one_d = evaluate_mock_scenario(
        scenarios["single_one_d_approximation"], frozenset({"one_d_approximation"})
    )
    expected_1d = -30.0 * 1.0 / 1000.0 * KMS_TO_PC_PER_MYR
    np.testing.assert_allclose(one_d.delta_a_kms_per_myr, expected_1d, rtol=1e-12)

    # Shared constant rotation-curve slope cancels between populations.
    shared_rot = MockScenario(
        name="shared_rot",
        potential=DiscHaloPotential(),
        cold=PopulationSpec(20.0, 34.0, 220.0, rotation_slope_error_kms_per_kpc=-2.9),
        hot=PopulationSpec(37.0, 63.0, 190.0, rotation_slope_error_kms_per_kpc=-2.9),
        tilt_alignment_model=1.0,
    )
    rot_ev = evaluate_mock_scenario(shared_rot, frozenset({"rotation_curve"}))
    np.testing.assert_allclose(rot_ev.delta_a_kms_per_myr, 0.0, atol=1e-14)

    # All density-law modes execute and give finite results; invalid mode raises.
    for mode in ("fixed_exponential", "fixed_sech2", "fitted_exponential"):
        sc = MockScenario(
            **{**scenarios["steady_null"].__dict__, "density_law_mode": mode}
        )
        ev = evaluate_mock_scenario(sc, frozenset({"density_law"}))
        assert np.all(np.isfinite(ev.delta_a_kms_per_myr))
    bad_mode = MockScenario(
        **{**scenarios["steady_null"].__dict__, "density_law_mode": "bogus"}
    )
    with pytest.raises(ValueError, match="unknown density_law_mode"):
        evaluate_mock_scenario(bad_mode, frozenset({"density_law"}))

    # Unknown observable raises.
    with pytest.raises(ValueError, match="unknown observable"):
        evaluate_mock_disagreement(scenarios["steady_null"], frozenset(), "bad")

    # Full eight-cause scenario closes cleanly across all three observables.
    for obs in ("acceleration", "surface_density", "slab_density"):
        budget = shapley_budget(
            CAUSE_NAMES,
            lambda active, o=obs: evaluate_mock_disagreement(
                scenarios["full_eight_causes"],
                active,
                observable=o,
                precomputed_diseq=diseq,
            ),
        )
        assert budget.closure_error < 1e-12

    # Overlap scenarios show non-zero pairwise interactions.
    b_ts = shapley_budget(
        ("tilt", "scale_lengths"),
        lambda active: evaluate_mock_disagreement(
            scenarios["overlap_tilt_scales"], active
        ),
    )
    assert float(np.max(np.abs(b_ts.interactions[:, 0, 1]))) > 1e-3

    # Precompute works for steady scenario (kick=None) and custom grid.
    steady_diseq = precompute_disequilibrium(scenarios["steady_null"])
    assert steady_diseq.f_cold.shape[0] == len(DEFAULT_HEIGHTS_PC)

    # Fixed density law shadows sample selection; fitted_exponential responds to it.
    sc_fixed = MockScenario(
        **{
            **scenarios["single_selection"].__dict__,
            "density_law_mode": "fixed_exponential",
        }
    )
    ev_both = evaluate_mock_scenario(sc_fixed, frozenset({"selection", "density_law"}))
    ev_law = evaluate_mock_scenario(sc_fixed, frozenset({"density_law"}))
    np.testing.assert_allclose(
        ev_both.delta_a_kms_per_myr, ev_law.delta_a_kms_per_myr, atol=1e-14
    )
    sc_fitted = MockScenario(
        **{
            **scenarios["single_selection"].__dict__,
            "density_law_mode": "fitted_exponential",
        }
    )
    ev_fit_both = evaluate_mock_scenario(
        sc_fitted, frozenset({"selection", "density_law"})
    )
    ev_fit_law = evaluate_mock_scenario(sc_fitted, frozenset({"density_law"}))
    assert np.all(
        np.abs(ev_fit_both.delta_a_kms_per_myr - ev_fit_law.delta_a_kms_per_myr) > 0
    )


def test_monte_carlo_cause_budget_covariance_and_residual():
    def factory(rng: np.random.Generator):
        x = float(rng.normal(2.0, 0.5))
        d = float(rng.normal(1.5, 0.2))
        y = float(rng.normal(0.0, 0.3))

        def eval_fn(active: frozenset[str]) -> float:
            total = 0.0
            if "a" in active:
                total += x
            if "b" in active:
                total += -x + y
            if "diseq" in active:
                total += d
            return total

        return eval_fn

    mc = monte_carlo_cause_budget(
        ("a", "b", "diseq"),
        factory,
        n_draws=200,
        rng=np.random.default_rng(42),
        residual_cause="diseq",
    )
    corr_ab = mc.shapley_covariance[0, 1] / math.sqrt(
        mc.shapley_covariance[0, 0] * mc.shapley_covariance[1, 1]
    )
    assert corr_ab < -0.7
    assert mc.residual_mean is not None
    assert abs(float(mc.residual_mean) - 1.5) < 0.08

    with pytest.raises(ValueError, match="at least 2"):
        monte_carlo_cause_budget(("a",), factory, 1, np.random.default_rng(1))
    with pytest.raises(ValueError, match="not in causes"):
        monte_carlo_cause_budget(
            ("a",), factory, 5, np.random.default_rng(1), residual_cause="missing"
        )


def test_monte_carlo_overlap_widens_interval_with_interaction():
    def factory(rng: np.random.Generator):
        c1 = float(rng.normal(1.0, 0.05))
        c2 = float(rng.normal(1.0, 0.05))
        return lambda active: (
            (c1 if "a" in active else 0.0)
            + (c2 if "b" in active else 0.0)
            + (2.0 if {"a", "b"} <= active else 0.0)
        )

    mc = monte_carlo_cause_budget(("a", "b"), factory, 100, np.random.default_rng(7))
    param_width = mc.shapley_p975[0] - mc.shapley_p025[0]
    overlap_width = mc.overlap_high_95[0] - mc.overlap_low_95[0]
    assert overlap_width > param_width + 1.5


def test_finite_star_mock_null_and_recovery():
    scenarios = default_benchmark_scenarios()
    scenario = scenarios["single_tilt"]
    rng = np.random.default_rng(123)
    sample = draw_star_mock_sample(scenario, 150_000, rng)
    ev_null = evaluate_star_mock_scenario(scenario, sample, frozenset())
    win_cold = np.array(
        [
            isothermal_window_truth(
                scenario.potential,
                scenario.cold.sigma_z_kms * KMS_TO_PC_PER_MYR,
                float(h),
                150.0,
            )
            / KMS_TO_PC_PER_MYR
            for h in scenario.heights_pc
        ]
    )
    win_hot = np.array(
        [
            isothermal_window_truth(
                scenario.potential,
                scenario.hot.sigma_z_kms * KMS_TO_PC_PER_MYR,
                float(h),
                150.0,
            )
            / KMS_TO_PC_PER_MYR
            for h in scenario.heights_pc
        ]
    )
    se_diff = np.zeros_like(ev_null.heights_pc)
    for idx, h in enumerate(ev_null.heights_pc):
        _, ec_n = jeans_from_stars(
            sample.cold_steady.z, sample.cold_steady.v, float(h), 150.0
        )
        _, ec_s = jeans_from_stars(
            sample.cold_steady.z, sample.cold_steady.v, float(-h), 150.0
        )
        _, eh_n = jeans_from_stars(
            sample.hot_steady.z, sample.hot_steady.v, float(h), 150.0
        )
        _, eh_s = jeans_from_stars(
            sample.hot_steady.z, sample.hot_steady.v, float(-h), 150.0
        )
        se_cold = 0.5 * math.hypot(ec_n, ec_s) / KMS_TO_PC_PER_MYR
        se_hot = 0.5 * math.hypot(eh_n, eh_s) / KMS_TO_PC_PER_MYR
        se_diff[idx] = math.hypot(se_cold, se_hot)
    assert np.all(
        np.abs(ev_null.delta_a_kms_per_myr - (win_cold - win_hot)) < 4.0 * se_diff
    )

    # Full eight-cause finite-star path exercises mixing, selection and fitted law.
    full = scenarios["full_eight_causes"]
    sample_full = draw_star_mock_sample(full, 80_000, np.random.default_rng(9))
    ev_full = evaluate_star_mock_scenario(full, sample_full, frozenset(CAUSE_NAMES))
    assert np.all(np.isfinite(ev_full.delta_a_kms_per_myr))

    # Fixed density law with selection exercises empirical selection correction.
    fixed_sc = MockScenario(
        **{**full.__dict__, "density_law_mode": "fixed_exponential"}
    )
    ev_fixed = evaluate_star_mock_scenario(
        fixed_sc, sample_full, frozenset({"selection", "density_law"})
    )
    assert np.all(np.isfinite(ev_fixed.delta_a_kms_per_myr))


@pytest.mark.parametrize("kind", ["breathing", "bending"])
def test_density_law_estimate_ignores_mean_flow(kind):
    """A flow of either parity must not count as velocity dispersion."""
    rng = np.random.default_rng(5)
    z = rng.uniform(-1000.0, 1000.0, 20_000)
    v = rng.normal(0.0, 10.0, z.size)
    flow = 20.0 * np.sign(z) if kind == "breathing" else np.full_like(z, 20.0)
    heights = np.array([200.0, 400.0])

    def estimate(velocities):
        return _empirical_density_law_estimate(
            Stars(z, velocities), heights, 150.0, "fixed_exponential", 300.0, True
        )

    np.testing.assert_allclose(estimate(v + flow), estimate(v), rtol=1e-10)
    # The still sample recovers -σ²/h. The scatter of σ² is about 2.6%.
    np.testing.assert_allclose(
        estimate(v), -(10.0**2) / 300.0 / KMS_TO_PC_PER_MYR, rtol=0.13
    )


def test_density_law_estimate_needs_stars_on_both_sides():
    north = Stars(np.linspace(100.0, 300.0, 50), np.ones(50))
    with pytest.raises(ValueError, match="fewer than three stars"):
        _empirical_density_law_estimate(
            north, np.array([200.0]), 150.0, "fixed_exponential", 300.0, True
        )


def test_template_fit_separable_and_collinear():
    z = np.array([0.2, 0.4, 0.8, 1.2])
    obs_cov = np.eye(4) * 0.005**2
    x_sep = np.column_stack([np.ones_like(z), z, z**2])
    beta_sep = np.array([-0.03, 0.04, -0.02])
    res_sep = fit_template_cause_budget(
        ("c1", "c2", "c3"),
        x_sep @ beta_sep,
        obs_cov,
        x_sep,
        np.zeros(3),
        np.eye(3) * 0.5**2,
    )
    np.testing.assert_allclose(res_sep.posterior_mean, beta_sep, atol=1e-2)
    assert float(np.min(res_sep.prior_shrinkage)) > 0.9

    x1 = z / np.hypot(8.122, z)
    x2 = z / 8.122
    x_col = np.column_stack([x1 / x1[2], x2 / x2[2]])
    beta_col = np.array([0.08, -0.05])
    res_col = fit_template_cause_budget(
        ("tilt", "rotation_curve"),
        x_col @ beta_col,
        obs_cov,
        x_col,
        np.zeros(2),
        np.eye(2) * 0.5**2,
    )
    assert res_col.posterior_corr[0, 1] < -0.9
    sum_mean, sum_std = combined_cause_uncertainty(res_col, (0, 1))
    assert sum_mean == pytest.approx(0.03, abs=0.01)
    assert float(np.min(res_col.posterior_std)) / sum_std > 3.0

    with pytest.raises(ValueError, match="non-empty"):
        combined_cause_uncertainty(res_col, ())
    with pytest.raises(IndexError):
        combined_cause_uncertainty(res_col, (5,))
    with pytest.raises(ValueError, match="1D"):
        fit_template_cause_budget(
            ("a",), np.zeros((2, 1)), np.eye(2), np.ones((2, 1)), [0.0], [[1.0]]
        )
    with pytest.raises(ValueError, match="templates must have shape"):
        fit_template_cause_budget(
            ("a",), np.zeros(2), np.eye(2), np.ones((3, 1)), [0.0], [[1.0]]
        )
    with pytest.raises(ValueError, match="prior_mean must have shape"):
        fit_template_cause_budget(
            ("a",), np.zeros(2), np.eye(2), np.ones((2, 1)), [0.0, 0.0], [[1.0]]
        )
    with pytest.raises(ValueError, match="obs_cov must have shape"):
        fit_template_cause_budget(
            ("a",), np.zeros(2), np.eye(3), np.ones((2, 1)), [0.0], [[1.0]]
        )
    with pytest.raises(ValueError, match="prior_cov must have shape"):
        fit_template_cause_budget(
            ("a",), np.zeros(2), np.eye(2), np.ones((2, 1)), [0.0], np.eye(2)
        )
    with pytest.raises(ValueError, match="symmetric"):
        fit_template_cause_budget(
            ("a",),
            np.zeros(2),
            np.array([[1.0, 0.2], [0.0, 1.0]]),
            np.ones((2, 1)),
            [0.0],
            [[1.0]],
        )
    with pytest.raises(ValueError, match="positive definite"):
        fit_template_cause_budget(
            ("a",),
            np.zeros(2),
            np.array([[1.0, 2.0], [2.0, 1.0]]),
            np.ones((2, 1)),
            [0.0],
            [[1.0]],
        )
    with pytest.raises(ValueError, match="square 2D"):
        _check_spd(np.ones((2, 3)), "m")


@pytest.mark.parametrize("scale", [1.0, 2.0])
def test_offset_centre_coverage_matches_gaussian_answer(scale):
    # For a linear prediction the interval is centre ± 1.96 σ, and the centre is
    # Gaussian about the truth with width scale × σ. The coverage is therefore
    # P(|N(0, scale)| < 1.96) = erf(1.96 / (scale √2)).
    weights = np.array([1.0, -2.0])
    true_values = np.array([3.0, 5.0])
    n_repeats, n_draws = 2000, 400
    result = offset_centre_coverage(
        lambda values: weights @ values,
        weights @ true_values,
        true_values,
        np.array([0.5, 0.25]),
        scale,
        n_repeats,
        n_draws,
        np.random.default_rng(216),
    )
    expected = math.erf(1.96 / (scale * math.sqrt(2.0)))
    # Four binomial standard errors, plus 0.01 for percentiles of 400 draws.
    tolerance = 4.0 * math.sqrt(expected * (1.0 - expected) / n_repeats) + 0.01
    assert float(result.coverage) == pytest.approx(expected, abs=tolerance)
    assert float(result.coverage + result.truth_below + result.truth_above) == (
        pytest.approx(1.0)
    )
    # The interval width is 2 × 1.96 σ, whatever the offset.
    sigma = math.hypot(0.5, 2.0 * 0.25)
    assert float(result.mean_width) == pytest.approx(3.92 * sigma, rel=0.02)


def test_offset_centre_coverage_limits_and_validation():
    # Limits that allow only the true value give a zero-width interval on it.
    pinned = offset_centre_coverage(
        lambda values: values,
        [1.0],
        [1.0],
        [0.5],
        2.0,
        3,
        5,
        np.random.default_rng(1),
        limits=(1.0, 1.0),
    )
    np.testing.assert_array_equal(pinned.coverage, [1.0])
    np.testing.assert_array_equal(pinned.mean_width, [0.0])

    def run(scale: float, n_repeats: int, n_draws: int) -> None:
        offset_centre_coverage(
            lambda values: values,
            [1.0],
            [1.0],
            [0.5],
            scale,
            n_repeats,
            n_draws,
            np.random.default_rng(1),
        )

    with pytest.raises(ValueError, match="at least 1 repeat"):
        run(1.0, 0, 5)
    with pytest.raises(ValueError, match="2 draws"):
        run(1.0, 3, 1)
    with pytest.raises(ValueError, match="non-negative"):
        run(-1.0, 3, 5)


def test_script_parameters_rebuild_the_true_scenario():
    base = default_benchmark_scenarios()["full_eight_causes"]
    assert _scenario_with(base, _budget_parameters(base)) == base


def test_script_smoke():
    result = run_benchmark(
        seed=186,
        mc_draws=10,
        star_realisations=2,
        n_stars=20_000,
        offset_repeats=2,
    )
    offsets = result["offset_coverage"]
    np.testing.assert_allclose(
        offsets["true_residual"], result["monte_carlo"]["true_residual"], atol=1e-12
    )
    assert set(offsets["by_offset_scale"]) == {"1.0", "2.0"}
    assert result["smooth"]["checks"]["criterion_1_pass"]
    assert result["smooth"]["checks"]["criterion_2_pass"]
    # Every isolation scenario must inject something to isolate.
    injected = result["smooth"]["checks"]["criterion_2_injected_max_abs"]
    assert len(injected) == len(CAUSE_NAMES)
    assert min(injected.values()) > 1e-2
    assert result["smooth"]["checks"]["criterion_3_pass"]
    assert result["smooth"]["checks"]["criterion_4_pass"]
    assert result["templates"]["checks"]["criterion_6_pass"]
