"""Run the Stage 2 synthetic-mock cause-budget benchmark harness.

Verifies the cause-budget method on synthetic two-population mocks where the
size of each injected cause is known, before applying the method to published
disagreements (issue #186). No Gaia survey data are used.

The script runs five checks:

1. Smooth noise-free benchmark suite across ``default_benchmark_scenarios()``,
   reporting accelerations (km/s/Myr), effective surface densities (M⊙/pc²)
   and mean slab densities (M⊙/pc³) at 200, 400, 800 and 1,200 pc.
2. Monte Carlo parameter-uncertainty propagation on ``full_eight_causes``,
   contrasting parameter-only intervals with overlap-aware intervals and
   checking recovery of the disequilibrium residual.
3. Finite-star Monte Carlo calibration using ``jeans_from_stars``, checking
   bias against windowed truth and empirical 95% interval coverage.
4. Inverse multi-height template fitting for both separable and collinear
   pairs of causes.
5. Coverage of the 95% interval on the disequilibrium residual when the assumed
   central values are offset from the truth.
"""

import argparse
import json
from dataclasses import replace
from pathlib import Path
from typing import Any

import numpy as np
from numpy.typing import NDArray

from dualgrav.causebudget import (
    CAUSE_NAMES,
    DEFAULT_HEIGHTS_PC,
    MockScenario,
    PopulationSpec,
    PrecomputedDisequilibrium,
    ShapleyBudget,
    StarMockSample,
    combined_cause_uncertainty,
    default_benchmark_scenarios,
    draw_star_mock_sample,
    evaluate_mock_disagreement,
    evaluate_star_mock_scenario,
    fit_template_cause_budget,
    monte_carlo_cause_budget,
    offset_centre_coverage,
    precompute_disequilibrium,
    shapley_budget,
)
from dualgrav.estimators import isothermal_window_truth
from dualgrav.provenance import run_metadata
from dualgrav.units import KMS_TO_PC_PER_MYR

OBSERVABLES: tuple[str, ...] = ("acceleration", "surface_density", "slab_density")
SINGLE_CAUSE_SCENARIOS: tuple[tuple[str, str], ...] = (
    ("single_disequilibrium", "disequilibrium"),
    ("single_tilt", "tilt"),
    ("single_selection", "selection"),
    ("single_density_law_fixed", "density_law"),
    ("single_rotation_curve", "rotation_curve"),
    ("single_one_d_approximation", "one_d_approximation"),
    ("single_mixed_populations_isothermal", "mixed_populations"),
    ("single_scale_lengths", "scale_lengths"),
)
FINITE_STAR_CAUSES: tuple[str, ...] = ("disequilibrium", "tilt", "selection")
WINDOW_HALF_WIDTH_PC = 150.0

# Uncertain parameters of the budget: standard deviation, lowest and highest
# value. The order matches ``_budget_parameters``.
PARAMETER_TABLE = np.array(
    [
        (0.03, -np.inf, np.inf),  # selection gradient, 1/kpc
        (0.8, -np.inf, np.inf),  # rotation-curve slope error, km/s/kpc
        (0.4, -np.inf, np.inf),  # its vertical gradient (hot), km/s/kpc²
        (0.25, -np.inf, np.inf),  # azimuthal gradient of u_z, km/s/kpc
        (0.15, 0.0, 1.0),  # assumed tilt alignment
        (0.03, 0.0, 0.4),  # cold mixing fraction
        (400.0, 1200.0, 6000.0),  # cold density scale length, pc
        (1200.0, 2000.0, 12000.0),  # cold cross-term scale length, pc
        (40.0, -np.inf, np.inf),  # cold mean radius offset, pc
        (0.015, 0.0, 0.4),  # hot mixing fraction
        (400.0, 1200.0, 6000.0),  # hot density scale length, pc
        (1200.0, 2000.0, 12000.0),  # hot cross-term scale length, pc
        (40.0, -np.inf, np.inf),  # hot mean radius offset, pc
    ]
)
PARAMETER_STD, PARAMETER_LOW, PARAMETER_HIGH = PARAMETER_TABLE.T

# Fixed before the run, in docs/methods/cause-budget.md (criterion 7).
OFFSET_SCALES: tuple[float, ...] = (1.0, 2.0)
MIN_OFFSET_COVERAGE = 0.90
RESIDUAL_FORMS: tuple[str, ...] = ("ablation", "observed_minus_modelled")


def _budget_to_dict(budget: ShapleyBudget) -> dict[str, Any]:
    return {
        "causes": list(budget.causes),
        "baseline": budget.baseline.tolist(),
        "total": budget.total.tolist(),
        "explained_total": budget.explained_total.tolist(),
        "shapley": budget.shapley.tolist(),
        "solo": budget.solo.tolist(),
        "ablation": budget.ablation.tolist(),
        "min_marginal": budget.min_marginal.tolist(),
        "max_marginal": budget.max_marginal.tolist(),
        "interactions": budget.interactions.tolist(),
        "signed_shares": [
            [None if np.isnan(x) else float(x) for x in row]
            for row in budget.signed_shares
        ],
        "magnitude_shares": [
            [None if np.isnan(x) else float(x) for x in row]
            for row in budget.magnitude_shares
        ],
        "closure_error": budget.closure_error,
    }


def _evaluate_smooth_suite() -> dict[str, Any]:
    """Run all smooth benchmark scenarios across all three observables."""
    scenarios = default_benchmark_scenarios()
    full_scenario = scenarios["full_eight_causes"]
    diseq = precompute_disequilibrium(full_scenario)

    results: dict[str, Any] = {}
    for name, scenario in scenarios.items():
        use_diseq = diseq if scenario.kick is not None else None
        per_obs: dict[str, Any] = {}
        for obs in OBSERVABLES:

            def _eval_smooth(
                active: frozenset[str],
                s: MockScenario = scenario,
                o: str = obs,
                d: PrecomputedDisequilibrium | None = use_diseq,
            ) -> NDArray[np.float64]:
                return evaluate_mock_disagreement(
                    s, active, observable=o, precomputed_diseq=d
                )

            budget = shapley_budget(CAUSE_NAMES, _eval_smooth)
            per_obs[obs] = _budget_to_dict(budget)
        results[name] = {
            "heights_pc": list(scenario.heights_pc),
            "observables": per_obs,
        }

    # Criterion 1: Null steady mock gives exact zero even with all causes active.
    null_acc = np.asarray(
        results["steady_null"]["observables"]["acceleration"]["total"]
    )
    null_max = float(np.max(np.abs(null_acc)))

    # Criterion 2: Single-cause isolation.
    isolation_errors: dict[str, float] = {}
    injected_sizes: dict[str, float] = {}
    for sc_name, active_cause in SINGLE_CAUSE_SCENARIOS:
        acc_data = results[sc_name]["observables"]["acceleration"]
        shap = np.asarray(acc_data["shapley"], dtype=float)
        solo = np.asarray(acc_data["solo"], dtype=float)
        idx = CAUSE_NAMES.index(active_cause)
        other_mask = [i != idx for i in range(len(CAUSE_NAMES))]
        err_active = float(np.max(np.abs(shap[:, idx] - solo[:, idx])))
        err_inactive = float(np.max(np.abs(shap[:, other_mask])))
        isolation_errors[sc_name] = max(err_active, err_inactive)
        # Isolating a cause of zero size would test nothing.
        injected_sizes[sc_name] = float(np.max(np.abs(solo[:, idx])))

    # Criterion 3: Exact Shapley closure on all scenarios and observables.
    max_closure = max(
        float(results[name]["observables"][obs]["closure_error"])
        for name in scenarios
        for obs in OBSERVABLES
    )

    # Criterion 4: Non-zero overlap interactions detected.
    tilt_scale_inter = np.asarray(
        results["overlap_tilt_scales"]["observables"]["acceleration"]["interactions"]
    )
    mix_sel_inter = np.asarray(
        results["overlap_mix_selection_density"]["observables"]["acceleration"][
            "interactions"
        ]
    )
    i_tilt = CAUSE_NAMES.index("tilt")
    i_scale = CAUSE_NAMES.index("scale_lengths")
    i_mix = CAUSE_NAMES.index("mixed_populations")
    i_sel = CAUSE_NAMES.index("selection")
    i_dens = CAUSE_NAMES.index("density_law")
    max_tilt_scale_inter = float(np.max(np.abs(tilt_scale_inter[:, i_tilt, i_scale])))
    max_mix_sel_inter = float(np.max(np.abs(mix_sel_inter[:, i_mix, i_sel])))
    max_mix_dens_inter = float(np.max(np.abs(mix_sel_inter[:, i_mix, i_dens])))

    return {
        "scenarios": results,
        "checks": {
            "criterion_1_null_max_abs": null_max,
            "criterion_1_pass": null_max < 1e-12,
            "criterion_2_isolation_max_err": isolation_errors,
            "criterion_2_injected_max_abs": injected_sizes,
            "criterion_2_pass": max(isolation_errors.values()) < 1e-12,
            "criterion_3_max_closure_err": max_closure,
            "criterion_3_pass": max_closure < 1e-12,
            "criterion_4_max_tilt_scale_interaction": max_tilt_scale_inter,
            "criterion_4_max_mix_selection_interaction": max_mix_sel_inter,
            "criterion_4_max_mix_density_interaction": max_mix_dens_inter,
            "criterion_4_pass": (
                max_tilt_scale_inter > 1e-4
                and max_mix_sel_inter > 1e-4
                and max_mix_dens_inter > 1e-4
            ),
        },
    }


def _budget_parameters(base: MockScenario) -> NDArray[np.float64]:
    """Return the true values of the uncertain parameters, in table order."""
    cold, hot = base.cold, base.hot
    return np.array(
        [
            cold.selection_gradient_per_kpc,
            cold.rotation_slope_error_kms_per_kpc,
            hot.rotation_slope_z_grad_kms_per_kpc2,
            base.du_z_dphi_kms_per_kpc,
            base.tilt_alignment_model,
            cold.mixing_fraction,
            cold.h_density_assumed_pc,
            cold.h_cross_assumed_pc,
            cold.mean_radius_offset_pc,
            hot.mixing_fraction,
            hot.h_density_assumed_pc,
            hot.h_cross_assumed_pc,
            hot.mean_radius_offset_pc,
        ]
    )


def _scenario_with(base: MockScenario, values: NDArray[np.float64]) -> MockScenario:
    """Return ``base`` with its uncertain parameters replaced by ``values``."""
    sel, rot, rot_z, du_z_dphi, align, *populations = map(float, values)

    def population(
        spec: PopulationSpec, own: list[float], rot_z_grad: float
    ) -> PopulationSpec:
        return replace(
            spec,
            selection_gradient_per_kpc=sel,
            rotation_slope_error_kms_per_kpc=rot,
            rotation_slope_z_grad_kms_per_kpc2=rot_z_grad,
            mixing_fraction=own[0],
            h_density_assumed_pc=own[1],
            h_cross_assumed_pc=own[2],
            mean_radius_offset_pc=own[3],
        )

    return replace(
        base,
        cold=population(base.cold, populations[:4], 0.0),
        hot=population(base.hot, populations[4:], rot_z),
        tilt_alignment_model=align,
        du_z_dphi_kms_per_kpc=du_z_dphi,
    )


def _evaluate_mc_uncertainty(n_draws: int, seed: int) -> dict[str, Any]:
    """Propagate parameter uncertainties on ``full_eight_causes``."""
    base = default_benchmark_scenarios()["full_eight_causes"]
    diseq = precompute_disequilibrium(base)
    truth_budget = shapley_budget(
        CAUSE_NAMES,
        lambda active: evaluate_mock_disagreement(
            base, active, observable="acceleration", precomputed_diseq=diseq
        ),
    )
    i_diseq = CAUSE_NAMES.index("disequilibrium")
    true_residual = truth_budget.ablation[:, i_diseq]

    true_values = _budget_parameters(base)

    def sample_eval(rng: np.random.Generator) -> Any:
        values = np.clip(
            rng.normal(true_values, PARAMETER_STD), PARAMETER_LOW, PARAMETER_HIGH
        )
        draw_scenario = _scenario_with(base, values)
        return lambda active: evaluate_mock_disagreement(
            draw_scenario, active, observable="acceleration", precomputed_diseq=diseq
        )

    rng = np.random.default_rng(seed)
    mc = monte_carlo_cause_budget(
        CAUSE_NAMES, sample_eval, n_draws, rng, residual_cause="disequilibrium"
    )
    if (
        mc.residual_mean is None
        or mc.residual_std is None
        or mc.residual_p025 is None
        or mc.residual_p975 is None
    ):
        raise RuntimeError("expected disequilibrium residual statistics")
    res_in_95 = bool(
        np.all(
            (true_residual >= mc.residual_p025) & (true_residual <= mc.residual_p975)
        )
    )

    param_width_95 = mc.shapley_p975 - mc.shapley_p025
    overlap_width_95 = mc.overlap_high_95 - mc.overlap_low_95
    i_tilt = CAUSE_NAMES.index("tilt")
    i_scale = CAUSE_NAMES.index("scale_lengths")
    corr_tilt_scale = [
        float(
            mc.shapley_covariance[h, i_tilt, i_scale]
            / np.sqrt(
                mc.shapley_covariance[h, i_tilt, i_tilt]
                * mc.shapley_covariance[h, i_scale, i_scale]
            )
        )
        for h in range(len(base.heights_pc))
    ]
    return {
        "n_draws": n_draws,
        "heights_pc": list(base.heights_pc),
        "causes": list(mc.causes),
        "shapley_mean": mc.shapley_mean.tolist(),
        "shapley_std": mc.shapley_std.tolist(),
        "shapley_p025": mc.shapley_p025.tolist(),
        "shapley_p975": mc.shapley_p975.tolist(),
        "overlap_low_95": mc.overlap_low_95.tolist(),
        "overlap_high_95": mc.overlap_high_95.tolist(),
        "overlap_minus_param_width_95": (overlap_width_95 - param_width_95).tolist(),
        "corr_tilt_scale_by_height": corr_tilt_scale,
        "residual_cause": mc.residual_cause,
        "true_residual": true_residual.tolist(),
        "residual_mean": mc.residual_mean.tolist(),
        "residual_std": mc.residual_std.tolist(),
        "residual_p025": mc.residual_p025.tolist(),
        "residual_p975": mc.residual_p975.tolist(),
        "true_residual_in_95_interval": res_in_95,
    }


def _evaluate_offset_coverage(
    n_repeats: int, n_draws: int, seed: int
) -> dict[str, Any]:
    """Measure 95% coverage of the residual when central values are wrong.

    ``ablation`` is the residual that the Monte Carlo check reports. Both of its
    terms use the assumed parameters, so additive errors cancel.
    ``observed_minus_modelled`` subtracts the modelled systematics from the true
    total disagreement, as an application to published values would.
    """
    base = default_benchmark_scenarios()["full_eight_causes"]
    diseq = precompute_disequilibrium(base)
    all_causes = frozenset(CAUSE_NAMES)
    systematics = all_causes - {"disequilibrium"}

    def disagreement(
        scenario: MockScenario, active: frozenset[str]
    ) -> NDArray[np.float64]:
        return evaluate_mock_disagreement(scenario, active, precomputed_diseq=diseq)

    observed = disagreement(base, all_causes)
    true_residual = observed - disagreement(base, systematics)

    def predict(values: NDArray[np.float64]) -> NDArray[np.float64]:
        scenario = _scenario_with(base, values)
        modelled = disagreement(scenario, systematics)
        return np.stack(
            [disagreement(scenario, all_causes) - modelled, observed - modelled]
        )

    by_scale: dict[str, Any] = {}
    for index, scale in enumerate(OFFSET_SCALES):
        result = offset_centre_coverage(
            predict,
            np.stack([true_residual, true_residual]),
            _budget_parameters(base),
            PARAMETER_STD,
            scale,
            n_repeats,
            n_draws,
            np.random.default_rng([seed, index]),
            limits=(PARAMETER_LOW, PARAMETER_HIGH),
        )
        by_scale[str(scale)] = {
            form: {
                "coverage_95": result.coverage[row].tolist(),
                "truth_below": result.truth_below[row].tolist(),
                "truth_above": result.truth_above[row].tolist(),
                "mean_width_95": result.mean_width[row].tolist(),
            }
            for row, form in enumerate(RESIDUAL_FORMS)
        }
    min_coverage = min(
        min(by_scale["1.0"][form]["coverage_95"]) for form in RESIDUAL_FORMS
    )
    return {
        "n_repeats": n_repeats,
        "n_draws": n_draws,
        "heights_pc": list(base.heights_pc),
        "true_residual": true_residual.tolist(),
        "by_offset_scale": by_scale,
        "checks": {
            "criterion_7_min_coverage": min_coverage,
            "criterion_7_pass": min_coverage >= MIN_OFFSET_COVERAGE,
        },
    }


def _evaluate_finite_star_suite(
    n_realisations: int, n_stars: int, seed: int
) -> dict[str, Any]:
    """Check finite-star recovery and 95% coverage against windowed truth."""
    base = default_benchmark_scenarios()["full_eight_causes"]
    scenario = MockScenario(
        **{
            **base.__dict__,
            "name": "finite_star_three_causes",
            "tilt_alignment_true": 1.0,
            "tilt_alignment_model": 0.0,
        }
    )
    diseq = precompute_disequilibrium(scenario)
    smooth_truth = shapley_budget(
        FINITE_STAR_CAUSES,
        lambda active: evaluate_mock_disagreement(
            scenario, active, observable="acceleration", precomputed_diseq=diseq
        ),
    )
    heights = np.asarray(scenario.heights_pc, dtype=float)
    win_cold = np.array(
        [
            isothermal_window_truth(
                scenario.potential,
                scenario.cold.sigma_z_kms * KMS_TO_PC_PER_MYR,
                float(h),
                WINDOW_HALF_WIDTH_PC,
            )
            / KMS_TO_PC_PER_MYR
            for h in heights
        ]
    )
    win_hot = np.array(
        [
            isothermal_window_truth(
                scenario.potential,
                scenario.hot.sigma_z_kms * KMS_TO_PC_PER_MYR,
                float(h),
                WINDOW_HALF_WIDTH_PC,
            )
            / KMS_TO_PC_PER_MYR
            for h in heights
        ]
    )
    window_baseline = win_cold - win_hot

    rng = np.random.default_rng(seed)
    shap_draws = []
    base_draws = []
    for _ in range(n_realisations):
        sample = draw_star_mock_sample(scenario, n_stars, rng)

        def _eval_star(
            active: frozenset[str], s: StarMockSample = sample
        ) -> NDArray[np.float64]:
            return evaluate_star_mock_scenario(
                scenario, s, active, window_half_width_pc=WINDOW_HALF_WIDTH_PC
            ).delta_a_kms_per_myr

        budget = shapley_budget(FINITE_STAR_CAUSES, _eval_star)
        shap_draws.append(budget.shapley)
        base_draws.append(budget.baseline)

    arr_shap = np.stack(shap_draws, axis=0)
    arr_base = np.stack(base_draws, axis=0)
    mean_shap = np.mean(arr_shap, axis=0)
    std_shap = np.std(arr_shap, axis=0, ddof=1)
    se_shap = std_shap / np.sqrt(n_realisations)
    bias_shap = mean_shap - smooth_truth.shapley
    p025, p975 = np.percentile(arr_shap, [2.5, 97.5], axis=0)
    coverage_95 = np.mean(
        (smooth_truth.shapley >= arr_shap - 1.96 * std_shap)
        & (smooth_truth.shapley <= arr_shap + 1.96 * std_shap),
        axis=0,
    )
    # Criterion 5 uses empirical 95% interval bounds on the non-disequilibrium
    # causes where windowed and pointwise truth agree closely.
    mean_base_bias = np.mean(arr_base, axis=0) - window_baseline
    se_base = np.std(arr_base, axis=0, ddof=1) / np.sqrt(n_realisations)

    # Tilt is added analytically, so it has no scatter and its z is only rounding.
    # Selection is the only one of the two that sampling noise tests.
    z_mean_tilt_sel = np.abs(bias_shap[:, 1:] / np.maximum(se_shap[:, 1:], 1e-12))
    # The disequilibrium truth is pointwise, and the estimate is a window average.
    # Its z is reported, but is not part of criterion 5.
    z_mean_diseq = np.abs(bias_shap[:, 0] / np.maximum(se_shap[:, 0], 1e-12))
    min_cov_95 = float(np.min(coverage_95))
    return {
        "n_realisations": n_realisations,
        "n_stars_per_population": n_stars,
        "window_half_width_pc": WINDOW_HALF_WIDTH_PC,
        "causes": list(FINITE_STAR_CAUSES),
        "heights_pc": list(heights),
        "window_baseline_truth": window_baseline.tolist(),
        "baseline_mean_bias": mean_base_bias.tolist(),
        "baseline_se": se_base.tolist(),
        "smooth_shapley_truth": smooth_truth.shapley.tolist(),
        "mean_shapley": mean_shap.tolist(),
        "std_shapley": std_shap.tolist(),
        "se_shapley": se_shap.tolist(),
        "bias_shapley": bias_shap.tolist(),
        "p025": p025.tolist(),
        "p975": p975.tolist(),
        "nominal_95_coverage": coverage_95.tolist(),
        "checks": {
            "max_abs_z_mean_tilt_selection": float(np.max(z_mean_tilt_sel)),
            "max_abs_z_mean_disequilibrium": float(np.max(z_mean_diseq)),
            "criterion_5_baseline_max_z": float(
                np.max(np.abs(mean_base_bias / np.maximum(se_base, 1e-12)))
            ),
            "min_nominal_95_coverage": min_cov_95,
            "criterion_5_pass": bool(
                np.max(z_mean_tilt_sel) < 3.5
                and np.max(np.abs(mean_base_bias / np.maximum(se_base, 1e-12))) < 3.5
                and min_cov_95 >= 0.85
            ),
        },
    }


def _evaluate_template_collinearity() -> dict[str, Any]:
    """Compare separable vs collinear multi-height template recovery."""
    heights = np.asarray(DEFAULT_HEIGHTS_PC, dtype=float)
    z_kpc = heights / 1000.0
    obs_sigma = 0.005
    obs_cov = np.eye(heights.size) * obs_sigma**2

    # Case A: Separable templates (constant, linear, quadratic-like).
    x_sep = np.column_stack([np.ones_like(z_kpc), z_kpc, z_kpc**2])
    beta_true_sep = np.array([-0.03, 0.04, -0.02])
    y_sep = x_sep @ beta_true_sep
    res_sep = fit_template_cause_budget(
        ("one_d_approximation", "selection", "rotation_curve"),
        y_sep,
        obs_cov,
        x_sep,
        prior_mean=np.zeros(3),
        prior_cov=np.eye(3) * 0.5**2,
    )

    # Case B: Collinear tilt + rotation_curve height profiles (nearly linear in z).
    x_tilt = z_kpc / np.hypot(8.122, z_kpc)
    x_rot = z_kpc / 8.122
    x_col = np.column_stack([x_tilt, x_rot])
    beta_true_col = np.array([0.40, -0.35])
    y_col = x_col @ beta_true_col
    prior_std_col = 0.5
    res_col = fit_template_cause_budget(
        ("tilt", "rotation_curve"),
        y_col,
        obs_cov,
        x_col,
        prior_mean=np.zeros(2),
        prior_cov=np.eye(2) * prior_std_col**2,
    )
    # Match scales so the sum corresponds to a unit-scale profile at 1 kpc.
    x_col_unit = np.column_stack([x_tilt / x_tilt[2], x_rot / x_rot[2]])
    beta_true_unit = np.array([0.08, -0.05])
    y_col_unit = x_col_unit @ beta_true_unit
    res_col_unit = fit_template_cause_budget(
        ("tilt", "rotation_curve"),
        y_col_unit,
        obs_cov,
        x_col_unit,
        prior_mean=np.zeros(2),
        prior_cov=np.eye(2) * prior_std_col**2,
    )
    sum_mean, sum_std = combined_cause_uncertainty(res_col_unit, (0, 1))
    min_individual_std = float(np.min(res_col_unit.posterior_std))
    corr_01 = float(res_col_unit.posterior_corr[0, 1])

    return {
        "heights_pc": list(heights),
        "separable": {
            "causes": list(res_sep.causes),
            "true_beta": beta_true_sep.tolist(),
            "posterior_mean": res_sep.posterior_mean.tolist(),
            "posterior_std": res_sep.posterior_std.tolist(),
            "posterior_corr": res_sep.posterior_corr.tolist(),
            "prior_shrinkage": res_sep.prior_shrinkage.tolist(),
            "chi2": res_sep.chi2,
        },
        "collinear": {
            "causes": list(res_col_unit.causes),
            "true_beta": beta_true_unit.tolist(),
            "posterior_mean": res_col_unit.posterior_mean.tolist(),
            "posterior_std": res_col_unit.posterior_std.tolist(),
            "posterior_corr": res_col_unit.posterior_corr.tolist(),
            "prior_shrinkage": res_col_unit.prior_shrinkage.tolist(),
            "combined_sum_mean": sum_mean,
            "combined_sum_std": sum_std,
            "raw_scale_corr": float(res_col.posterior_corr[0, 1]),
            "chi2": res_col_unit.chi2,
        },
        "checks": {
            "separable_min_shrinkage": float(np.min(res_sep.prior_shrinkage)),
            "collinear_corr_01": corr_01,
            "collinear_tightening_ratio": min_individual_std / sum_std,
            "criterion_6_pass": bool(
                corr_01 < -0.9 and min_individual_std / sum_std > 3.0
            ),
        },
    }


def run_benchmark(
    seed: int = 186,
    mc_draws: int = 200,
    star_realisations: int = 40,
    n_stars: int = 100_000,
    offset_repeats: int = 400,
) -> dict[str, Any]:
    """Execute the full Stage 2 mock cause-budget verification suite."""
    smooth = _evaluate_smooth_suite()
    mc = _evaluate_mc_uncertainty(mc_draws, seed)
    stars = _evaluate_finite_star_suite(star_realisations, n_stars, seed + 1)
    templates = _evaluate_template_collinearity()
    offsets = _evaluate_offset_coverage(offset_repeats, mc_draws, seed + 2)
    all_pass = bool(
        smooth["checks"]["criterion_1_pass"]
        and smooth["checks"]["criterion_2_pass"]
        and smooth["checks"]["criterion_3_pass"]
        and smooth["checks"]["criterion_4_pass"]
        and stars["checks"]["criterion_5_pass"]
        and templates["checks"]["criterion_6_pass"]
        and offsets["checks"]["criterion_7_pass"]
    )
    return {
        "smooth": smooth,
        "monte_carlo": mc,
        "finite_stars": stars,
        "templates": templates,
        "offset_coverage": offsets,
        "all_criteria_pass": all_pass,
    }


def _print_summary(payload: dict[str, Any]) -> None:
    sc = payload["smooth"]["checks"]
    st = payload["finite_stars"]["checks"]
    tm = payload["templates"]["checks"]
    print("Stage 2 mock cause-budget verification summary:")
    c1_val = sc["criterion_1_null_max_abs"]
    c2_val = max(sc["criterion_2_isolation_max_err"].values())
    c3_val = sc["criterion_3_max_closure_err"]
    print(f"  C1 null max |Δa|:           {c1_val:.2e} ({sc['criterion_1_pass']})")
    print(f"  C2 max isolation error:     {c2_val:.2e} ({sc['criterion_2_pass']})")
    print(f"  C3 max closure error:       {c3_val:.2e} ({sc['criterion_3_pass']})")
    print(
        "  C4 interactions (t-s,m-s,m-d): "
        f"{sc['criterion_4_max_tilt_scale_interaction']:.4f}, "
        f"{sc['criterion_4_max_mix_selection_interaction']:.4f}, "
        f"{sc['criterion_4_max_mix_density_interaction']:.4f} "
        f"({sc['criterion_4_pass']})"
    )
    print(
        f"  C5 star max |z| (t/s,base): {st['max_abs_z_mean_tilt_selection']:.2f}, "
        f"{st['criterion_5_baseline_max_z']:.2f} ({st['criterion_5_pass']})"
    )
    print(
        f"  C6 collinear corr, ratio:   {tm['collinear_corr_01']:.4f}, "
        f"{tm['collinear_tightening_ratio']:.2f}x ({tm['criterion_6_pass']})"
    )
    oc = payload["offset_coverage"]["checks"]
    print(
        f"  C7 min offset coverage:     {oc['criterion_7_min_coverage']:.4f} "
        f"({oc['criterion_7_pass']})"
    )
    print(f"  Overall pass:               {payload['all_criteria_pass']}")


def main() -> None:
    """Run the benchmark CLI and save results with provenance metadata."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path("results/stage2_cause_budget_mock"),
        help="Directory for output JSON.",
    )
    parser.add_argument("--seed", type=int, default=186, help="Random seed.")
    parser.add_argument(
        "--mc-draws",
        type=int,
        default=200,
        help="Number of Monte Carlo parameter-uncertainty draws.",
    )
    parser.add_argument(
        "--star-realisations",
        type=int,
        default=40,
        help="Number of finite-star realisations.",
    )
    parser.add_argument(
        "--n-stars",
        type=int,
        default=100_000,
        help="Number of stars drawn per population in each finite-star run.",
    )
    parser.add_argument(
        "--offset-repeats",
        type=int,
        default=400,
        help="Number of sets of wrong central values for each offset size.",
    )
    args = parser.parse_args()

    result = run_benchmark(
        seed=args.seed,
        mc_draws=args.mc_draws,
        star_realisations=args.star_realisations,
        n_stars=args.n_stars,
        offset_repeats=args.offset_repeats,
    )
    payload: dict[str, Any] = {
        **result,
        "provenance": run_metadata(
            parameters={
                "seed": args.seed,
                "mc_draws": args.mc_draws,
                "star_realisations": args.star_realisations,
                "n_stars": args.n_stars,
                "offset_repeats": args.offset_repeats,
                "offset_scales": list(OFFSET_SCALES),
                "heights_pc": list(DEFAULT_HEIGHTS_PC),
                "window_half_width_pc": WINDOW_HALF_WIDTH_PC,
            },
            seed=args.seed,
        ),
    }

    args.output_dir.mkdir(parents=True, exist_ok=True)
    out_path = args.output_dir / "stage2_cause_budget_mock.json"
    out_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    _print_summary(payload)
    print(f"Wrote {out_path}")


if __name__ == "__main__":
    main()
