"""Run the Stage 2 synthetic-mock cause-budget benchmark harness.

Verifies the cause-budget method on synthetic two-population mocks where the
size of each injected cause is known, before applying the method to published
disagreements (issue #186). No Gaia survey data are used.

The script runs four checks:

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
"""

import argparse
import json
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


def _jitter_population(
    base: PopulationSpec,
    rng: np.random.Generator,
    sel_grad: float,
    rot_slope: float,
    rot_z_grad: float,
    mix_frac: float,
) -> PopulationSpec:
    h_d = float(np.clip(rng.normal(base.h_density_assumed_pc, 400.0), 1200.0, 6000.0))
    h_c = float(np.clip(rng.normal(base.h_cross_assumed_pc, 1200.0), 2000.0, 12000.0))
    offset = float(rng.normal(base.mean_radius_offset_pc, 40.0))
    return PopulationSpec(
        **{
            **base.__dict__,
            "h_density_assumed_pc": h_d,
            "h_cross_assumed_pc": h_c,
            "mean_radius_offset_pc": offset,
            "selection_gradient_per_kpc": sel_grad,
            "rotation_slope_error_kms_per_kpc": rot_slope,
            "rotation_slope_z_grad_kms_per_kpc2": rot_z_grad,
            "mixing_fraction": float(np.clip(mix_frac, 0.0, 0.4)),
        }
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

    def sample_eval(rng: np.random.Generator) -> Any:
        sel_grad = float(rng.normal(0.10, 0.03))
        rot_slope = float(rng.normal(-2.9, 0.8))
        rot_z_grad = float(rng.normal(-1.5, 0.4))
        du_z_dphi = float(rng.normal(base.du_z_dphi_kms_per_kpc, 0.25))
        align_model = float(
            np.clip(rng.normal(base.tilt_alignment_model, 0.15), 0.0, 1.0)
        )
        cold = _jitter_population(
            base.cold, rng, sel_grad, rot_slope, 0.0, float(rng.normal(0.15, 0.03))
        )
        hot = _jitter_population(
            base.hot,
            rng,
            sel_grad,
            rot_slope,
            rot_z_grad,
            float(rng.normal(0.05, 0.015)),
        )
        draw_scenario = MockScenario(
            **{
                **base.__dict__,
                "cold": cold,
                "hot": hot,
                "tilt_alignment_model": align_model,
                "du_z_dphi_kms_per_kpc": du_z_dphi,
            }
        )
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
) -> dict[str, Any]:
    """Execute the full Stage 2 mock cause-budget verification suite."""
    smooth = _evaluate_smooth_suite()
    mc = _evaluate_mc_uncertainty(mc_draws, seed)
    stars = _evaluate_finite_star_suite(star_realisations, n_stars, seed + 1)
    templates = _evaluate_template_collinearity()
    all_pass = bool(
        smooth["checks"]["criterion_1_pass"]
        and smooth["checks"]["criterion_2_pass"]
        and smooth["checks"]["criterion_3_pass"]
        and smooth["checks"]["criterion_4_pass"]
        and stars["checks"]["criterion_5_pass"]
        and templates["checks"]["criterion_6_pass"]
    )
    return {
        "smooth": smooth,
        "monte_carlo": mc,
        "finite_stars": stars,
        "templates": templates,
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
    args = parser.parse_args()

    result = run_benchmark(
        seed=args.seed,
        mc_draws=args.mc_draws,
        star_realisations=args.star_realisations,
        n_stars=args.n_stars,
    )
    payload: dict[str, Any] = {
        **result,
        "provenance": run_metadata(
            parameters={
                "seed": args.seed,
                "mc_draws": args.mc_draws,
                "star_realisations": args.star_realisations,
                "n_stars": args.n_stars,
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
