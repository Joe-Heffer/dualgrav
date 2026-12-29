# Stage 2 cause-budget method

How the project breaks a disagreement between two stellar populations into contributions from overlapping causes, and how the method is tested on synthetic mocks before being applied to published disagreements (issue #186). No Gaia survey data are used in the mock harness.

The code is in `src/dualgrav/causebudget.py`, and the benchmark script is `scripts/stage2_cause_budget_mock.py`.

## The eight candidate causes

Stage 2 tracks eight candidate causes of a population disagreement:

* `disequilibrium`: time-dependent vertical motion after a kick or forcing.
* `tilt`: omitting or mis-modelling the radial–vertical velocity covariance term.
* `selection`: an unmodelled vertical gradient in the share of stars seen.
* `density_law`: replacing the sample density slope with an assumed form (fixed exponential, fixed sech², or fitted exponential).
* `rotation_curve`: an error in the circular-speed slope $dv_c/dR$ (and optionally its vertical gradient).
* `one_d_approximation`: omitted 3D cylindrical Jeans terms, namely radial advection, azimuthal advection (including asymmetric drift across a vertical velocity gradient), and azimuthal cross-covariance.
* `mixed_populations`: contamination of each population by stars from the other.
* `scale_lengths`: wrong assumed radial density or tilt scale lengths, and different mean Galactocentric radii between populations.

## Observables, signs and units

Every comparison reports three observables at 200, 400, 800 and 1,200 pc:

* **Vertical acceleration** $a_z$ in km/s/Myr (at $z > 0$, downward pull is negative).
* **Effective surface density** $\Sigma_{\text{eff}}(z) = -a_z(z)/(2\pi G)$ in M⊙/pc².
* **Mean slab density** $\bar{\rho}(z) = \Sigma_{\text{eff}}(z)/(2z)$ in M⊙/pc³.

Differences are always cold minus hot. Errors are estimate minus truth. For the rotation curve, `slope_error_kms_per_kpc` is defined as $(dv_c/dR)_{\text{true}} - (dv_c/dR)_{\text{assumed}}$. A negative slope error (for example, modelling a falling rotation curve as flat) shifts the inferred local density up by $\delta\rho = -(2v_c/R)\,\Delta s/(4\pi G) > 0$, and shifts the equivalent acceleration down ($\delta a < 0$ at $z > 0$).

A small acceleration difference near the plane turns into a large mean slab density difference because of the $1/(2z)$ factor.

## Exact Shapley decomposition and overlaps

One-at-a-time ablations do not sum to the total disagreement when causes interact. For example:

* Wrong tilt alignment and wrong radial scale lengths multiply inside the tilt term.
* Unmodelled selection bias multiplies a population's velocity dispersion, which changes when populations are mixed.
* A fitted density law responds to both mixing and selection.

For a subset evaluator $v(S)$ over $M$ causes $C$, `shapley_budget` evaluates all $2^M$ subsets (up to $M = 12$) and reports:

* **Exact Shapley value** $\phi_i = \sum_{S \subseteq C\setminus\{i\}} \frac{|S|!(M-|S|-1)!}{M!}[v(S\cup\{i\}) - v(S)]$, which satisfies $\sum_i \phi_i = v(C) - v(\emptyset)$.
* **Solo effect** $v(\{i\}) - v(\emptyset)$ and **ablation effect** $v(C) - v(C\setminus\{i\})$.
* **Overlap range** $[\min_S \Delta_i v(S), \max_S \Delta_i v(S)]$, showing how much cause $i$'s marginal contribution varies depending on which other causes are present.
* **Pairwise Shapley interaction index** $I_{ij} = \sum_{T \subseteq C \setminus \{i, j\}} \frac{|T|!\,(M - |T| - 2)!}{(M - 1)!}\,[v(T \cup \{i, j\}) - v(T \cup \{i\}) - v(T \cup \{j\}) + v(T)]$ ([Grabisch and Roubens (1999)](https://doi.org/10.1007/s001820050125), Eq. 15), symmetric with zeros on the diagonal. Any non-zero baseline $v(\emptyset)$ cancels in the second-order difference.
* **Signed shares** $\phi_i / [v(C) - v(\emptyset)]$ and **magnitude shares** $|\phi_i| / \sum_j |\phi_j|$. Each is NaN when its denominator is at most $10^{-12}$ in magnitude, so rounding noise is not reported as a share.

## Uncertainty propagation and residuals

`monte_carlo_cause_budget` draws realisations of the uncertain parameters (scale lengths, mean radius offsets, selection gradient, rotation-curve slope and its vertical gradient, tilt alignment, azimuthal vertical-velocity gradient, and mixing fractions) and runs `shapley_budget` on each draw. It reports:

* **Parameter-only intervals** (16th/84th and 2.5th/97.5th percentiles of $\phi_i$).
* **Overlap-aware intervals** (16th/2.5th percentile of the minimum marginal effect to 84th/97.5th percentile of the maximum marginal effect).
* **Covariance** of $\phi$ across draws.
* **Residual recovery** for a withheld cause (for example `disequilibrium`): the distribution of $v(C) - v(C\setminus\{\text{disequilibrium}\})$ after removing the modelled systematics.

## Multi-height template collinearity check

`fit_template_cause_budget` fits cause amplitudes $\beta$ to a multi-height disagreement vector $y = X\beta + \epsilon$ with exact conjugate Gaussian inference. It reports marginal posterior uncertainties, the posterior correlation matrix, prior shrinkage $1 - \mathrm{Var}_{\text{post}}/\mathrm{Var}_{\text{prior}}$, and $\chi^2$. `combined_cause_uncertainty` computes the uncertainty of a sum of amplitudes using the full covariance, showing when collinear causes constrain their sum much better than either alone.

## Synthetic mock harness

The benchmark suite (`default_benchmark_scenarios`) uses thin-disc (20 km/s) and thick-disc (37 km/s) populations in `DiscHaloPotential(53.0, 250.0, 0.0084)` at 200, 400, 800 and 1,200 pc. It includes:

* A **smooth noise-free model** using analytic steady-state moments and `simulation.simulate` snapshots normalised by $\sqrt{2\pi}\,\sigma$ so that midplane density is $\nu(0) = 1$ in equilibrium.
* A **finite-star mock** drawing particles via `mock.draw_isothermal` and `mock.make_mock`, drawing correlated radial velocities matched to `aligned_cross_term`, converting midplane mixing fractions to column-density sampling probabilities, applying common-random-number thinning for selection, estimating accelerations with two-sided `jeans_from_stars` averaging, and estimating the tilt term from the stars via `remove_flow`, `window_mean` and `tilt_term`. It compares against window-averaged truth (using `window_average` for kicked snapshots) and estimates each single realisation's sampling standard error from star-level influence functions. With an assumed density law, the mean flow is fitted on each side of the plane separately, so that breathing is not counted as velocity dispersion.

## Verification criteria

Criteria 1 to 6 were fixed before running `scripts/stage2_cause_budget_mock.py` for `docs/results/cause-budget-mocks.md`. They were not recorded separately. They were first committed together with the results, so the git history cannot show that they came first. Criterion 5 was later updated for issue #215. The update was committed before its run, but the results of the earlier version were already known. Criteria for later runs will be committed before the results.

They are:

* **Criterion 1 (null):** On `steady_null` (with all eight causes active), maximum $|a_{\text{cold}} - a_{\text{hot}}|$ is below $10^{-12}$ km/s/Myr.
* **Criterion 2 (isolation):** On each single-cause scenario, the Shapley value matches the solo value and all inactive causes are zero to within $10^{-12}$ km/s/Myr.
* **Criterion 3 (closure):** Across every benchmark scenario and all three observables, $|\sum_i \phi_i - [v(C) - v(\emptyset)]|$ is below $10^{-12}$.
* **Criterion 4 (overlaps):** On `overlap_tilt_scales` and `overlap_mix_selection_density`, pairwise interaction indices exceed $10^{-4}$ km/s/Myr for tilt–scale lengths, mixing–selection and mixing–density law.
* **Criterion 5 (finite-star recovery):** Over 40 realisations with 100,000 stars per population, mean biases against window-averaged truth for `baseline` and all three causes (`disequilibrium`, `tilt` and `selection`) have $|z| < 3.5$, and the empirical nominal 95% coverage across `baseline` and all three causes at all heights — computed using each single realisation's own first-order sampling standard error, not the scatter across realisations — is at least 85%. For 40 trials at 95% coverage, the chance of falling below this is about 0.3%.
* **Criterion 6 (collinearity):** On the collinear tilt plus rotation-curve template test, the posterior correlation is below $-0.9$ and the combined sum uncertainty is more than 3 times tighter than the smaller marginal uncertainty.

### Criterion 7: wrong central values

This criterion was added for issue #216. It was committed before its first full run. The results of criteria 1 to 6 were already known, including the residual intervals for draws centred on the truth.

The Monte Carlo draws above are centred on the true parameters. For published disagreements the central values will be wrong by an unknown amount. `offset_centre_coverage` tests this on `full_eight_causes`:

* Each repeat draws one set of assumed central values around the truth, for all 13 uncertain parameters at once. The offsets are Gaussian.
* It then makes 200 parameter draws around those central values, with the same standard deviations as before. The 95% interval is the 2.5th to 97.5th percentile.
* Parameters with physical limits are moved to the limit if a central value or a draw falls outside.
* There are 400 repeats at each of two offset sizes. The offset standard deviation is 1 or 2 times the assumed parameter uncertainty. At 1, the stated uncertainties are the right size. At 2, they are half the size they should be.

Two forms of the disequilibrium residual are tested against the same true value:

* **Ablation:** $v(C) - v(C\setminus\{\text{disequilibrium}\})$, with both terms at the assumed parameters. This is the residual that `monte_carlo_cause_budget` reports. Errors that add the same amount to both terms cancel, so it feels a wrong parameter only through its overlap with disequilibrium. It also uses the true kick.
* **Observed minus modelled:** the true total disagreement minus $v(C\setminus\{\text{disequilibrium}\})$ at the assumed parameters. This is what an application to published values can compute. It feels every wrong parameter.

The criterion is:

* **Criterion 7 (wrong central values):** With offsets of 1 times the assumed uncertainty, the 95% interval contains the true residual in at least 90% of repeats, for both forms and at every height.

A linear model would give about 94 to 95% here. The binomial standard error for 400 repeats is about 1.2 percentage points, so 90% is more than three standard errors below that. Offsets of 2 times the uncertainty are a stress test with no threshold. A linear model would give about 67%.

The criterion [failed at 800 pc](../results/cause-budget-mocks.md#coverage-with-wrong-central-values) for the ablation form. The threshold and the method have not been changed.

## Changes made after seeing results

A review of the first full run led to these changes. No threshold changed, and every number already reported stayed the same.

* **Density-law isolation:** Criterion 2 first used a fitted exponential for `density_law`. For isothermal populations the fit biases $a_z$ equally whatever their dispersion, so the injected difference was zero and the check tested nothing. It now uses `single_density_law_fixed`, which injects up to 0.19 km/s/Myr. The script also reports the size injected in each isolation scenario.
* **Mean flow:** the finite-star density-law estimate fitted one mean flow to both sides of the plane together. Breathing then counted as velocity dispersion. No reported finite-star result used this path.

## What this does not show

* The truth and the smooth estimates come from the same forward model. Criteria 1 to 3 therefore test the bookkeeping, and not whether the formula for each cause is right. The formulae have separate symbolic and unit tests.
* Criterion 5 tests first-order sampling noise on 1D vertical draws with synthetic correlated radial velocities and fixed radial scale lengths. It does not include Gaia measurement errors, scale-length uncertainty in the single-sample error, or 3D dynamical coupling.
* Passing synthetic mocks checks the decomposition algebra, sign conventions and uncertainty machinery. It does not determine which causes explain any real published disagreement.
* The smooth mock treats disequilibrium as a 1D breathing kick and adds 3D terms linearly. It does not capture coupled 3D dynamical evolution.
* Finite-star mocks do not include Gaia parallax errors, dust extinction or catalogue selection beyond a simple height gradient.
