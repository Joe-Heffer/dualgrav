# Stage 2 cause-budget mock results

Verification results for the [Stage 2 cause-budget method](../methods/cause-budget.md) on synthetic two-population mocks where every injected cause has a known size (issue #186). No Gaia survey data were used.

## Provenance

* Script: `scripts/stage2_cause_budget_mock.py`
* Commit: `8742c9a89fdbe377335ff9f1421131ffbb0edafc` (`git_uncommitted_changes: false`)
* Created (UTC): `2026-12-29T20:48:46+00:00`
* Seed: `186`
* Parameters: `mc_draws = 200`, `star_realisations = 40`, `offset_repeats = 400`, `offset_scales = [1, 2]`, `n_stars = 100000` per population, `heights_pc = [200, 400, 800, 1200]`, `window_half_width_pc = 150`
* Runtime versions: Python `3.12.3`, `dualgrav` `0.1.0`, NumPy `2.5.5`, SciPy `1.18.1`, Matplotlib `3.11.2`

Before the final run of the original harness (#186), a missing `"none"` option on `MockScenario.density_law_mode` caused `steady_null` and non-`density_law` single-cause scenarios to inject a fixed-exponential bias when all eight causes were toggled on (failing Criterion 2 at 1.07 km/s/Myr). Adding `density_law_mode="none"`, fixing the `sech²(z / (2 h_z))` asymptotic slope, and letting fixed literature density laws shadow sample selection resolved this at the root without changing any threshold.

A later review changed the `density_law` isolation scenario and the finite-star density-law estimate ([what changed](../methods/cause-budget.md#changes-made-after-seeing-results)). Issue #215 then updated the finite-star harness to draw correlated radial velocities, estimate tilt from the stars, compare all terms against window-averaged truth (using `window_average`), and compute single-sample 95% coverage from star-level influence functions. Issue #216 added [criterion 7](../methods/cause-budget.md#criterion-7-wrong-central-values).

The two changes were first run separately. The run recorded here repeats both on the merged code, and gave the same numbers as each separate run.

## Summary of criteria

Criteria 1 to 6 from the [Stage 2 cause-budget method](../methods/cause-budget.md#verification-criteria) passed. They were first committed together with their results. The updated criterion 5 (#215) was committed before its first run (`7481992`). Criterion 7 failed. It was committed before its first full run (`4dae52d`).

| Criterion | Metric | Measured | Threshold | Result |
|---|---|---|---|---|
| 1 (null) | Max $|a_{\text{cold}} - a_{\text{hot}}|$ on `steady_null` (km/s/Myr) | `2.22e-16` | $< 10^{-12}$ | Pass |
| 2 (isolation) | Max isolation error across 8 single-cause mocks, which inject 0.031 to 0.76 (km/s/Myr) | `1.11e-15` | $< 10^{-12}$ | Pass |
| 3 (closure) | Max Shapley closure error across all scenarios and observables | `6.04e-14` | $< 10^{-12}$ | Pass |
| 4 (overlaps) | Max $|I_{ij}|$ for `tilt × scale_lengths`, `mix × selection`, `mix × density_law` (km/s/Myr) | `0.0371`, `0.1278`, `1.0104` | all $> 10^{-4}$ | Pass |
| 5 (finite stars) | Max $|z|$ across all three causes and `baseline`; min single-sample 95% coverage | `2.00`, `0.41`; `0.875` | $|z| < 3.5$; cov $\ge 0.85$ | Pass |
| 6 (collinearity) | `tilt`–`rotation_curve` correlation; sum tightening ratio | `-1.0000`; `111.57×` | $< -0.9$; $> 3.0\times$ | Pass |
| 7 (wrong central values) | Min 95% coverage of the disequilibrium residual, offsets of 1 times the uncertainty | `0.8875` | $\ge 0.90$ | **Fail** |

## Eight-cause smooth benchmark

Cold (20 km/s) minus hot (37 km/s) disagreement in `full_eight_causes`. Differences are reported in all three observables at 200, 400, 800 and 1,200 pc.

### Vertical acceleration (km/s/Myr)

Closure error: `2.22e-16`. Total disagreement: `[0.0555, 0.1876, -0.6203, -1.0808]`.

| Cause | Shapley (200, 400, 800, 1200 pc) | Solo (200, 400, 800, 1200 pc) | Ablation (200, 400, 800, 1200 pc) |
|---|---|---|---|
| `disequilibrium` | `+0.0047, +0.0184, +0.0986, +0.1345` | `+0.0222, -0.0604, +0.3954, +0.0981` | `-0.0267, +0.1118, -0.2790, +0.2461` |
| `tilt` | `-0.0175, -0.0351, -0.0707, -0.1073` | `-0.0200, -0.0401, -0.0808, -0.1226` | `-0.0150, -0.0301, -0.0606, -0.0919` |
| `selection` | `-0.0899, -0.0877, -0.0742, -0.0609` | `-0.0991, -0.0991, -0.0991, -0.0991` | `-0.0804, -0.0758, -0.0489, -0.0216` |
| `density_law` | `+0.1402, +0.2480, -0.2124, -0.4456` | `0.0000, 0.0000, 0.0000, 0.0000` | `+0.2661, +0.5101, -0.5059, -0.8170` |
| `rotation_curve` | `+0.0012, +0.0058, +0.0254, +0.0588` | `+0.0017, +0.0069, +0.0277, +0.0623` | `+0.0007, +0.0048, +0.0232, +0.0553` |
| `one_d_approximation` | `-0.0307, -0.0307, -0.0307, -0.0307` | `-0.0307, -0.0307, -0.0307, -0.0307` | `-0.0307, -0.0307, -0.0307, -0.0307` |
| `mixed_populations` | `+0.1480, +0.2121, -0.1899, -0.4499` | `0.0000, 0.0000, 0.0000, 0.0000` | `+0.2822, +0.4387, -0.4606, -0.8247` |
| `scale_lengths` | `-0.1006, -0.1434, -0.1665, -0.1798` | `-0.1026, -0.1473, -0.1744, -0.1916` | `-0.0986, -0.1395, -0.1587, -0.1679` |

### Effective surface density (M⊙/pc²)

Closure error: `5.33e-15`. Total disagreement: `[-2.0070, -6.7876, +22.4464, +39.1090]`.

| Cause | Shapley (200, 400, 800, 1200 pc) |
|---|---|
| `disequilibrium` | `-0.1718, -0.6675, -3.5663, -4.8662` |
| `tilt` | `+0.6336, +1.2694, +2.5571, +3.8822` |
| `selection` | `+3.2527, +3.1735, +2.6836, +2.2038` |
| `density_law` | `-5.0713, -8.9751, +7.6843, +16.1218` |
| `rotation_curve` | `-0.0435, -0.2114, -0.9205, -2.1275` |
| `one_d_approximation` | `+1.1101, +1.1101, +1.1101, +1.1101` |
| `mixed_populations` | `-5.3565, -7.6754, +6.8720, +16.2801` |
| `scale_lengths` | `+3.6397, +5.1887, +6.0262, +6.5046` |

### Mean slab density (M⊙/pc³)

Closure error: `3.47e-18`. Total disagreement: `[-0.0050, -0.0085, +0.0140, +0.0163]`.

| Cause | Shapley (200, 400, 800, 1200 pc) |
|---|---|
| `disequilibrium` | `-0.0004, -0.0008, -0.0022, -0.0020` |
| `tilt` | `+0.0016, +0.0016, +0.0016, +0.0016` |
| `selection` | `+0.0081, +0.0040, +0.0017, +0.0009` |
| `density_law` | `-0.0127, -0.0112, +0.0048, +0.0067` |
| `rotation_curve` | `-0.0001, -0.0003, -0.0006, -0.0009` |
| `one_d_approximation` | `+0.0028, +0.0014, +0.0007, +0.0005` |
| `mixed_populations` | `-0.0134, -0.0096, +0.0043, +0.0068` |
| `scale_lengths` | `+0.0091, +0.0065, +0.0038, +0.0027` |

A small acceleration difference near the plane produces a much larger density shift. For example, `selection` shifts acceleration by `-0.0899` km/s/Myr at 200 pc (`+0.0081` M⊙/pc³) and `-0.0609` km/s/Myr at 1,200 pc (`+0.0009` M⊙/pc³).

### Pairwise overlap interactions

Pairwise Shapley interaction indices in dedicated overlap scenarios (acceleration, km/s/Myr):

* `tilt × scale_lengths` (`overlap_tilt_scales`): `[0.0060, 0.0121, 0.0244, 0.0371]`
* `mixed_populations × selection` (`overlap_mix_selection_density`): `[0.0409, 0.0525, 0.0924, 0.1278]`
* `mixed_populations × density_law` (`overlap_mix_selection_density`): `[0.3560, 0.3965, -0.0969, -1.0104]`

One-at-a-time solo values miss interactions completely. In `full_eight_causes`, `mixed_populations` and `density_law` each have zero solo effect, yet at 1,200 pc their Shapley contributions are `-0.4499` and `-0.4456` km/s/Myr because they interact strongly with each other and with disequilibrium. The solo effects cancel exactly. A fitted exponential biases both isothermal populations equally, and the full Jeans equation has no error for a steady mixture.

## Monte Carlo parameter and overlap uncertainty

Across 200 draws on `full_eight_causes`, overlap-aware 95% intervals are far wider than parameter-only 95% intervals for strongly interacting causes. At 800 pc (acceleration, km/s/Myr):

| Cause | Mean $\phi_i$ | Parameter 95% interval | Overlap-aware 95% interval | Extra width |
|---|---|---|---|---|
| `disequilibrium` | `+0.1013` | `[+0.0927, +0.1272]` | `[-0.2850, +0.3954]` | `+0.6459` |
| `tilt` | `-0.0713` | `[-0.1052, -0.0444]` | `[-0.1154, -0.0356]` | `+0.0190` |
| `selection` | `-0.0734` | `[-0.1169, -0.0323]` | `[-0.1628, -0.0196]` | `+0.0585` |
| `density_law` | `-0.2101` | `[-0.2269, -0.1825]` | `[-0.5263, +0.0145]` | `+0.4964` |
| `rotation_curve` | `+0.0246` | `[+0.0083, +0.0422]` | `[+0.0055, +0.0438]` | `+0.0044` |
| `one_d_approximation` | `-0.0317` | `[-0.0464, -0.0177]` | `[-0.0464, -0.0177]` | `0.0000` |
| `mixed_populations` | `-0.1870` | `[-0.2224, -0.1325]` | `[-0.5665, +0.0849]` | `+0.5615` |
| `scale_lengths` | `-0.1649` | `[-0.2304, -0.0922]` | `[-0.2561, -0.0817]` | `+0.0362` |

* The correlation across draws between the `tilt` and `scale_lengths` contributions grows with height: `[-0.1038, -0.1420, -0.2359, -0.3150]`.
* The true withheld disequilibrium residual `[-0.0267, +0.1118, -0.2790, +0.2461]` lies inside the Monte Carlo 95% interval at every height: `[-0.0342, -0.0145]`, `[+0.0774, +0.1361]`, `[-0.2850, -0.2259]`, and `[+0.1949, +0.3372]`. The draws are centred on the true parameters, so this checks the propagation. The next section tests wrong central values.

## Coverage with wrong central values

Here the assumed central values are themselves drawn away from the truth, on `full_eight_causes`. The [method page](../methods/cause-budget.md#criterion-7-wrong-central-values) defines the offsets, the two forms of the residual and the threshold. Each row uses 400 sets of central values, with 200 draws for each. Coverage is the share of sets whose 95% interval contains the true disequilibrium residual, which is `[-0.0267, +0.1118, -0.2790, +0.2461]` km/s/Myr.

| Offset size (× uncertainty) | Residual | 200 pc | 400 pc | 800 pc | 1,200 pc | Mean interval width (km/s/Myr) |
|---|---|---|---|---|---|---|
| 1 | Ablation | 92.2% | 92.5% | 88.8% | 93.8% | 0.020, 0.055, 0.073, 0.134 |
| 1 | Observed minus modelled | 93.8% | 93.8% | 96.2% | 93.2% | 0.217, 0.231, 0.184, 0.268 |
| 2 | Ablation | 63.0% | 63.7% | 65.3% | 78.0% | 0.021, 0.052, 0.114, 0.135 |
| 2 | Observed minus modelled | 66.5% | 66.8% | 69.0% | 69.2% | 0.225, 0.241, 0.185, 0.371 |

The binomial standard error is 1.0 to 1.6 percentage points for offsets of 1 times the uncertainty, and 2.1 to 2.4 for offsets of 2 times.

* **Criterion 7 failed.** The ablation residual at 800 pc has 88.75% coverage, below the 90% threshold. This is within one standard error of the threshold, but well below 95%. The other seven values are 92.2% to 96.2%.
* **The failure is one-sided.** In all 45 missed repeats at 800 pc, the truth lies below the interval. A scan made after seeing this result varied one parameter at a time. The ablation residual depends on only three of the 13 parameters, namely the selection gradient and the two mixing fractions. At 800 pc it has a turning point at a cold mixing fraction near 0.17, close to the true value of 0.15. A wrong cold fraction can then move the residual well above the truth but hardly below it, so percentile intervals tend to miss on one side.
* **Observed minus modelled passes at every height.** This is the form that an application to published values can compute. Its intervals are 2 to 11 times wider, because it feels every wrong parameter. At 200 pc the mean width is 0.217 km/s/Myr, about eight times the size of the true residual, so the interval says little about disequilibrium there.
* **Understated uncertainties break the coverage.** If the central values are wrong by 2 times the stated uncertainty, coverage falls to between 63% and 78%. A linear model gives about 67%.

A 95% interval on the ablation residual should therefore not be read as having 95% coverage where the residual has a turning point. Coverage for published disagreements also depends on the published uncertainties being the right size.

## Finite-star calibration

Over 40 realisations with 100,000 stars per population and a ±150 pc window (`jeans_from_stars`, two-sided average), with correlated radial velocities and empirical tilt estimation (`remove_flow`, `window_mean`, `tilt_term`), `baseline` and all three causes (`disequilibrium`, `tilt`, `selection`) pass Criterion 5 against window-averaged truth (using `window_average` for kicked snapshots). The largest $|z|$ values of the mean bias are `0.41` (`baseline`), `1.31` (`disequilibrium`), `1.29` (`tilt`) and `2.00` (`selection`), all below `3.5`. All 95% intervals use each single realisation's own first-order influence-function standard error, and the minimum empirical coverage across all terms and heights is `0.875`.

| Term | Height (pc) | Truth (km/s/Myr) | Mean bias | Inter-realisation SD | Mean single-sample SE | 95% coverage |
|---|---|---|---|---|---|---|
| `baseline` | 200, 400, 800, 1200 | `+0.0294, +0.0168, +0.0071, +0.0072` | `-0.0021, +0.0006, -0.0127, -0.0244` | `0.1567, 0.1996, 0.2407, 0.3760` | `0.1642, 0.1838, 0.2524, 0.4114` | `0.950, 0.925, 0.975, 0.975` |
| `disequilibrium` | 200, 400, 800, 1200 | `+0.0099, -0.0445, +0.3096, +0.0987` | `-0.0240, +0.0494, +0.0029, -0.1020` | `0.2870, 0.3145, 0.4450, 0.4937` | `0.2565, 0.2859, 0.3827, 0.5954` | `0.900, 0.925, 0.900, 0.950` |
| `tilt` | 200, 400, 800, 1200 | `-0.0290, -0.0587, -0.1174, -0.1795` | `+0.0008, -0.0010, +0.0023, +0.0019` | `0.0065, 0.0088, 0.0112, 0.0147` | `0.0069, 0.0076, 0.0100, 0.0148` | `0.975, 0.925, 0.875, 0.975` |
| `selection` | 200, 400, 800, 1200 | `-0.1011, -0.1022, -0.1010, -0.1022` | `+0.0184, -0.0204, +0.0332, -0.0530` | `0.0980, 0.0886, 0.1456, 0.1679` | `0.1000, 0.1084, 0.1326, 0.1726` | `0.925, 0.975, 0.925, 0.925` |

The ratio of the mean single-sample standard error to the empirical inter-realisation standard deviation lies between `0.86` and `1.22` across all four terms and all four heights. Because the radial scale lengths are held fixed at their true values inside the finite-star mock, the tilt error covers sampling noise in $\langle v_R v_z\rangle$ only, not scale-length uncertainty.

## Multi-height template collinearity

With four heights (200, 400, 800, 1,200 pc) and $\sigma_{\text{obs}} = 0.005$ km/s/Myr:

* **Separable case** (`one_d_approximation`, `selection`, `rotation_curve`): true amplitudes `[-0.03, 0.04, -0.02]` are recovered as `[-0.0299, 0.0397, -0.0198]`, with prior shrinkage of `0.995` to `1.000` and $\chi^2 = 7.09\times 10^{-5}$.
* **Collinear case** (`tilt`, `rotation_curve`): true amplitudes `[0.08, -0.05]` yield marginal posteriors `0.026 ± 0.322` and `0.004 ± 0.320` with correlation `-0.99997` (prior shrinkage `0.586` and `0.589`). Their combined sum is `0.0298 ± 0.0029` (against true sum `0.03`), a tightening ratio of `111.57×`. Height profiles alone cannot separate nearly linear causes; only their sum is well constrained.

## What this does not show

* These tests verify the method on synthetic mocks only. They say nothing about which causes explain the disagreements in Cheng et al. (2024), Sivertsson et al. (2018), or Li and Widrow (2021).
* The smooth model combines 1D disequilibrium with analytic 3D terms rather than evolving a full 3D disc.
* The coverage test draws Gaussian, independent offsets on one smooth scenario with one kick. It has no sampling noise, and the forward model has the right form. Errors in published values may be correlated, or may come from a wrong model. Coverage could then be lower.
* The finite-star mock omits Gaia parallax errors, dust extinction, proper-motion errors, and magnitude-limited selection.
* The collinearity test illustrates a known degeneracy between two linear-like height profiles; real published datasets have correlated height bins and additional uncertain nuisance parameters.
