# Stage 1 calibration framework and 1D design

This page defines the calibration metrics, the baseline-population selection rule and the run-level training and held-out 1D catalogue for [Stage 1](../study/stages.md). The code lives in `src/dualgrav/calibration.py`, the training runner in `scripts/stage1_training_design.py` and the locked held-out runner in `scripts/stage1_held_out.py`.

**Held-out runs have not been executed.** They stay locked until human sign-off on [#89](https://github.com/Joe-Heffer/dualgrav/issues/89), [#94](https://github.com/Joe-Heffer/dualgrav/issues/94) and [#122](https://github.com/Joe-Heffer/dualgrav/issues/122), committed edits to `docs/study/`, and a Zenodo `v0.2.0` release. `scripts/stage1_held_out.py` refuses to start unless the tag `v0.2.0` is in the history of `HEAD`, `src/`, `scripts/`, `docs/study/` and `uv.lock` are unchanged since it, and the working tree is clean. The script cannot check that the release is on Zenodo.

## Disclosure of what has been seen

As required by the project rules, the proposals below were drafted **after** seeing:

* Early checks in [Early checks](../results/early-checks.md)
* Toy-model reproductions in [Toy models](../results/toy-models.md)
* Estimator checks and the velocity test table in [Estimator checks](../results/estimator-checks.md)
* The **training-only** 1D catalogue results reported on this page

No held-out simulation run, and no survey data outside the 60°–120° development slice, has been viewed.

A later revision changed the design after its first training results had been seen:

* **What had been seen:** 48 training runs, with no record at a breathing gradient of 5 to 8 km/s/kpc, 3 hot-population errors above 10%, and a model 9 choice of 16 km/s
* **Stronger kicks were added** to both splits because of that gap
* **The decision rules below** (case minimum, primary pair, gradient limit) were written into the code before the first run that scored against model 9. They were not written blind to the earlier tables
* **The model 9 choice moved from 16 to 19 km/s** after the first run with the stronger kicks, because the selection rule was applied again to the new training set. The scores at 16 km/s had been seen. With 16 km/s, the 16 and 21 pair passed the detection rule. With 19 km/s it fails
* **The primary pair changed from 12 and 25 to 16 and 21 km/s** after the training scores of all three pairs against model 9 had been seen. The reasons are [below](#why-16-and-21-kms)

A third revision locked the remaining rules:

* **The $3\sigma_\text{noise}$ floor, the model 8 margin and the use of 1D as a benchmark only** were fixed after the training tables on this page had been seen. These include the 53.2% steady false-alarm rate at 2,500 stars and the small [model 8 table](#model-8-velocity-test-benchmark-400-pc-fixed-potential)
* **The details of the [comparison with model 8](#comparison-with-model-8)** were written before its first run. The margin was not changed afterwards
* **The noise in the [windowed difference](#noise-in-the-difference)** was found by that run. The rule had been a flat 5% from 35,000 stars upwards, and assumed 2.1% noise. The three-standard-error floor was then applied at every sample size. The scores at 5% had been seen, and the scores with the floor had not. The floor makes the detection rule harder to pass
* **The error reduction with noise** was calculated after that. The project owner then decided on 28 December 2026 to keep judging this rule without noise. The training results with and without noise had been seen: 27.6% without, and an error 44% larger with it. The figure with noise is always reported beside the result

## 1D run catalogue (`#94`)

`build_stage1_1d_design()` defines **132** deterministic run specifications (**66 train**, **66 held-out**), separated at the run level (never splitting snapshots of the same run across sets) with disjoint non-zero disturbance parameters (the steady runs are identical in both) and disjoint seed ranges (`train`: 1000–1999; `held_out`: 2000–2999).

Every run evaluates three population pairs `(12, 25)`, `(16, 21)` and `(19, 37)` km/s at signed heights `±400` and `±800` pc (averaged antisymmetrically over north and south for Model 9 comparisons).

| Model | Disturbance | Train parameters | Held-out parameters | Duration (Myr) |
|---|---|---|---|---|
| Fixed `DiscHaloPotential` | Steady | amplitude `0` | amplitude `0` | 1,500 |
| Fixed | Uniform kick | `2.0, 4.0` km/s | `1.5, 3.5, 5.0` km/s | 1,500 |
| Fixed | Breathing kick | `1.5, 3.0, 5.0, 6.0, 8.0, 10.0` km/s | `1.0, 2.5, 4.0, 7.0, 9.0` km/s | 1,500 |
| Fixed | Mixed kick | `2.0, 4.0, 6.0, 8.0, 10.0` km/s | `1.5, 3.0, 5.0, 7.0, 9.0` km/s | 1,500 |
| Fixed | Spiral forcing (`0.10 × F_disc`) | periods `150, 300, 600` Myr | periods `100, 200, 450` Myr | 1,500 |
| Self-gravity | Steady | amplitude `0` | amplitude `0` | 1,500 |
| Self-gravity | Uniform / breathing / mixed | `2.0` km/s | `3.0` km/s | 1,500 |
| Self-gravity | Spiral forcing (`0.10 × F_disc`) | period `300` Myr | period `200` Myr | 600 |

Each pair repeats the same physical runs, so one split holds far fewer separate disturbances than specifications. The held-out split has 20 disturbed ones: in the fixed potential, 13 kicks and 3 forcing periods, and with self-gravity, 3 kicks and 1 forcing period.

Steady and single-kick runs with self-gravity go to 1,500 Myr [under conditions](#running-self-gravity-to-1500-myr). Those with a spiral force stop at 600 Myr.

The training script uses coarse settings. The held-out script uses `HELD_OUT_SETTINGS`: the default grid in the fixed potential, and the [candidate settings](convergence.md#a-candidate-for-600-to-1500-myr) with self-gravity (`dt` = 0.25 Myr, `dz` = 1 pc, `n_v` = 9,601, a 2.5 pc table and 1,600,000 particles). These follow [Numerical convergence](convergence.md), for the Jeans estimators. The convergence runs used kicks of 5 km/s and did not include forcing, so the 6 to 10 km/s kicks and forced self-gravity runs have not been checked.

### Running self-gravity to 1,500 Myr

**The project owner decided on 28 December 2026 to run self-gravity to 1,500 Myr, on the four conditions below.** This is an exception to the plan that held-out runs use settings that meet the [limit on numerical error](convergence.md#the-limit). The limit stays at 0.002 km/s/Myr, and the settings are reported as missing it.

**Why.** The [study design](../study/stages.md) follows the populations for 1.5 Gyr, the likely age of the disturbance. Stopping at 600 Myr would leave out older disturbances in the model with self-gravity. Fixed-potential runs cannot stand in for them, because self-gravity [changes the result](../results/toy-models.md). At 800 pc the miss is about 0.14% of the pull, against the 10% error that the Stage 1 decision looks for. It is about 5% of the cold population’s error at that time.

**What had been seen.** The convergence results of the [candidate settings](convergence.md#a-candidate-for-600-to-1500-myr) for the uniform and breathing kicks. The largest change was 0.0026 km/s/Myr, for the breathing kick at 800 pc from 1,200 to 1,500 Myr. Every earlier window passed. The result for the mixed kick had not been seen when these conditions were written. No held-out run has been made.

**Conditions:**

1. **Mixed kick.** The runs are extended only if its largest change is below 0.005 km/s/Myr. If it is not, they stop at the end of the last window in which every kick meets the 0.002 limit. The value of 0.005 was a judgement, and not derived from a target
2. **Written first.** This exception is recorded before any held-out run
3. **Reported apart.** Results from 1,200 to 1,500 Myr are shown separately. The Stage 1 decision is worked out with and without them, and any change in the outcome is reported
4. **Spiral forcing.** Its accuracy after 600 Myr has not been measured, because the check covered single kicks only. Those runs stay at 600 Myr until it is

**Outcome for condition 1.** The mixed kick was compared after this was written. Its largest change is 0.0013 km/s/Myr, so the condition is met. The largest change over all three kicks stays at 0.0026.

**What the check did not cover.** It used kicks of 5 km/s and the 12 and 25 km/s populations. The self-gravity runs here use kicks of 2 and 3 km/s. The other populations have not been checked to 1,500 Myr.

**The study design.** Shortly after this decision, a revision of the study design said that self-gravity runs stop at 600 Myr. The project owner then approved changing that line to match the decision, after the result for the mixed kick was known.

**The alternative** was to stop at 1,200 Myr, where the uniform and breathing kicks meet the limit. It was not chosen, because it falls short of the study design.

## Training-only results

Across the 66 training runs (times `t ≥ 100` Myr, two-sided averages at 400 and 800 pc), with the coarse settings:

* Records: **6,648 disturbed**, **600 steady**
* Largest steady-state `jeans_central` population difference: **2.59%**, with self-gravity. It is 0.86% up to 600 Myr, 1.64% from 600 to 1,200 Myr, and 2.59% after that. The coarse settings of these runs, such as `n_particles = 25,000`, are the likely cause. **Late self-gravity results at these settings are only a trial**
* Area under the receiver operating characteristic curve (ROC AUC) for `|e| > 10%`: **0.982** (cold), **0.859** (hot)

These results replace those of a version whose self-gravity runs all stopped at 600 Myr, with snapshots every 40 Myr. They are now every 50 Myr, which divides both durations. The earlier results had been seen. No decision rule was changed at that point

### Against model 9

This is what the decision rules score. Model 9 is the 19 km/s population averaged over the two sides. The error reduction is fitted and scored on the same training runs.

| Pair (km/s) | Error reduction | With noise | Cases with `|e| > 10%` | Median threshold | Detection | Disturbed false alarms | Verdict on detection |
|---|---|---|---|---|---|---|---|
| 12 and 25 | 21.7% | 11.2% | 33 of 2,210 | 14.6% | 63.6% | 4.0% | fail |
| 16 and 21 (primary) | 27.6% | −44.4% | 37 of 2,216 | 11.9% | 29.7% | 0.1% | fail |
| 19 and 37 | 69.4% | −264% | 37 of 2,216 | 30.0% | 5.4% | 0.0% | fail |

* **The error reduction that is judged has no noise.** With the noise of 35,000 stars, the correction makes the error of the primary pair larger. The factor is fitted without noise, and a smaller one would do less harm. A pass on this rule shows that the difference carries information about the error, and not that 35,000 stars can use it
* **At a flat 5%,** which was the rule until the noise was measured, detection was 78.8%, 67.6% and 100%, with disturbed false alarms of 15.5%, 2.4% and 2.5%. The third pair passed
* The primary pair passes the error-reduction rule by 7.6 percentage points and fails the detection rule. Either rule is enough to continue
* The 19 and 37 pair contains the model 9 population itself, so its difference is tied to the error by construction. Do not treat its scores as evidence that it is the better test
* Every breathing bin of the primary pair is inconclusive, with 5 to 16 high-error cases
* An earlier version of the held-out settings, with self-gravity to 600 Myr, gave error reductions of 21.0%, 26.8% and 67.2% on the training runs. The verdicts over all gradients matched the coarse runs, at a flat 5% and with the present threshold. This has not been repeated with the present settings, which take hours

### With and without late self-gravity

Condition 3 [below](#running-self-gravity-to-1500-myr) asks for the rules to be applied without the self-gravity records from 1,200 Myr. The factor is fitted again.

| Pair (km/s) | Error reduction | With noise | Cases with `|e| > 10%` | Detection | Disturbed false alarms | Verdict on detection |
|---|---|---|---|---|---|---|
| 12 and 25 | 21.8% | 11.4% | 33 of 2,168 | 63.6% | 4.1% | fail |
| 16 and 21 (primary) | 27.7% | −43.4% | 37 of 2,174 | 29.7% | 0.1% | fail |
| 19 and 37 | 69.7% | −261% | 37 of 2,174 | 5.4% | 0.0% | fail |

**No verdict changes.** None of the late records has an error above 10%. These are training runs at coarse settings, so the check must be repeated on the held-out runs. The held-out script does this.

*Training results on this page: `scripts/stage1_training_design.py` at commit `d3df0c9`.*

### Case counts per breathing-gradient bin (`#94`)

Gradients $|\partial u / \partial z|$ are fitted linearly across $|z| \le 800$ pc on the colder population. These counts are for the cold and hot populations of all pairs.

| Gradient bin (km/s/kpc) | Total records | Cold `|e| > 10%` | Hot `|e| > 10%` | 95% Wilson width (at 80% det., cold) |
|---|---|---|---|---|
| 0 to 1 | 6,108 | 145 | 5 | 0.129 |
| 1 to 2 | 388 | 83 | 15 | 0.172 |
| 2 to 5 | 132 | 57 | 11 | 0.202 |
| 5 to 8 | 14 | 12 | 4 | 0.401 |
| > 8 | 6 | 5 | 3 | 0.588 |

The stronger kicks did not fill the 5 to 8 bin. A kick leaves that gradient only briefly, and records at `t < 100` Myr are not used. Kicks alone are unlikely to fill it.

### Detection rate and false-positive rates (`#89`, `#122`)

Cold and hot populations, disturbed training records (`n = 6,648`, `n_high = 302` cold, `38` hot):

| Threshold $T$ | Cold det. rate (`|e| > 10%`) | Disturbed-but-accurate FPR (cold) | Hot det. rate (`|e| > 10%`) | Disturbed-but-accurate FPR (hot) |
|---|---|---|---|---|
| 2% | 97.0% | 15.9% | 76.3% | 19.2% |
| 3% | 96.4% | 9.4% | 73.7% | 13.0% |
| 5% | 94.0% | 4.0% | 63.2% | 7.8% |
| 8% | 84.1% | 0.9% | 50.0% | 4.4% |
| 10% | 68.9% | 0.3% | 36.8% | 3.2% |

Analytical steady-state false-positive rates (folded-normal exceedance with benchmark Jeans difference standard error `0.04 √(10,000 / N)`):

| Stars $N$ | $T = 2\%$ | $T = 3\%$ | $T = 5\%$ | $T = 10\%$ |
|---|---|---|---|---|
| $\infty$ (noiseless) | 0.0% | 0.0% | 0.0% | 0.0% |
| 350,000 | 0.3% | 0.0% | 0.0% | 0.0% |
| 35,000 | 35.0% | 16.1% | 1.9% | 0.0% |
| 2,500 | 80.3% | 70.8% | 53.2% | 21.1% |

At `N = 2,500` (small real-data bins), a fixed 5% threshold produces a 53.2% steady-state FPR. The threshold is therefore raised to three standard errors wherever that is above 5%, as `flag_threshold()` does. The noise in the [windowed difference](#noise-in-the-difference) is larger than this formula gives, and the rule uses the windowed value.

### Conditional upper envelope (`#122`)

When populations agree within $X\%$, the true error on disturbed training records satisfies:

| Cap $X$ | Cases below | Cold $Y_{90}$ | Cold $Y_{95}$ | Cold $Y_{\max}$ | Hot $Y_{90}$ | Hot $Y_{95}$ | Hot $Y_{\max}$ |
|---|---|---|---|---|---|---|---|
| 2% | 5,347 (80.4%) | 1.8% | 2.3% | 28.0% | 0.9% | 1.3% | 28.7% |
| 5% | 6,110 (91.9%) | 3.0% | 4.1% | 28.0% | 1.1% | 1.7% | 28.7% |
| 10% | 6,424 (96.6%) | 4.0% | 6.3% | 37.1% | 1.2% | 2.0% | 28.7% |
| 15% | 6,527 (98.2%) | 4.4% | 7.2% | 37.1% | 1.3% | 2.2% | 28.7% |

Agreement within 2% keeps 95% of hot errors below 1.3%, yet the worst missed error reaches **28.7%**. This table is for the cold and hot populations. It covers all pairs.

For the primary pair and the cases of the decision rules, `envelope_scores` gives the error in model 9:

| Disturbance | $Y_{90}$, $X$ = 2% | $Y_{95}$, $X$ = 2% | $Y_{\max}$, $X$ = 2% | $Y_{90}$, $X$ = 5% | $Y_{95}$, $X$ = 5% | $Y_{\max}$, $X$ = 5% |
|---|---|---|---|---|---|---|
| All | 1.6% | 2.2% | 29.9% | 2.2% | 3.2% | 29.9% |
| Uniform | 0.7% | 1.2% | 4.0% | 0.8% | 1.4% | 4.0% |
| Breathing | 1.9% | 2.3% | 29.9% | 2.6% | 3.6% | 29.9% |
| Mixed | 1.4% | 2.1% | 11.3% | 2.2% | 3.7% | 11.3% |
| Forcing | 1.4% | 2.5% | 6.4% | 1.4% | 2.5% | 6.4% |

The percentiles depend on the mix of kicks and times in the catalogue. The output also holds $X$ = 10% and 15%, the cold and hot populations, and the other pairs. The differences here have no noise.

### Model 8 velocity-test benchmark (400 pc fixed potential)

Representative Model 8 (`expected_velocity_test`) signal magnitudes and sampling standard errors (SE), expressed as fractions of the true 400 pc pull:

| Kick | $t$ (Myr) | $\sigma$ (km/s) | `|signal|` | Jeans `|err|` | SE (`350k`) | SE (`35k`) | SE (`2.5k`) |
|---|---|---|---|---|---|---|---|
| Steady | 140–360 | 12 | 0.02%–0.07% | 1.4%–1.5% | 0.72% | 2.27% | 8.48% |
| Steady | 140–360 | 25 | 0.05%–0.06% | 0.97%–0.98% | 2.38% | 7.52% | 28.14% |
| Uniform 4 km/s | 140 | 12 | 1.1% | 15.8% | 0.73% | 2.32% | 8.68% |
| Uniform 4 km/s | 220 | 12 | 8.2% | 9.0% | 0.60% | 1.90% | 7.12% |
| Uniform 4 km/s | 360 | 12 | 26.2% | 4.7% | 0.92% | 2.90% | 10.85% |
| Breathing 3 km/s | 220 | 12 | 3.3% | 4.1% | 0.73% | 2.31% | 8.64% |
| Mixed 4 km/s | 220 | 12 | 3.1% | 7.5% | 0.66% | 2.07% | 7.75% |

For the 25 km/s population, Model 8’s sampling error at `N = 35k` is **7.5%**, large enough to mask 3%–5% signals. At `N = 350k` for 12 km/s it drops to **0.7%**. The steady-state Jeans error of about 1.0%–1.5% reflects the coarse five-point Simpson window (`[300, 500]` pc).

### Comparison with model 8

`model8_scores` in `scripts/stage1_training_design.py` compares the population difference with model 8. The held-out script makes the same comparison and saves the signals. The definitions are:

* **Cases.** Those of the detection rule, at both heights. Positives have a model 9 error above 10%. Negatives are the other disturbed cases, so the 5% false-alarm rate here is among disturbed cases, not steady discs
* **Stars.** 35,000 at each height, in total, with half on each side of the plane. The difference and the combined sample take half from each population
* **Signals.** Each uses the 400 pc [window](velocity-test.md#the-statistic). The difference is between the windowed Jeans estimates. The value in an undisturbed disc is subtracted, because cold stars sit lower in the window
* **Noise.** Scores are averaged over Gaussian sampling noise, using the standard error of each signal. No random numbers are drawn. There are no measurement errors
* **Versions of model 8.** The cold population, the hot population and the combined sample. Two populations must beat the best of the three on ROC AUC or on detection rate. The ClearPotential measure is not in the package, so it is not included

On the training runs, with coarse settings:

| Pair (km/s) | Score | Difference | Model 8, cold | Model 8, hot | Model 8, combined |
|---|---|---|---|---|---|
| 12 and 25 | AUC | 0.781 | 0.977 | 0.840 | 0.805 |
| | Detection | 49% | 90% | 57% | 53% |
| 16 and 21 (primary) | AUC | 0.670 | 0.922 | 0.813 | 0.866 |
| | Detection | 29% | 79% | 55% | 64% |
| 19 and 37 | AUC | 0.637 | 0.838 | 0.667 | 0.681 |
| | Detection | 20% | 64% | 25% | 28% |

**The difference does worse than every version of model 8 for all three pairs.** This is in 1D, on training runs with 33 to 37 high-error cases from 6 disturbances. The gate is on held-out 3D runs, so this decides nothing. It is a warning that the difference may not pass that gate.

An earlier version of the held-out settings, with self-gravity to 600 Myr, gave scores within 0.02 of the matching coarse runs, and the same order for every pair. It has not been repeated with the present settings.

The held-out settings use 601 velocities in the window. After a 10 km/s mixed kick in the fixed potential, up to 1,500 Myr, no signal moved by more than 0.0017 km/s/Myr when the velocity step and the time step were both halved from 601 velocities and 0.5 Myr. The [limit](convergence.md#the-limit) is 0.002. Self-gravity and forcing have not been checked for these signals.

### Noise in the difference

The false-alarm table above assumes a standard error of `0.04 √(10,000 / N)`, which is 2.1% at 35,000 stars. In a steady disc in the fixed potential, the windowed difference has more noise with the same total:

| Pair (km/s) | Standard error, 400 pc | Standard error, 800 pc | Steady false alarms at 5%, 400 pc | Steady false alarms at 5%, 800 pc |
|---|---|---|---|---|
| 12 and 25 | 5.0% | 4.4% | 32% | 25% |
| 16 and 21 (primary) | 4.1% | 3.6% | 22% | 17% |
| 19 and 37 | 10.7% | 9.1% | 64% | 58% |

With this noise, a flat 5% threshold would break the 5% cap on steady false alarms. The rule therefore uses three standard errors, which is 11% to 12% for the primary pair. Noise alone then flags 0.3% of steady discs. The threshold only falls to 5% for the primary pair at about 210,000 stars at 400 pc.

## Model 3 and Model 9 population selection rule

`population_error_budget()` combines four fractional error terms in quadrature at 400 pc (`N = 35,000` stars):

* **Disequilibrium RMS** measured from the disturbed training runs: 4.34% (12 km/s), 2.42% (16 km/s), 1.64% (19 km/s), 1.30% (21 km/s), 0.89% (25 km/s), 0.34% (37 km/s).
* **Tilt residual** using `dualgrav.tilt.aligned_cross_term` with $\sigma_R = 2\sigma_z$, $R_\odot = 8{,}200$ pc, $h_\nu = h_C = 2{,}500$ pc, scaled by the uncorrected fraction `tilt_fraction`.
* **Selection error** growing linearly above 15 km/s at `selection_slope_per_10kms` per 10 km/s.
* **Sampling error** `0.02 × (σ / 12) × √(10,000 / N)`.

| `tilt_fraction` | Selection slope (/ 10 km/s) | Chosen $\sigma$ (km/s) | Chosen total RMS | Fixed 25 km/s RMS |
|---|---|---|---|---|
| 0.0 | 0.00 | 21.0 | 2.28% | 2.40% |
| 0.0 | 0.02 | 19.0 | 2.49% | 3.12% |
| 0.0 | 0.05 | 16.0 | 2.86% | 5.55% |
| 0.1 | 0.00 | 21.0 | 2.30% | 2.43% |
| 0.1 | 0.02 | 19.0 | 2.50% | 3.15% |
| 0.3 | 0.00 | 21.0 | 2.44% | 2.70% |
| 0.3 | 0.02 | 19.0 | 2.59% | 3.36% |
| 0.5 | 0.00 | 19.0 | 2.64% | 3.16% |
| 0.5 | 0.05 | 16.0 | 2.98% | 5.92% |

The choice runs from **16 to 21 km/s** with the assumed tilt and selection, and depends on the mix of kicks in the training set. At the nominal values (`tilt_fraction = 0.30`, slope 0.02) it is **19 km/s**. Report the fixed **25 km/s** population alongside it in every comparison.

## The primary pair and the decision rules

The rules are in [Stage 1 decision](../study/stages.md#stage-1-decision). `decision_scores` in `scripts/stage1_training_design.py` applies them.

### Why 16 and 21 km/s

* **Both populations can be measured.** They are the two halves of the low-α red clump stars at 400 pc, split by [α/M] ([measured dispersions](../results/errors-and-selection.md#dispersions-and-a-third-population)). The 12 and 25 km/s pair is a [reference for simulations](../study/data.md#velocity-dispersion), and very cold samples are likely to be young
* **Neither is the model 9 population.** The 19 and 37 km/s pair is closest to the main chemical split, but it contains the 19 km/s population, which ties its difference to the error of model 9 by construction
* **One pair is named before the held-out runs**, so that the best of three cannot be picked afterwards

What counts against it:

* **It was chosen after its training scores were seen.** It was not chosen blind
* **It does not make Stage 1 harder to pass.** It fails the detection rule on training runs, where 12 and 25 also fails. It passes the error-reduction rule by a wider margin than 12 and 25 does (27.6% against 21.7%)
* **It exists near the plane only.** At 800 pc the two halves do not differ in dispersion, but the decision pools 400 and 800 pc. The 800 pc cases therefore rest on a pair that the data do not supply
* **The dispersions depend on the catalogue** ([data page](../study/data.md#velocity-dispersion))

### Choices behind the other rules

The locked Stage 1 thresholds (`#89`, `#122`) combine physical scales from the literature with pre-registered design judgements:

* **Physical scales from the literature.** The 10% error cutoff and 5% flagging threshold are close to the sizes in [Banik, Widrow and Dodelson (2017)](../literature/banik-widrow-dodelson-2017.md). There, a breathing mode biases $K_{1.1}$ by about 10%, and populations typically differ by about 5%, though by more than 10% at 200 Myr. That is one disturbance at one amplitude. It shows that these sizes are relevant, and not that 5% is the best threshold.
* **The envelope.** The conditional upper envelope $(X\%, Y_{90}, Y_{95}, Y_{\max})$ tests the agreement claim in Banik et al. and [Schutz et al. (2018)](https://arxiv.org/abs/1711.03103).
* **H6 in 3D.** H6 is judged on 3D runs because 1D has no radial motion, tilt or 3D phase mixing. The importance of these is discussed by [Haines et al. (2019)](../literature/haines-et-al-2019.md) and [Büdenbender et al. (2015)](../literature/budenbender-et-al-2015.md)
* **Standard statistical conventions.** The 5% steady-state false-alarm cap ($\alpha = 0.05$), the $3\sigma_\text{noise}$ floor, and 95% Wilson score intervals are standard frequentist choices
* **Pre-registered design judgements.** No prior Galactic-dynamics paper sets the 80% detection target, the 10% disturbed-but-accurate false-alarm cap, or the Model 8 margin (+0.05 ROC AUC or +10 percentage points in detection rate at 5% FPR). They are fixed in advance so the go/no-go gate is objective. The earlier plan had one false-alarm limit of 5%; the 10% limit on disturbed cases is looser
* **The minimum case count.** At 30 cases and 80% detection, the 95% Wilson interval is 0.63 to 0.90, so a pass does not show that the rate is above 80%. Snapshots of one run are not independent, so the interval is too narrow. The 5-disturbance rule limits this, and is a judgement
* **Close to the minimum.** The primary pair has 37 training cases above 10%, so the held-out test may be inconclusive
* **Model 3 and 9.** Use `population_error_budget` at `tilt_fraction = 0.30` and a selection slope of 0.02 per 10 km/s, and redo it with measured values in Stage 3

### Changing a choice

Before the `v0.2.0` release, edit the constant in `src/dualgrav/calibration.py` and the study page, rerun the training script, and say here what had been seen. The pair is `PRIMARY_PAIR_KMS`. All three pairs are scored in every run, so the others are reported whichever is primary.

The release fixes `src/`, `scripts/`, `docs/study/` and `uv.lock`. Do not change a threshold or the primary pair after a held-out result has been seen. A different analysis run afterwards must be reported as exploratory.

### Steps to unlock

1. Run the training script and keep its JSON, which holds the fitted factors. It is not tracked by git, so record the factors in the release notes
2. Enable Zenodo and publish the `v0.2.0` release
3. Run `uv run python scripts/stage1_held_out.py` once

Real-data work runs in parallel and will change the frozen paths. Do the held-out run straight after the release, before merging any of that work, or run it from a checkout of the `v0.2.0` tag.

## What this does not show

* These numbers come from **training-only 1D simulations** without radial motion, spiral-arm horizontal forces, dust extinction or parallax errors.
* The self-gravity training runs use `n_particles = 25,000` (giving a steady-state difference of up to 2.59%). Those with a spiral force stop at 600 Myr.
* The held-out script has been run on the training split only, by calling its functions. Its own path through the held-out specifications has not been run.
* The first Model 8 table uses only four fixed-potential kicks on a coarse five-point window. The [comparison](#comparison-with-model-8) uses every run and a finer window, but leaves out the ClearPotential measure.
* The Model 3/9 selection rule uses illustrative linear selection and constant-fraction tilt models rather than Gaia-measured systematics.
