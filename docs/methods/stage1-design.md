# Stage 1 calibration framework and 1D design

This page defines the calibration metrics, the baseline-population selection rule and the run-level training and held-out 1D catalogue for [Stage 1](../study/stages.md). The code lives in `src/dualgrav/calibration.py`, the training runner in `scripts/stage1_training_design.py` and the locked held-out runner in `scripts/stage1_held_out.py`.

**Held-out runs have not been executed.** `scripts/stage1_held_out.py` refuses to start unless the tag `v0.2.0` is in the history of `HEAD`, `src/`, `scripts/`, `docs/study/` and `uv.lock` are unchanged since it, and the working tree is clean. The script cannot check that the release is on Zenodo.

## What is settled, and what is left

**Settled:**

| Choice | Value | Reasons |
|---|---|---|
| Runs | 66 training and 87 held-out | [Catalogue choices](#catalogue-choices-and-rejected-alternatives-94) |
| Length with self-gravity | 1,500 Myr, or 600 Myr with a spiral force | [Conditions](#running-self-gravity-to-1500-myr) |
| Primary pair | 16 and 21 km/s | [Why this pair](#why-16-and-21-kms) |
| Models 3 and 9 | 19 km/s at 400 pc and 21 km/s at 800 pc, with 25 km/s reported beside them | [Selection rule](#model-3-and-model-9-population-selection-rule) |
| Thresholds | In the [Stage 1 decision](../study/stages.md#stage-1-decision) | [Choices behind them](#choices-behind-the-other-rules) |

**Left to do before the `v0.2.0` release.** The release freezes the scripts, and the held-out runs are made once.

* **Finish the human checks** in [#168](https://github.com/Joe-Heffer/dualgrav/issues/168)

Then follow the [steps to unlock](#steps-to-unlock). Work on [real data](../study/stages.md#stage-3-gaia-dr3) does not wait for this, but it stays inside the development slice.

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
* **Four strong kicks were added to the held-out split** after the training scores had been seen. The reasons are [below](#extra-held-out-kicks)

A third revision fixed the remaining rules:

* **The three-standard-error limit for small samples, the model 8 margin and the use of 1D as a benchmark only** were fixed after the training tables on this page had been seen. These include the 53.2% steady false-alarm rate at 2,500 stars and the small [model 8 table](#model-8-velocity-test-benchmark-400-pc-fixed-potential)
* **The details of the [comparison with model 8](#comparison-with-model-8)** were written before its first run. The margin was not changed afterwards
* **The noise in the [windowed difference](#noise-in-the-difference)** was found by that run. The rule had been a flat 5% from 35,000 stars upwards, and assumed 2.1% noise. The three-standard-error floor was then applied at every sample size. The scores at 5% had been seen, and the scores with the floor had not. The floor makes the detection rule harder to pass
* **The error reduction with noise** was calculated after that. The project owner then decided on 28 December 2026 to keep judging this rule without noise. The training results with and without noise had been seen: 27.6% without, and an error 44% larger with it. The figure with noise is always reported beside the result

* **The [other reports](#other-reports-beside-the-decision)** were added after every training result on this page at the time had been seen. They changed no rule

A fourth revision, on 28 December 2026, moved the error-reduction rule to a window:

* **What changed.** The rule had scored the difference and the error at a single height. It now scores both in the ±200 pc window. The project owner decided this, because real stars must be counted in a window. The 20% limit and the detection rule did not change
* **What had been seen.** The training score at a single height, 27.6% for the primary pair, which passed. A quick check of fixed-potential training kicks up to 600 Myr had given 6% in this window, 17% in one of ±100 pc, and 60% for the 19 and 37 pair in this window. So the change was known to turn a likely pass into a likely fail
* **What was not chosen.** The narrower window scored better without noise and was not adopted. It has nearly three times the noise
* **The [agreement table for windows](#when-windowed-estimates-agree)** was added at the same time. It is a report, not a rule

A fifth revision, on 28 December 2026, chose models 3 and 9 at each height:

* **What changed.** Model 9 had been the 19 km/s population at both heights. It is now 19 km/s at 400 pc and 21 km/s at 800 pc, and so is model 3. The project owner approved this. It follows the [selection rule](#model-3-and-model-9-population-selection-rule), with the assumptions approved before it was applied at 800 pc
* **What had been seen.** Every training score on this page with 19 km/s. A quick check of fixed-potential training kicks up to 600 Myr had shown that both scores of the primary pair would fall, and that fewer than 30 cases would be above 10%
* **What it did to the verdicts.** Detection for all three pairs went from fail to inconclusive in training. Error reduction still fails for the primary pair
* **Three more breathing kicks were then added to the held-out split,** because the choice at 800 pc left too few cases above 10%. The details are [below](#extra-held-out-kicks)

A sixth revision, on 28 December 2026, repeated the training runs at the held-out settings ([#199](https://github.com/Joe-Heffer/dualgrav/issues/199)):

* **What changed.** The correction factors for the held-out runs now come from training runs at the same settings. The held-out script refuses factors from any other settings. The training results on this page were replaced. No rule, threshold, pair or run changed
* **What had been seen.** Every coarse training result on this page, and [one self-gravity run](https://github.com/Joe-Heffer/dualgrav/issues/168#issuecomment-8163117547) at both settings. The comparison was planned in the issue before the full set was run
* **What it did.** No verdict of the decision rules changed. One report beside the decision did. The choices for models 3 and 9 are the same. The details are [below](#coarse-and-held-out-settings)

## 1D run catalogue (`#94`)

`build_stage1_1d_design()` defines **153** deterministic run specifications (**66 train**, **87 held-out**), separated at the run level (never splitting snapshots of the same run across sets) with disjoint non-zero disturbance parameters (the steady runs are identical in both) and disjoint seed ranges (`train`: 1000–1999; `held_out`: 2000–2999).

Every run evaluates three population pairs `(12, 25)`, `(16, 21)` and `(19, 37)` km/s at signed heights `±400` and `±800` pc (averaged antisymmetrically over north and south for Model 9 comparisons).

| Model | Disturbance | Train parameters | Held-out parameters | Duration (Myr) |
|---|---|---|---|---|
| Fixed `DiscHaloPotential` | Steady | amplitude `0` | amplitude `0` | 1,500 |
| Fixed | Uniform kick | `2.0, 4.0` km/s | `1.5, 3.5, 5.0` km/s | 1,500 |
| Fixed | Breathing kick | `1.5, 3.0, 5.0, 6.0, 8.0, 10.0` km/s | `1.0, 2.5, 4.0, 5.5, 6.5, 7.0, 7.5, 8.5, 9.0, 9.5` km/s | 1,500 |
| Fixed | Mixed kick | `2.0, 4.0, 6.0, 8.0, 10.0` km/s | `1.5, 3.0, 5.0, 7.0, 8.5, 9.0, 9.5` km/s | 1,500 |
| Fixed | Spiral forcing (`0.10 × F_disc`) | periods `150, 300, 600` Myr | periods `100, 200, 450` Myr | 1,500 |
| Self-gravity | Steady | amplitude `0` | amplitude `0` | 1,500 |
| Self-gravity | Uniform / breathing / mixed | `2.0` km/s | `3.0` km/s | 1,500 |
| Self-gravity | Spiral forcing (`0.10 × F_disc`) | period `300` Myr | period `200` Myr | 600 |

Each pair repeats the same physical runs, so one split holds far fewer separate disturbances than specifications. The held-out split has 24 disturbed ones: in the fixed potential, 17 kicks and 3 forcing periods, and with self-gravity, 3 kicks and 1 forcing period.

Steady and single-kick runs with self-gravity go to 1,500 Myr [under conditions](#running-self-gravity-to-1500-myr). Those with a spiral force stop at 600 Myr.

The training script takes `--settings coarse`, for exploring, or `--settings held_out`. The correction factors must come from the second. It uses `HELD_OUT_SETTINGS`, as the held-out script does: the default grid in the fixed potential, and the [candidate settings](convergence.md#a-candidate-for-600-to-1500-myr) with self-gravity (`dt` = 0.25 Myr, `dz` = 1 pc, `n_v` = 9,601, a 2.5 pc table and 1,600,000 particles). These follow [Numerical convergence](convergence.md), for the Jeans estimators. The convergence runs used kicks of 5 km/s and did not include forcing, so the 6 to 10 km/s kicks and forced self-gravity runs have not been checked.

### Catalogue choices and rejected alternatives (`#94`)

The catalogue is fixed at the 153 runs above, and no more are added before the held-out runs. These choices were written down after the training results on this page had been seen. No held-out run has been made.

**Choices kept:**

* **A limit of 8 km/s/kpc on the breathing gradient.** This is a cautious upper bound, and not a measured value. It is the top of the 4 to 8 km/s/kpc that [Banik, Widrow and Dodelson (2017)](https://doi.org/10.1093/mnras/stw2603) quote. The gradients [measured near the Sun](../project/prior-work.md#vertical-motion-by-population) are smaller: 1.0 to 2.3 in Ghosh et al. (2022), and up to about 3.7 in Ding et al. (2021), whose 5 km/s at 1 kpc also suggests about 5
* **Kicks of 6 to 10 km/s.** Without them, only 3 training cases of the primary pair have a model 9 error above 10%, all from one kick. With them there are 37, from 6 kicks. Both counts are for 19 km/s at both heights, as model 9 was then. They are stronger than the 5 km/s kicks used to check convergence
* **Self-gravity to 1,500 Myr,** except with a spiral force. The reasons and conditions are [below](#running-self-gravity-to-1500-myr)

**Alternatives rejected:**

* **Kicks above 10 km/s.** A 5 km/s breathing kick [starts at 10 km/s/kpc](../results/early-checks.md), so a 10 km/s one starts at about 20, far above the limit. In the 12 km/s population it is still above 8 at 180 Myr. Stronger kicks would also move further from the convergence checks, and 10 km/s is already close to the dispersion of that population
* **Times before 100 Myr.** Estimates of the age of the Milky Way’s disturbance [run from about 300 Myr to 1.2 Gyr](../study/data.md#precision-needed). Earlier snapshots would add large errors from a disturbance younger than the evidence suggests
* **A spiral force of 20% of the disc’s pull.** The [review of spiral arms](../literature/spiral-arms.md#should-our-disturbance-choices-change) suggested this as an option, because 10% is about half the Local Arm’s estimated strength. The study design matches the force to observed breathing instead. At 10%, the fixed-potential run with a 150 Myr period already reaches 1.5 to 1.6 km/s/kpc, inside the range of Ghosh et al. The slower ones reach only 0.3 to 0.6, so a stronger slow force is not ruled out. It is left for a later test. The late changes to the catalogue, the [extra held-out kicks](#extra-held-out-kicks), were limited to what the detection rule needs

**What this leaves uncovered:**

* **The primary pair has no training case above 5 km/s/kpc.** The gradient is measured in the colder population of each pair. All 14 cases from 5 to 8 belong to the 12 and 25 km/s pair, and come from 3 kicks. The largest gradient for the primary pair is 3.6. The strongest held-out breathing kick is weaker, at 9.5 km/s against 10, so that bin will probably be empty there too. Stage 1 could then say nothing about the primary pair at 5 to 8 km/s/kpc, not even the largest error
* **The held-out detection test may still be inconclusive.** The [extra kicks](#extra-held-out-kicks) make this less likely. The estimate behind them is rough, because snapshots of one run are not independent
* **No spiral-force run tests detection.** Their largest model 9 error in training is 6.1%, below the 10% that counts
* **Old disturbances with both self-gravity and a spiral force** are not covered after 600 Myr

*The counts by disturbance and the largest values here come from the records of `scripts/stage1_training_design.py`, run at commit `f64afbb`. It gives the same scores as the tables below.*

### Extra held-out kicks

**The project owner decided on 28 December 2026 to add four kicks to the held-out split:** breathing at 5.5 and 8.5 km/s, and mixed at 8.5 and 9.5 km/s, in the fixed potential. This took it from 66 to 78 runs. The training split is unchanged.

**Why.** The detection test needs 30 cases above 10%, from at least 5 disturbances. In training, these came only from breathing kicks of 5 km/s or more and mixed kicks of 8 km/s or more. The split had three kicks that strong: breathing at 7 and 9 km/s, and mixed at 9 km/s. It now has seven.

Cases of the primary pair with a model 9 error above 10%, in training, with 19 km/s at both heights:

| Kick | 5 km/s | 6 km/s | 8 km/s | 10 km/s |
|---|---|---|---|---|
| Breathing | 3 | 7 | 11 | 12 |
| Mixed | not run | 0 | 1 | 3 |

*The counts in this section are from the coarse runs, which is what had been seen. At the held-out settings the 10 km/s breathing kick gives 10 cases in place of 9, with model 9 as it is now. The others do not change.*

Straight lines between these counts suggest about 22 held-out cases from the three earlier kicks, and about 43 from all seven.

**This estimate is now lower.** With model 9 at [21 km/s at 800 pc](#model-3-and-model-9-population-selection-rule), training has 25 such cases, from 5 kicks. Breathing gives 2, 5, 8 and 9, and mixed gives 1 at 10 km/s. The same straight lines suggest about 28 held-out cases, against the 30 that the test needs.

**Three more kicks were added for this reason.** The project owner decided this on 28 December 2026. They are breathing kicks of 6.5, 7.5 and 9.5 km/s in the fixed potential, which take the split from 78 to 87 runs. The same straight lines now suggest about 50 cases, from ten strong kicks. Breathing was chosen because it gives far more such cases than mixed kicks do. The training split is again unchanged.

**What had been seen.** Both times, all the training results on this page. No held-out run had been made. The strengths were chosen to lie between training values, without repeating one, and to stay below 10 km/s.

**What to keep in mind:**

* **The strengths were not chosen blind.** They were chosen to give the detection test enough cases, and not to make it pass. The primary pair fails that test in training
* **They change the mix of disturbances.** Strong kicks, and breathing above all, now have more weight in every score that pools the held-out runs, including the error reduction. The share of cases above 10% does not estimate how common such errors are in the Galaxy
* **Some strengths are close together,** such as 7 and 7.5 km/s, or 8.5, 9 and 9.5. They count as separate disturbances under the rule, but give similar results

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

Across the 66 training runs (times `t ≥ 100` Myr, two-sided averages at 400 and 800 pc), at the held-out settings:

* Records: **8,250 disturbed**, **852 steady**. Snapshots are every 20 Myr
* Largest steady-state `jeans_central` population difference: **0.05%**, with self-gravity after 1,200 Myr
* Area under the receiver operating characteristic curve (ROC AUC) for `|e| > 10%`: **0.985** (cold), **0.886** (hot)

These replace results at coarse settings, which had been seen.

### Coarse and held-out settings

The coarse runs save the forced and self-gravity snapshots every 50 Myr, and the held-out settings save them every 20 Myr. This gives those runs more weight in every pooled score. So the scores were also compared on the 6,630 records that both sets have. Factors are fitted again each time.

For the decision rules and the primary pair:

| Records | Factor | Error reduction | With noise | Cases with `|e| > 10%` | Detection | Verdict on detection |
|---|---|---|---|---|---|---|
| Coarse, all | 0.155 | 1.0% | −6.0% | 25 of 2,216 | 24.0% | inconclusive |
| Coarse, shared | 0.148 | 0.9% | −5.1% | 25 of 2,038 | 24.0% | inconclusive |
| Held-out settings, shared | 0.150 | 1.0% | −5.2% | 26 of 2,038 | 26.9% | inconclusive |
| Held-out settings, all | 0.145 | 0.8% | −6.3% | 26 of 2,750 | 26.9% | inconclusive |

* **No verdict of the decision rules changes,** for any pair, with or without late self-gravity. For the 19 and 37 pair the error reduction falls from 45.7% to 42.6%, because of the extra snapshots. On shared records it goes from 45.7% to 46.1%
* **Windowed values were already accurate at the coarse settings.** On shared records, no windowed difference or error moved by more than 0.43% of the true acceleration
* **Values at a single height were not, at late times.** The largest change is 5.1% of the true acceleration, in the breathing kick with self-gravity after 1,200 Myr. The largest difference there is 1.4%. The fixed potential also has a change of 3.9%, for breathing kicks after 1,200 Myr
* **One report beside the decision changes.** Detection in `average_field` goes from inconclusive to fail for all three pairs. The extra snapshots of the spiral force take the primary pair from 29 cases above 10% to 55, which is more than the 30 needed. On shared records all three stay inconclusive
* **One report is at its limit.** For the 19 and 37 pair in `reference_25kms`, the error reduction on shared records goes from 19.7% to 20.1%, across the 20% limit. On all records it fails at both settings, with 19.8% and 17.7%

**Run time and memory.** The whole set took 54 minutes on 4 cores, for about half of that beside the test suite. The largest worker process used 2.8 GB and the main process 3.9 GB. All processes together reached 12.2 GB at most, which counts shared memory more than once. The held-out set has more runs, so a machine with 16 GB may be too small.

*Both sets of runs: `scripts/stage1_training_design.py` at commit `858c961`. Comparison: `scripts/stage1_settings_comparison.py` at commit `f2fc3ae`.*

### Against model 9

This is what the decision rules score. Model 9 is the 19 km/s population at 400 pc and the 21 km/s one at 800 pc, averaged over the two sides. The error reduction is fitted and scored on the same training runs.

* **Error reduction** uses the difference and the error in the ±200 pc [window](velocity-test.md#the-statistic), as for real stars. The true acceleration is that at the centre. A window has an error even in a steady disc, because the density curves across it. That is measured in the undisturbed run and taken away
* **Detection** uses estimates at a single height, with a threshold set by the noise in the window

| Pair (km/s) | Error reduction | With noise | Cases with `|e| > 10%` | Median threshold | Detection | Disturbed false alarms | Verdict on detection |
|---|---|---|---|---|---|---|---|
| 12 and 25 | 0.0% | 0.0% | 22 of 2,744 | 14.6% | 50.0% | 3.6% | inconclusive |
| 16 and 21 (primary) | 0.8% | −6.3% | 26 of 2,750 | 11.9% | 26.9% | 0.3% | inconclusive |
| 19 and 37 | 42.6% | −367% | 26 of 2,750 | 30.0% | 7.7% | 0.0% | inconclusive |

* **The primary pair passes neither rule.** The error reduction is 0.8%, against 20% needed. Detection is 26.9%, against 80% needed, but with 26 cases above 10% the test is inconclusive. If the held-out runs agree, the project does not move to flows or Stage 4
* **The error reduction that is judged has no noise.** With the noise of 35,000 stars, the correction makes the error of the primary pair larger. The factor is fitted without noise, and a smaller one would do less harm
* **At a flat 5%, and with 19 km/s at both heights,** which were the rules when the noise was measured, detection at coarse settings was 78.8%, 67.6% and 100%, with disturbed false alarms of 15.5%, 2.4% and 2.5%. The third pair passed
* **Two pairs share a population with model 9.** The 19 and 37 pair does at 400 pc, and the primary pair does at 800 pc. This ties the difference to the error by construction, so read those scores with care. For the primary pair it did not help: both scores are lower than with 19 km/s at both heights
* Every breathing bin of the primary pair with any cases is inconclusive, with 4 to 14 high-error cases. The 5 to 8 km/s/kpc bin [has none](#catalogue-choices-and-rejected-alternatives-94)

### With and without late self-gravity

Condition 3 [above](#running-self-gravity-to-1500-myr) asks for the rules to be applied without the self-gravity records from 1,200 Myr. The factor is fitted again.

| Pair (km/s) | Error reduction | With noise | Cases with `|e| > 10%` | Detection | Disturbed false alarms | Verdict on detection |
|---|---|---|---|---|---|---|
| 12 and 25 | 0.0% | 0.0% | 22 of 2,648 | 50.0% | 3.8% | inconclusive |
| 16 and 21 (primary) | 0.8% | −6.1% | 26 of 2,654 | 26.9% | 0.3% | inconclusive |
| 19 and 37 | 42.6% | −357% | 26 of 2,654 | 7.7% | 0.0% | inconclusive |

**No verdict changes.** None of the late records has an error above 10%. These are training runs, so the check must be repeated on the held-out runs. The held-out script does this.

*Training results on this page, unless a line says otherwise: `scripts/stage1_training_design.py --settings held_out` at commit `858c961`. The earlier coarse results were made at commit `161513d`.*

### Other reports beside the decision

The [study design](../study/comparisons.md#measures-of-success) asks for these. None of them can change the verdict. The held-out script makes the same tables, with every factor fitted on training runs.

**By type of disturbance**, for the primary pair with its one factor:

| Disturbance | Cases | RMS error of model 9 | Error reduction | With noise |
|---|---|---|---|---|
| Breathing | 994 | 2.2% | 0.6% | −2.8% |
| Mixed | 852 | 1.0% | 3.7% | −12.1% |
| Uniform | 426 | 0.3% | −1.6% | −127% |
| Spiral force | 478 | 0.9% | −1.7% | −19.5% |

Mixed kicks gain most. With noise, the correction makes the error larger for every type.

**With another error or estimate**, for the primary pair:

| Report | Error reduction | With noise | Cases with `|e| > 10%` | Detection | Verdict on detection |
|---|---|---|---|---|---|
| `decision` | 0.8% | −6.3% | 26 | 26.9% | inconclusive |
| `single_height` | 17.9% | −41.6% | 26 | 26.9% | inconclusive |
| `in_window` | 0.8% | −6.3% | 13 | 30.8% | inconclusive |
| `single_19kms` | 5.6% | −36.1% | 39 | 30.8% | fail |
| `reference_25kms` | 2.6% | −18.1% | 12 | 8.3% | inconclusive |
| `raw_form` | 4.9% | −28.4% | 25 | 24.0% | inconclusive |
| `average_field` | 0.1% | −0.5% | 55 | 12.7% | fail |

* **`single_height`** scores both rules at a single height, as the first three revisions did. It shows that the difference carries information about the error, which the window mostly blurs
* **`in_window`** scores both rules in the window. Fewer errors reach 10% there
* **`single_19kms`** scores the error of the 19 km/s population at both heights, which was model 9 until the fifth revision. At a single height its error reduction was 27.6% at coarse settings
* **`reference_25kms`** scores the error of the 25 km/s population. It is less disturbed than model 9, so there is less to correct
* **`raw_form`** uses $\langle v^2\rangle$ in place of the variance, for the difference and for the error. Its noise is taken to be that of the main form, which has not been checked
* **`average_field`** detects too few of its cases above 10%. It has enough of them for a verdict because of [the extra snapshots](#coarse-and-held-out-settings) of the spiral force. It compares with the field without the spiral’s own force, as [Stage 1](../study/stages.md#stage-1-shared-error) asks. Under self-gravity the disc’s response to the spiral is still included

**Gain over one population.** Each signal corrects model 9 with its own factor. The error and all signals use the [same window](#comparison-with-model-8).

| Pair (km/s) | | Difference | Model 8, cold | Model 8, hot | Model 8, combined |
|---|---|---|---|---|---|
| 12 and 25 | Without noise | 0.0% | 2.4% | 20.9% | 0.0% |
|  | With noise | 0.0% | 2.0% | −52.0% | 0.0% |
| 16 and 21 (primary) | Without noise | 0.8% | 1.5% | 3.5% | 0.0% |
|  | With noise | −6.3% | 0.9% | −1.7% | 0.0% |
| 19 and 37 | Without noise | 42.6% | 0.2% | 49.9% | 28.1% |
|  | With noise | −367% | 0.0% | −362% | −180% |

For the primary pair, each population’s own signal corrects more of the error than the difference does, but only by a few per cent. With the noise of 35,000 stars, no signal corrects more than 2% of it for any pair.

**Every single population**, as RMS error over the disturbed cases, at a single height. Model 9 averages the two sides. Model 3 uses one side, and pools north and south here:

| σ (km/s) | Model 9, 400 pc | Model 3, 400 pc | Model 9, 800 pc | Model 3, 800 pc |
|---|---|---|---|---|
| 12 | 3.9% | 4.7% | 9.1% | 10.2% |
| 16 | 2.2% | 2.7% | 4.5% | 5.2% |
| 19 | 1.5% | 2.0% | 3.2% | 3.7% |
| 21 | 1.2% | 1.7% | 2.7% | 3.2% |
| 25 | 0.8% | 1.3% | 1.9% | 2.4% |
| 37 | 0.3% | 1.0% | 1.1% | 1.5% |

This is error from disequilibrium only. Hotter populations always do better here, because tilt, selection and sampling errors are left out. The [selection rule](#model-3-and-model-9-population-selection-rule) adds them.

### Case counts per breathing-gradient bin (`#94`)

Gradients $|\partial u / \partial z|$ are fitted linearly across $|z| \le 800$ pc on the colder population. These counts are for the cold and hot populations of all pairs.

| Gradient bin (km/s/kpc) | Total records | Cold `|e| > 10%` | Hot `|e| > 10%` | 95% Wilson width (at 80% det., cold) |
|---|---|---|---|---|
| 0 to 1 | 7,500 | 148 | 5 | 0.129 |
| 1 to 2 | 596 | 86 | 15 | 0.167 |
| 2 to 5 | 134 | 57 | 11 | 0.202 |
| 5 to 8 | 14 | 12 | 4 | 0.401 |
| > 8 | 6 | 5 | 3 | 0.588 |

The stronger kicks did not fill the 5 to 8 bin. A kick leaves that gradient only briefly, and records at `t < 100` Myr are not used. Kicks alone are unlikely to fill it.

### Detection rate and false-positive rates (`#89`, `#122`)

Cold and hot populations, disturbed training records (`n = 8,250`, `n_high = 308` cold, `38` hot):

| Threshold $T$ | Cold det. rate (`|e| > 10%`) | Disturbed-but-accurate FPR (cold) | Hot det. rate (`|e| > 10%`) | Disturbed-but-accurate FPR (hot) |
|---|---|---|---|---|
| 2% | 96.8% | 13.1% | 76.3% | 15.9% |
| 3% | 95.8% | 7.7% | 73.7% | 10.7% |
| 5% | 93.8% | 3.3% | 63.2% | 6.4% |
| 8% | 83.4% | 0.7% | 50.0% | 3.6% |
| 10% | 68.5% | 0.2% | 36.8% | 2.6% |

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
| 2% | 6,915 (83.8%) | 1.7% | 2.2% | 28.0% | 0.8% | 1.4% | 28.7% |
| 5% | 7,699 (93.3%) | 2.7% | 3.8% | 28.0% | 1.0% | 1.8% | 28.7% |
| 10% | 8,022 (97.2%) | 3.5% | 5.6% | 37.2% | 1.2% | 2.0% | 28.7% |
| 15% | 8,129 (98.5%) | 3.8% | 6.6% | 37.2% | 1.2% | 2.2% | 28.7% |

Agreement within 2% keeps 95% of hot errors below 1.4%, yet the worst missed error reaches **28.7%**. This table is for the cold and hot populations. It covers all pairs.

For the primary pair and the cases of the decision rules, `envelope_scores` gives the error in model 9:

| Disturbance | $Y_{90}$, $X$ = 2% | $Y_{95}$, $X$ = 2% | $Y_{\max}$, $X$ = 2% | $Y_{90}$, $X$ = 5% | $Y_{95}$, $X$ = 5% | $Y_{\max}$, $X$ = 5% |
|---|---|---|---|---|---|---|
| All | 1.3% | 1.9% | 28.7% | 1.7% | 2.8% | 28.7% |
| Uniform | 0.2% | 0.5% | 3.4% | 0.3% | 0.7% | 3.4% |
| Breathing | 1.5% | 2.0% | 28.7% | 2.2% | 3.1% | 28.7% |
| Mixed | 1.1% | 1.8% | 10.9% | 1.9% | 3.1% | 10.9% |
| Forcing | 1.6% | 2.7% | 6.1% | 1.6% | 2.7% | 6.1% |

The percentiles depend on the mix of kicks and times in the catalogue. The output also holds $X$ = 10% and 15%, the cold and hot populations, and the other pairs. The differences here have no noise.

#### When windowed estimates agree

The tables above are for estimates at a single height without noise, which real data do not give. `window_envelope_scores` repeats them for the ±200 pc window. The difference has the sampling noise of a given total of stars at each height. Each case is weighted by its chance of agreeing.

For the primary pair, this is the true error in model 9 when the two estimates agree within $X$:

| Stars | $X$ | Cases that agree | $Y_{90}$ | $Y_{95}$ | $Y_{\max}$ |
|---|---|---|---|---|---|
| No noise | 2% | 96.1% | 0.5% | 1.2% | 20.8% |
|  | 5% | 98.5% | 0.6% | 1.6% | 20.8% |
|  | 10% | 99.5% | 0.7% | 1.8% | 24.5% |
| 200,000 | 2% | 74.2% | 0.5% | 1.3% | 24.5% |
|  | 5% | 97.9% | 0.6% | 1.6% | 24.5% |
|  | 10% | 99.5% | 0.7% | 1.8% | 24.5% |
| 35,000 | 2% | 38.0% | 0.6% | 1.6% | 24.5% |
|  | 5% | 78.0% | 0.6% | 1.6% | 24.5% |
|  | 10% | 98.0% | 0.7% | 1.8% | 24.5% |

By disturbance and by height, for 35,000 stars that agree within 5%:

| Cases | $Y_{90}$ | $Y_{95}$ | $Y_{\max}$ |
|---|---|---|---|
| Breathing | 0.4% | 2.0% | 24.5% |
| Mixed | 0.5% | 1.7% | 9.4% |
| Uniform | 0.2% | 0.4% | 2.4% |
| Spiral force | 1.2% | 2.6% | 5.7% |
| 400 pc | 0.4% | 0.8% | 13.5% |
| 800 pc | 1.1% | 2.7% | 24.5% |

* **Agreement does not rule out a large error.** In the worst case the estimates agree and the error is still 24.5%
* **Agreement adds little information.** Nearly all cases agree within 10%, so the percentiles are close to those of the whole catalogue. They are small because most snapshots are mild and late, and not because the test finds the bad ones
* **These are errors from disequilibrium only.** Model 9 also has a sampling error of about 2% with 35,000 stars, and tilt and selection errors. Add those before using the table on real data
* **As a density.** [Error in local dark matter density](dark-matter-error.md) converts this table
* **The largest error** is over cases with at least a 1% chance of agreeing
* **200,000 stars** is roughly what the low-α stars outside the [development slice](sample.md#the-development-slice) might give at 400 pc, scaled from the 35,247 inside it by longitude alone. At 800 pc the same scaling gives about 29,000. Dust is likely to lower both, and the pair is only [measured at 400 pc](#why-16-and-21-kms)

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

On the training runs, at the held-out settings:

| Pair (km/s) | Score | Difference | Model 8, cold | Model 8, hot | Model 8, combined |
|---|---|---|---|---|---|
| 12 and 25 | AUC | 0.824 | 0.977 | 0.842 | 0.836 |
|  | Detection | 55% | 90% | 57% | 57% |
| 16 and 21 (primary) | AUC | 0.672 | 0.943 | 0.792 | 0.894 |
|  | Detection | 30% | 84% | 52% | 69% |
| 19 and 37 | AUC | 0.642 | 0.855 | 0.692 | 0.674 |
|  | Detection | 20% | 66% | 27% | 26% |

*Remade with model 9 at 19 and 21 km/s, after the version with 19 km/s at both heights had been seen. The order for the primary pair did not change.*

**The difference does worse than every version of model 8 for all three pairs.** This is in 1D, on training runs with 22 to 26 high-error cases from 5 disturbances. The gate is on held-out 3D runs, so this decides nothing. It is a warning that the difference may not pass that gate.

The coarse runs gave AUC scores within 0.01 of these and detection rates within 0.03. The order by AUC is the same for every pair.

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

**The project owner approved this rule on 28 December 2026 ([#167](https://github.com/Joe-Heffer/dualgrav/issues/167)).** `choose_baseline_population()` picks the population with the smallest total RMS error from `population_error_budget()`. Both are in `src/dualgrav/calibration.py`.

**What was approved:**

* **Nominal assumptions.** `tilt_fraction = 0.30` and `selection_slope_per_10kms = 0.02`. On the 66 training runs these select **19 km/s** at 400 pc for model 9
* **Fixed reference.** The **25 km/s** population is always reported beside the chosen one
* **Stage 3.** The selection is run again with measured tilt and selection errors, once Stage 3 provides them

**What had been seen.** The training results on this page, including the table below and the scores against model 9 at both 16 and 19 km/s. The issue first proposed the rule when it chose 16 km/s on 48 training runs. The [disclosure](#disclosure-of-what-has-been-seen) says how the move to 19 km/s changed a verdict. No held-out run had been made.

**At each height, and for one side.** The [study design](../study/comparisons.md#models-3-and-9-the-best-single-population) asks for a choice at each height, and a separate one for model 3. `population_choice` applies the same rule and assumptions to each. It uses the [disequilibrium errors](#other-reports-beside-the-decision) and the pull at that height. There are 35,000 stars at 400 pc and 29,000 at 800 pc, which is what the low-α stars outside the development slice might give there, scaled by longitude. Model 3 has half as many.

| Model | Height (pc) | 12 km/s | 16 km/s | 19 km/s | 21 km/s | 25 km/s | 37 km/s | Chosen |
|---|---|---|---|---|---|---|---|---|
| 9 | 400 | 4.1% | 2.7% | 2.5% | 2.7% | 3.3% | 6.1% | **19 km/s** |
| 3 | 400 | 5.0% | 3.4% | 3.3% | 3.5% | 4.1% | 7.0% | **19 km/s** |
| 9 | 800 | 9.2% | 4.9% | 4.0% | 3.9% | 4.3% | 7.4% | **21 km/s** |
| 3 | 800 | 10.3% | 5.7% | 4.8% | 4.7% | 5.1% | 8.3% | **21 km/s** |

* **Both are the low-α red clump stars.** Their [measured dispersion](../study/data.md#velocity-dispersion) is about 19 km/s at 400 pc and 22 km/s at 800 pc. Of the dispersions simulated, 21 is the closest to 22
* **The choice at 800 pc is close.** With the 6,000 or so stars in the slice, 19 km/s would be chosen. At coarse settings, over 48 mixes of tilt, selection and star numbers, 19 was best in about 55% and 21 in 23%, and each was on average within 5% of the smallest error
* **21 km/s is also half of the primary pair.** At 800 pc the difference and the error then share a population. The [scores](#against-model-9) say what this did

### How the error is estimated

`population_error_budget()` combines four fractional error terms in quadrature. The figures here are for model 9 at 400 pc (`N = 35,000` stars):

* **Disequilibrium RMS** measured from the disturbed training runs: 3.90% (12 km/s), 2.17% (16 km/s), 1.46% (19 km/s), 1.16% (21 km/s), 0.80% (25 km/s), 0.32% (37 km/s).
* **Tilt residual** using `dualgrav.tilt.aligned_cross_term` with $\sigma_R = 2\sigma_z$, $R_\odot = 8{,}200$ pc, $h_\nu = h_C = 2{,}500$ pc, scaled by the uncorrected fraction `tilt_fraction`.
* **Selection error** growing linearly above 15 km/s at `selection_slope_per_10kms` per 10 km/s.
* **Sampling error** `0.02 × (σ / 12) × √(10,000 / N)`.

| `tilt_fraction` | Selection slope (/ 10 km/s) | Chosen $\sigma$ (km/s) | Chosen total RMS | Fixed 25 km/s RMS |
|---|---|---|---|---|
| 0.0 | 0.00 | 21.0 | 2.20% | 2.37% |
| 0.0 | 0.02 | 19.0 | 2.38% | 3.10% |
| 0.0 | 0.05 | 16.0 | 2.64% | 5.53% |
| 0.1 | 0.00 | 21.0 | 2.22% | 2.40% |
| 0.1 | 0.02 | 19.0 | 2.39% | 3.13% |
| 0.3 | 0.00 | 19.0 | 2.35% | 2.67% |
| 0.3 | 0.02 | 19.0 | 2.48% | 3.34% |
| 0.5 | 0.00 | 19.0 | 2.53% | 3.14% |
| 0.5 | 0.05 | 16.0 | 2.78% | 5.90% |

The choice runs from **16 to 21 km/s** with the assumed tilt and selection, and depends on the mix of kicks in the training set. At the nominal values, the total is 2.48% at 19 km/s and 2.66% at 21 km/s, so the choice between those two is close.

## The primary pair and the decision rules

The rules are in [Stage 1 decision](../study/stages.md#stage-1-decision). `decision_scores` in `scripts/stage1_training_design.py` applies them.

### Why 16 and 21 km/s

* **Both populations can be measured.** They are the two halves of the low-α red clump stars at 400 pc, split by [α/M] ([measured dispersions](../results/errors-and-selection.md#dispersions-and-a-third-population)). The 12 and 25 km/s pair is a [reference for simulations](../study/data.md#velocity-dispersion), and very cold samples are likely to be young
* **Neither was the model 9 population** when the pair was chosen. The 19 and 37 km/s pair is closest to the main chemical split, but it contains the 19 km/s population. Since the fifth revision, 21 km/s is model 9 at 800 pc, so this reason now holds at 400 pc only
* **One pair is named before the held-out runs**, so that the best of three cannot be picked afterwards

What counts against it:

* **It was chosen after its training scores were seen.** It was not chosen blind
* **It has not made Stage 1 harder to pass.** On training runs, neither this pair nor 12 and 25 passes either rule. When the pair was chosen, it passed the error reduction by the wider margin (27.6% against 21.7%)
* **It exists near the plane only.** At 800 pc the two halves do not differ in dispersion, but the decision pools 400 and 800 pc. The 800 pc cases therefore rest on a pair that the data do not supply
* **The dispersions depend on the catalogue** ([data page](../study/data.md#velocity-dispersion))

### Choices behind the other rules

None of the thresholds (`#89`, `#122`) was chosen blind. The [disclosure](#disclosure-of-what-has-been-seen) says what had been seen.

* **The 10% error and the 5% flag.** These are close to the example in [Banik, Widrow and Dodelson (2017)](../literature/banik-widrow-dodelson-2017.md), where a breathing mode gives errors of about 10% in the force at 1.1 kpc and populations typically differ by about 5%
* **Three standard errors.** A flat 5% would [often flag noise](#noise-in-the-difference), so `flag_threshold` uses the larger of 5% and three standard errors at every sample size. Three is a common convention
* **The 20% error reduction, in a window.** The 20% is a judgement. The window is the one used for the [first pass](../results/first-pass.md) on real stars. The [fourth revision](#disclosure-of-what-has-been-seen) says what had been seen when it was adopted
* **The false-alarm limits.** The 5% limit for steady discs is a common convention. The earlier plan had only this one. The 10% limit on disturbed cases is looser, and is a judgement
* **The 80% detection rate and the margin over model 8.** These are judgements. No source is known for them
* **Model 8 is judged in 3D.** The 1D comparison is reported but decides nothing. In 1D, populations that start as functions of the same energy [give the same pointwise estimates](uniqueness.md), so it tests little more than velocity weighting
* **The minimum case count.** At 30 cases and 80% detection, the 95% Wilson interval is 0.63 to 0.90, so a pass does not show that the rate is above 80%. Snapshots of one run are not independent, so the interval is too narrow. The 5-disturbance rule limits this, and is a judgement
* **Close to the minimum.** The primary pair has 26 training cases above 10%, from 5 disturbances. The held-out split has [extra kicks](#extra-held-out-kicks), which should take it above 30. The estimate is rough
* **Models 3 and 9.** See the [selection rule](#model-3-and-model-9-population-selection-rule)

### Changing a choice

Before the `v0.2.0` release, edit the constant in `src/dualgrav/calibration.py` and the study page, rerun the training script, and say here what had been seen. The pair is `PRIMARY_PAIR_KMS`. All three pairs are scored in every run, so the others are reported whichever is primary.

The release fixes `src/`, `scripts/`, `docs/study/` and `uv.lock`. Do not change a threshold or the primary pair after a held-out result has been seen. A different analysis run afterwards must be reported as exploratory.

### Steps to unlock

1. Run `uv run python scripts/stage1_training_design.py --settings held_out` and keep its JSON, which holds the fitted factors. It is not tracked by git, so record the factors in the release notes
2. Enable Zenodo and publish the `v0.2.0` release
3. Run `uv run python scripts/stage1_held_out.py` once

Real-data work runs in parallel and will change the frozen paths. Do the held-out run straight after the release, before merging any of that work, or run it from a checkout of the `v0.2.0` tag.

## What this does not show

* These numbers come from **training-only 1D simulations** without radial motion, spiral-arm horizontal forces, dust extinction or parallax errors.
* Self-gravity runs with a spiral force stop at 600 Myr. The number of velocities in the windows has not been checked for self-gravity or forcing.
* The held-out script has been run on the training split only, by calling its functions. Its own path through the held-out specifications has not been run.
* The first Model 8 table uses only four fixed-potential kicks on a coarse five-point window. The [comparison](#comparison-with-model-8) uses every run and a finer window, but leaves out the ClearPotential measure.
* The Model 3/9 selection rule uses illustrative linear selection and constant-fraction tilt models rather than Gaia-measured systematics.
