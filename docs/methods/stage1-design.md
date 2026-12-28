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
* **Four strong kicks were added to the held-out split** after the training scores had been seen. The reasons are [below](#extra-held-out-kicks)
* **Two spiral-force periods were added to the training split, and a separate stress test was added,** also after the training scores had been seen. The reasons are [below](#spiral-forces-close-to-resonance)

## 1D run catalogue (`#94`)

`build_stage1_1d_design()` defines **150** deterministic run specifications (**72 train**, **78 held-out**), separated at the run level (never splitting snapshots of the same run across sets) with disjoint non-zero disturbance parameters (the steady runs are identical in both) and disjoint seed ranges (`train`: 1000–1999; `held_out`: 2000–2999).

Every run evaluates three population pairs `(12, 25)`, `(16, 21)` and `(19, 37)` km/s at signed heights `±400` and `±800` pc (averaged antisymmetrically over north and south for Model 9 comparisons).

| Model | Disturbance | Train parameters | Held-out parameters | Duration (Myr) |
|---|---|---|---|---|
| Fixed `DiscHaloPotential` | Steady | amplitude `0` | amplitude `0` | 1,500 |
| Fixed | Uniform kick | `2.0, 4.0` km/s | `1.5, 3.5, 5.0` km/s | 1,500 |
| Fixed | Breathing kick | `1.5, 3.0, 5.0, 6.0, 8.0, 10.0` km/s | `1.0, 2.5, 4.0, 5.5, 7.0, 8.5, 9.0` km/s | 1,500 |
| Fixed | Mixed kick | `2.0, 4.0, 6.0, 8.0, 10.0` km/s | `1.5, 3.0, 5.0, 7.0, 8.5, 9.0, 9.5` km/s | 1,500 |
| Fixed | Spiral forcing (`0.10 × F_disc`) | periods `110, 130, 150, 300, 600` Myr | periods `100, 200, 450` Myr | 1,500 |
| Self-gravity | Steady | amplitude `0` | amplitude `0` | 1,500 |
| Self-gravity | Uniform / breathing / mixed | `2.0` km/s | `3.0` km/s | 1,500 |
| Self-gravity | Spiral forcing (`0.10 × F_disc`) | period `300` Myr | period `200` Myr | 600 |

Each pair repeats the same physical runs, so one split holds far fewer separate disturbances than specifications. The held-out split has 24 disturbed ones: in the fixed potential, 17 kicks and 3 forcing periods, and with self-gravity, 3 kicks and 1 forcing period. The [stress test](#spiral-forces-close-to-resonance) is not part of this catalogue.

Steady and single-kick runs with self-gravity go to 1,500 Myr [under conditions](#running-self-gravity-to-1500-myr). Those with a spiral force stop at 600 Myr.

The training script uses coarse settings. The held-out script uses `HELD_OUT_SETTINGS`: the default grid for kicks in the fixed potential, a [finer one](#numerical-accuracy) for spiral forces there, and the [candidate settings](convergence.md#a-candidate-for-600-to-1500-myr) with self-gravity (`dt` = 0.25 Myr, `dz` = 1 pc, `n_v` = 9,601, a 2.5 pc table and 1,600,000 particles). These follow [Numerical convergence](convergence.md), for the Jeans estimators. Those convergence runs used kicks of 5 km/s and did not include forcing, so the 6 to 10 km/s kicks and forced self-gravity runs have not been checked.

### Catalogue choices and rejected alternatives (`#94`)

The catalogue is fixed at the 150 runs above, and no more are added before the held-out runs. These choices were written down after the training results on this page had been seen. No held-out run has been made.

**Choices kept:**

* **A limit of 8 km/s/kpc on the breathing gradient.** This is a cautious upper bound, and not a measured value. It is the top of the 4 to 8 km/s/kpc that [Banik, Widrow and Dodelson (2017)](https://doi.org/10.1093/mnras/stw2603) quote. The gradients [measured near the Sun](../project/prior-work.md#vertical-motion-by-population) are smaller: 1.0 to 2.3 in Ghosh et al. (2022), and up to about 3.7 in Ding et al. (2021), whose 5 km/s at 1 kpc also suggests about 5
* **Kicks of 6 to 10 km/s.** Without them, only 3 training cases of the primary pair have a model 9 error above 10%, all from one kick. With them there are 37, from 6 kicks. They are stronger than the 5 km/s kicks used to check convergence
* **Self-gravity to 1,500 Myr,** except with a spiral force. The reasons and conditions are [below](#running-self-gravity-to-1500-myr)

**Alternatives rejected:**

* **Kicks above 10 km/s.** A 5 km/s breathing kick [starts at 10 km/s/kpc](../results/early-checks.md), so a 10 km/s one starts at about 20, far above the limit. In the 12 km/s population it is still above 8 at 180 Myr. Stronger kicks would also move further from the convergence checks, and 10 km/s is already close to the dispersion of that population
* **Times before 100 Myr.** Estimates of the age of the Milky Way’s disturbance [run from about 300 Myr to 1.2 Gyr](../study/data.md#precision-needed). Earlier snapshots would add large errors from a disturbance younger than the evidence suggests
* **A spiral force of 20% of the disc’s pull.** The [review of spiral arms](../literature/spiral-arms.md#should-our-disturbance-choices-change) suggested this as an option, because 10% is about half the Local Arm’s estimated strength. The study design matches the force to observed breathing instead. At 10%, the fixed-potential run with a 150 Myr period already reaches 1.5 to 1.6 km/s/kpc, inside the range of Ghosh et al. The slower ones reach only 0.3 to 0.6, so a stronger slow force is not ruled out. A 20% force with short periods is used in the [stress test](#spiral-forces-close-to-resonance), outside the decision

**What this leaves uncovered:**

* **The primary pair has no training case above 5 km/s/kpc.** The gradient is measured in the colder population of each pair. All 14 cases from 5 to 8 belong to the 12 and 25 km/s pair, and come from 3 kicks. The largest gradient for the primary pair is 3.6. The strongest held-out breathing kick is weaker, at 9 km/s against 10, so that bin will probably be empty there too. For this bin, Stage 1 can report the primary pair only from the [stress test](#spiral-forces-close-to-resonance)
* **The held-out detection test may still be inconclusive.** The [extra kicks](#extra-held-out-kicks) make this less likely. The estimate behind them is rough, because snapshots of one run are not independent
* **Few spiral-force cases test detection.** At 10% of the disc’s pull, only the 110 and 130 Myr periods give training errors above 10%, and only 3 cases for the primary pair
* **Old disturbances with both self-gravity and a spiral force** are not covered after 600 Myr

*The counts by disturbance and the largest values here come from the records of `scripts/stage1_training_design.py`, run at commit `f64afbb`, before the 110 and 130 Myr periods were added. These add 3 more cases above 10% for the primary pair.*

### Extra held-out kicks

**The project owner decided on 28 December 2026 to add four kicks to the held-out split:** breathing at 5.5 and 8.5 km/s, and mixed at 8.5 and 9.5 km/s, in the fixed potential. This took it from 66 to 78 runs. The training split is unchanged.

**Why.** The detection test needs 30 cases above 10%, from at least 5 disturbances. In training, these came only from breathing kicks of 5 km/s or more and mixed kicks of 8 km/s or more. The split had three kicks that strong: breathing at 7 and 9 km/s, and mixed at 9 km/s. It now has seven.

Cases of the primary pair with a model 9 error above 10%, in training:

| Kick | 5 km/s | 6 km/s | 8 km/s | 10 km/s |
|---|---|---|---|---|
| Breathing | 3 | 7 | 11 | 12 |
| Mixed | not run | 0 | 1 | 3 |

Straight lines between these counts suggest about 22 held-out cases from the three earlier kicks, and about 43 from all seven.

**What had been seen.** All the training results on this page. No held-out run had been made. The strengths were chosen to lie between training values, without repeating one, and to stay below 10 km/s.

**What to keep in mind:**

* **The strengths were not chosen blind.** They were chosen to give the detection test enough cases, and not to make it pass. The primary pair fails that test in training
* **They change the mix of disturbances.** Strong kicks now have more weight in every score that pools the held-out runs, including the error reduction. The share of cases above 10% does not estimate how common such errors are in the Galaxy
* **Some strengths are close together,** such as 8.5 and 9 km/s. They count as separate disturbances under the rule, but give similar results

### Spiral forces close to resonance

**The project owner decided on 28 December 2026 to make two changes:** add 10% spiral forces with periods of 110 and 130 Myr to the training split, and add a separate stress test with a 20% force.

**Why the training periods.** The errors grow quickly as the period gets shorter, which looks like a resonance with the stars’ own vertical motion. The shortest training period was 150 Myr, while the held-out split has one at 100 Myr. Its error could therefore exceed 10% with nothing like it in training.

**Why the stress test.** Kicks fade too soon to hold the primary pair at 5 to 8 km/s/kpc. A 20% force does it repeatedly. `build_stage1_stress_design()` defines five periods in each split, for all three pairs, in the fixed potential:

| Split | Periods (Myr) | Force | Duration (Myr) |
|---|---|---|---|
| Train | `110, 115, 120, 125, 130` | `0.20 × F_disc` | 900 |
| Held-out | `108, 113, 118, 123, 128` | `0.20 × F_disc` | 900 |

**It is never part of the Stage 1 decision.** It is scored apart, with the correction factors from the main training runs and no verdict. It is an extreme case:

* The strength is close to one [estimate for the Local Arm](../literature/spiral-arms.md#relevance-to-this-project), which itself assumes a steady state
* The periods are short. That page gives about 190 Myr for four arms and 380 Myr for two, at a pattern speed of 20 km/s/kpc
* The potential is fixed. Self-gravity could move or weaken the resonance, and this has not been tested
* The held-out periods lie close to the training ones, so this does not test other kinds of disturbance

**What had been seen.** The training results, and exploratory runs of the primary pair: kicks of 8 to 20 km/s, 10% forces with periods of 80 and 110 to 140 Myr, and 20% forces with periods of 80 to 150 Myr. No held-out run had been made. The first 20% runs used a coarse grid and gave errors of up to 140%. Those values cannot be trusted, because the grid was too coarse for late times.

#### Numerical accuracy

`scripts/stage1_forcing_convergence.py` compares each set of forced settings with a finer grid, for `jeans_central` in the 16, 19 and 21 km/s populations. The [limit](convergence.md#the-limit) is 0.002 km/s/Myr. Largest change:

| Settings | Force | Period (Myr) | Compared up to (Myr) | Change (km/s/Myr) |
|---|---|---|---|---|
| Training | 10% | 110 | 1,500 | 0.0004 |
| Held-out | 10% | 95 | 1,500 | 0.0009 |
| Held-out | 10% | 105 | 1,500 | under 0.0001 |
| Stress test | 20% | 110 | 900 | 0.0006 |
| Stress test | 20% | 130 | 900 | 0.0019 |

* **All are within the limit,** the last one narrowly. Snapshots were compared every 100 Myr, or every 50 for the stress test
* **The earlier settings were not.** At 10% and 110 Myr, the coarse training grid differed by 0.042 from the held-out one. The earlier held-out grid changed by 0.0038 at 95 Myr. Both were made finer
* **The held-out period of 100 Myr was not run.** Its accuracy is judged from the periods on either side
* **The stress test stops at 900 Myr,** because later times need much finer velocities
* **Closer to resonance it fails.** At 10% and 80 Myr, the results to 1,500 Myr did not converge with the earlier held-out grid. No run uses that period

*Run at commit `6787d87`, with no random numbers. The figures for the earlier settings come from exploratory runs that were not saved.*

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

Across the 72 training runs (times `t ≥ 100` Myr, two-sided averages at 400 and 800 pc), with the coarse settings:

* Records: **6,996 disturbed**, **600 steady**
* Largest steady-state `jeans_central` population difference: **2.59%**, with self-gravity. It is 0.86% up to 600 Myr, 1.64% from 600 to 1,200 Myr, and 2.59% after that. The coarse settings of these runs, such as `n_particles = 25,000`, are the likely cause. **Late self-gravity results at these settings are only a trial**
* Area under the receiver operating characteristic curve (ROC AUC) for `|e| > 10%`: **0.972** (cold), **0.811** (hot)

These results replace those of a version whose self-gravity runs all stopped at 600 Myr, with snapshots every 40 Myr. They are now every 50 Myr, which divides both durations. The earlier results had been seen. No decision rule was changed

They also include the 110 and 130 Myr [spiral forces](#spiral-forces-close-to-resonance), and a finer grid for all forced runs in the fixed potential. Before that, the primary pair had an error reduction of 27.6% and a detection rate of 67.6%, and the 12 and 25 km/s pair had 21.7% and 78.8%

### Against model 9

This is what the decision rules score. Model 9 is the 19 km/s population averaged over the two sides. The error reduction is fitted and scored on the same training runs.

| Pair (km/s) | Error reduction | Cases with `|e| > 10%` | Detection at 5% | Disturbed false alarms | Verdict on detection |
|---|---|---|---|---|---|
| 12 and 25 | 19.2% | 36 of 2,326 | 75.0% | 15.4% | fail |
| 16 and 21 (primary) | 24.9% | 40 of 2,332 | 65.0% | 2.3% | fail |
| 19 and 37 | 57.8% | 40 of 2,332 | 92.5% | 2.5% | pass |

* The primary pair passes the error-reduction rule by 4.9 percentage points and fails the detection rule. Either rule is enough to continue
* The 12 and 25 km/s pair now just misses the error-reduction rule. It passed by 1.7 points before the short periods were added. It does not decide Stage 1
* The 19 and 37 pair contains the model 9 population itself, so its difference is tied to the error by construction. Do not treat its scores as evidence that it is the better test
* Every breathing bin of the primary pair with any cases is inconclusive, with 6 to 18 high-error cases. The 5 to 8 km/s/kpc bin [has none](#catalogue-choices-and-rejected-alternatives-94)
* An earlier version of the held-out settings, with self-gravity to 600 Myr, gave error reductions of 21.0%, 26.8% and 67.2% on the training runs, and the same verdicts over all gradients. This has not been repeated with the present settings, which take hours

### With and without late self-gravity

Condition 3 [above](#running-self-gravity-to-1500-myr) asks for the rules to be applied without the self-gravity records from 1,200 Myr. The factor is fitted again.

| Pair (km/s) | Error reduction | Cases with `|e| > 10%` | Detection at 5% | Disturbed false alarms | Verdict on detection |
|---|---|---|---|---|---|
| 12 and 25 | 19.3% | 36 of 2,284 | 75.0% | 15.7% | fail |
| 16 and 21 (primary) | 25.0% | 40 of 2,290 | 65.0% | 2.4% | fail |
| 19 and 37 | 57.9% | 40 of 2,290 | 92.5% | 2.6% | pass |

**No verdict changes.** None of the late records has an error above 10%. These are training runs at coarse settings, so the check must be repeated on the held-out runs. The held-out script does this.

*Training results on this page: `scripts/stage1_training_design.py` at commit `6787d87`.*

### Spiral-force stress test

These runs are [not part of the decision](#spiral-forces-close-to-resonance), so they have no verdict. The error is that of model 9.

| Pair (km/s) | Error reduction | Cases with `|e| > 10%` | Detection at 5% | Disturbed false alarms | Largest error |
|---|---|---|---|---|---|
| 12 and 25 | 11.5% | 142 of 410 | 74.6% | 47.8% | 47% |
| 16 and 21 (primary) | 18.4% | 142 of 410 | 46.5% | 14.6% | 47% |
| 19 and 37 | 36.3% | 142 of 410 | 66.2% | 33.2% | 47% |

* **At 5 to 8 km/s/kpc, the primary pair has 48 cases.** The largest error is 28%. Of these, 16 are above 10%, from 4 periods, and the 5% flag catches 9 of them. That is too few for a verdict under the Stage 1 rules
* **The primary pair misses over half of the large errors.** Under sustained forcing close to resonance, agreement between these two populations is weak evidence of a small error
* **A large error does not need a large gradient at the same moment.** Errors reach 45% below 1 km/s/kpc, as the breathing reverses

### Case counts per breathing-gradient bin (`#94`)

Gradients $|\partial u / \partial z|$ are fitted linearly across $|z| \le 800$ pc on the colder population. These counts are for the cold and hot populations of all pairs.

| Gradient bin (km/s/kpc) | Total records | Cold `|e| > 10%` | Hot `|e| > 10%` | 95% Wilson width (at 80% det., cold) |
|---|---|---|---|---|
| 0 to 1 | 6,270 | 151 | 7 | 0.127 |
| 1 to 2 | 522 | 84 | 15 | 0.170 |
| 2 to 5 | 184 | 61 | 14 | 0.197 |
| 5 to 8 | 14 | 12 | 4 | 0.401 |
| > 8 | 6 | 5 | 3 | 0.588 |

The stronger kicks did not fill the 5 to 8 bin. A kick leaves that gradient only briefly, and records at `t < 100` Myr are not used. Kicks alone are unlikely to fill it.

### Detection rate and false-positive rates (`#89`, `#122`)

Cold and hot populations, disturbed training records (`n = 6,996`, `n_high = 313` cold, `43` hot):

| Threshold $T$ | Cold det. rate (`|e| > 10%`) | Disturbed-but-accurate FPR (cold) | Hot det. rate (`|e| > 10%`) | Disturbed-but-accurate FPR (hot) |
|---|---|---|---|---|
| 2% | 95.8% | 16.4% | 72.1% | 19.6% |
| 3% | 94.6% | 9.6% | 67.4% | 13.1% |
| 5% | 92.0% | 4.0% | 58.1% | 7.7% |
| 8% | 81.5% | 0.9% | 44.2% | 4.2% |
| 10% | 66.8% | 0.3% | 32.6% | 3.1% |

Analytical steady-state false-positive rates (folded-normal exceedance with benchmark Jeans difference standard error `0.04 √(10,000 / N)`):

| Stars $N$ | $T = 2\%$ | $T = 3\%$ | $T = 5\%$ | $T = 10\%$ |
|---|---|---|---|---|
| $\infty$ (noiseless) | 0.0% | 0.0% | 0.0% | 0.0% |
| 350,000 | 0.3% | 0.0% | 0.0% | 0.0% |
| 35,000 | 35.0% | 16.1% | 1.9% | 0.0% |
| 2,500 | 80.3% | 70.8% | 53.2% | 21.1% |

At `N = 2,500` (small real-data bins), a fixed 5% threshold produces a 53.2% steady-state FPR. Thresholds must therefore be quoted as significance ratios (for example `> 2σ` or `> 3σ`) alongside absolute fractions when star counts are finite.

### Conditional upper envelope (`#122`)

When populations agree within $X\%$, the true error on disturbed training records satisfies:

| Cap $X$ | Cases below | Cold $Y_{90}$ | Cold $Y_{95}$ | Cold $Y_{\max}$ | Hot $Y_{90}$ | Hot $Y_{95}$ | Hot $Y_{\max}$ |
|---|---|---|---|---|---|---|---|
| 2% | 5,599 (80.0%) | 2.0% | 2.6% | 28.0% | 1.1% | 1.9% | 28.7% |
| 5% | 6,438 (92.0%) | 3.2% | 4.5% | 28.0% | 1.4% | 2.5% | 28.7% |
| 10% | 6,768 (96.7%) | 4.3% | 6.5% | 37.1% | 1.6% | 2.9% | 28.7% |
| 15% | 6,874 (98.3%) | 4.7% | 7.4% | 37.1% | 1.6% | 3.1% | 28.7% |

Agreement within 2% keeps 95% of hot errors below 1.9%, yet the worst missed error reaches **28.7%**. This table is for the cold and hot populations. It has not been made for model 9.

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

## Model 3 and Model 9 population selection rule

`population_error_budget()` combines four fractional error terms in quadrature at 400 pc (`N = 35,000` stars):

* **Disequilibrium RMS** measured from the disturbed training runs: 4.26% (12 km/s), 2.42% (16 km/s), 1.67% (19 km/s), 1.37% (21 km/s), 1.00% (25 km/s), 0.65% (37 km/s).
* **Tilt residual** using `dualgrav.tilt.aligned_cross_term` with $\sigma_R = 2\sigma_z$, $R_\odot = 8{,}200$ pc, $h_\nu = h_C = 2{,}500$ pc, scaled by the uncorrected fraction `tilt_fraction`.
* **Selection error** growing linearly above 15 km/s at `selection_slope_per_10kms` per 10 km/s.
* **Sampling error** `0.02 × (σ / 12) × √(10,000 / N)`.

| `tilt_fraction` | Selection slope (/ 10 km/s) | Chosen $\sigma$ (km/s) | Chosen total RMS | Fixed 25 km/s RMS |
|---|---|---|---|---|
| 0.0 | 0.00 | 21.0 | 2.32% | 2.44% |
| 0.0 | 0.02 | 19.0 | 2.51% | 3.16% |
| 0.0 | 0.05 | 16.0 | 2.85% | 5.56% |
| 0.1 | 0.00 | 21.0 | 2.33% | 2.48% |
| 0.1 | 0.02 | 19.0 | 2.52% | 3.18% |
| 0.3 | 0.00 | 21.0 | 2.48% | 2.74% |
| 0.3 | 0.02 | 19.0 | 2.61% | 3.39% |
| 0.5 | 0.00 | 19.0 | 2.66% | 3.20% |
| 0.5 | 0.05 | 16.0 | 2.98% | 5.94% |

The choice runs from **16 to 21 km/s** with the assumed tilt and selection, and depends on the mix of kicks in the training set. At the nominal values (`tilt_fraction = 0.30`, slope 0.02) it is **19 km/s**. Report the fixed **25 km/s** population alongside it in every comparison.

## The primary pair and the decision rules

The rules are in [Stage 1 decision](../study/stages.md#stage-1-decision). `decision_scores` in `scripts/stage1_training_design.py` applies them.

### Why 16 and 21 km/s

* **Both populations can be measured.** They are the two halves of the low-α red clump stars at 400 pc, split by [α/M] ([measured dispersions](../results/errors-and-selection.md#dispersions-and-a-third-population)). The 12 and 25 km/s pair is a [reference for simulations](../study/data.md#velocity-dispersion), and very cold samples are likely to be young
* **Neither is the model 9 population.** The 19 and 37 km/s pair is closest to the main chemical split, but it contains the 19 km/s population, which ties its difference to the error of model 9 by construction
* **One pair is named before the held-out runs**, so that the best of three cannot be picked afterwards

What counts against it:

* **It was chosen after its training scores were seen.** It was not chosen blind
* **It does not make Stage 1 harder to pass.** It fails the detection rule on training runs, where 12 and 25 also fails. It passes the error-reduction rule by a wider margin than 12 and 25 does (24.9% against 19.2%)
* **It exists near the plane only.** At 800 pc the two halves do not differ in dispersion, but the decision pools 400 and 800 pc. The 800 pc cases therefore rest on a pair that the data do not supply
* **The dispersions depend on the catalogue** ([data page](../study/data.md#velocity-dispersion))

### Choices behind the other rules

* **The false-alarm limit.** The earlier plan had one limit of 5%. The 10% limit on disturbed cases is looser
* **The minimum case count.** At 30 cases and 80% detection, the 95% Wilson interval is 0.63 to 0.90, so a pass does not show that the rate is above 80%. Snapshots of one run are not independent, so the interval is too narrow. The 5-disturbance rule limits this, and is a judgement
* **Close to the minimum.** The primary pair has 40 training cases above 10%, from 8 disturbances. The held-out split has [extra kicks](#extra-held-out-kicks) for this reason, but its test may still be inconclusive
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
* The Model 8 benchmark uses only four fixed-potential kicks on a coarse five-point window; matched full-catalogue Model 8 scoring belongs in the locked held-out run.
* The Model 3/9 selection rule uses illustrative linear selection and constant-fraction tilt models rather than Gaia-measured systematics.
