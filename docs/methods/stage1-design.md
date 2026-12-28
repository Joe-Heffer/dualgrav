# Stage 1 calibration framework and 1D design

This page defines the calibration metrics, the baseline-population selection rule, and the run-level train/held-out 1D catalog for [Stage 1](../study/stages.md). The code lives in `src/dualgrav/calibration.py` and the training-only runner in `scripts/stage1_training_design.py`.

**Held-out runs have NOT been executed.** `filter_runs_by_split` raises `RuntimeError` if `split == "held_out"` without `allow_held_out=True`, and `scripts/stage1_training_design.py` exposes no held-out flag. Held-out runs stay locked until human sign-off on [#89](https://github.com/Joe-Heffer/dualgrav/issues/89), [#94](https://github.com/Joe-Heffer/dualgrav/issues/94) and [#122](https://github.com/Joe-Heffer/dualgrav/issues/122), committed edits to `docs/study/`, and a Zenodo `v0.2.0` tag.

## Disclosure of what has been seen

As required by the project rules, the proposals below were drafted **after** seeing:

* Early checks in [Early checks](../results/early-checks.md)
* Toy-model reproductions in [Toy models](../results/toy-models.md)
* Estimator checks and the velocity test table in [Estimator checks](../results/estimator-checks.md)
* The **training-only** 1D catalog results reported on this page

No held-out simulation run, and no survey data outside the 60°–120° development slice, has been viewed.

## 1D run catalog (`#94`)

`build_stage1_1d_design()` defines **102** deterministic run specifications (**48 train**, **54 held-out**), separated at the run level (never splitting snapshots of the same run across sets) with disjoint parameters and disjoint seed ranges (`train`: 1000–1999; `held_out`: 2000–2999).

Every run evaluates three population pairs `(12, 25)`, `(16, 21)` and `(19, 37)` km/s at signed heights `±400` and `±800` pc (averaged antisymmetrically over north and south for Model 9 comparisons).

| Model | Disturbance | Train parameters | Held-out parameters | Duration (Myr) |
|---|---|---|---|---|
| Fixed `DiscHaloPotential` | Steady | amplitude `0` | amplitude `0` | 1,500 |
| Fixed | Uniform kick | `2.0, 4.0` km/s | `1.5, 3.5, 5.0` km/s | 1,500 |
| Fixed | Breathing kick | `1.5, 3.0, 5.0` km/s | `1.0, 2.5, 4.0` km/s | 1,500 |
| Fixed | Mixed kick | `2.0, 4.0` km/s | `1.5, 3.0, 5.0` km/s | 1,500 |
| Fixed | Spiral forcing (`0.10 × F_disc`) | periods `150, 300, 600` Myr | periods `100, 200, 450` Myr | 1,500 |
| Self-gravity | Steady | amplitude `0` | amplitude `0` | 600 |
| Self-gravity | Uniform / breathing / mixed | `2.0` km/s | `3.0` km/s | 600 |
| Self-gravity | Spiral forcing (`0.10 × F_disc`) | period `300` Myr | period `200` Myr | 600 |

Self-gravity runs currently stop at 600 Myr pending extended convergence in [#93](https://github.com/Joe-Heffer/dualgrav/issues/93) (open PR #158). For speed during training-design exploration, `scripts/stage1_training_design.py` traces unforced fixed-potential orbits once and uses coarser settings (`n_v = 481–601`, `dt = 1.0`, `n_particles = 25,000` in self-gravity). Final held-out runs must use the converged settings from [Numerical convergence](convergence.md).

### Running self-gravity to 1,500 Myr

**The project owner decided on 28 December 2026 to run self-gravity to 1,500 Myr, on the four conditions below.** This is an exception to the rule that held-out runs use settings that meet the [limit on numerical error](convergence.md#the-limit). The limit stays at 0.002 km/s/Myr, and the settings are reported as missing it.

**Why.** The [study design](../study/stages.md) follows the populations for 1.5 Gyr, the likely age of the disturbance. Stopping at 600 Myr would leave out older disturbances in the model with self-gravity. Fixed-potential runs cannot stand in for them, because self-gravity [changes the result](../results/toy-models.md). At 800 pc the miss is about 0.14% of the pull, against the 10% error that the Stage 1 decision looks for. It is about 5% of the cold population’s error at that time.

**What had been seen.** The convergence results of the [candidate settings](convergence.md#a-candidate-for-600-to-1500-myr) for the uniform and breathing kicks. The largest change was 0.0026 km/s/Myr, for the breathing kick at 800 pc from 1,200 to 1,500 Myr. Every earlier window passed. The result for the mixed kick had not been seen when these conditions were written. No held-out run has been made.

**Conditions:**

1. **Mixed kick.** The runs are extended only if its largest change is below 0.005 km/s/Myr. If it is not, they stop at the end of the last window in which every kick meets the 0.002 limit. The value of 0.005 was a judgement, and not derived from a target
2. **Written first.** This exception is recorded before any held-out run
3. **Reported apart.** Results from 1,200 to 1,500 Myr are shown separately. The Stage 1 decision is worked out with and without them, and any change in the outcome is reported
4. **Spiral forcing.** Its accuracy after 600 Myr has not been measured, because the check covered single kicks only. Those runs stay at 600 Myr until it is

**The alternative** was to stop at 1,200 Myr, where the uniform and breathing kicks meet the limit. It was not chosen, because it falls short of the study design.

## Training-only results

Across the 48 training runs (times `t ≥ 100` Myr, two-sided averages at 400 and 800 pc):

* Records: **3,816 disturbed**, **504 steady**
* Largest steady-state `jeans_central` population difference: **0.921%** (reflecting `n_particles = 25,000` in self-gravity)
* RMS error recovered (`RMS(d) / RMS(e)`): **0.872** vs cold (`jeans_central`), **2.348** vs hot (`jeans_central`), **0.841** vs cold (`jeans_raw`)
* ROC AUC for `|e| > 10%`: **0.987** (cold), **0.880** (hot)

### Case counts per breathing-gradient bin (`#94`)

Observed breathing gradients $|\partial u / \partial z|$ are fitted linearly across $|z| \le 800$ pc on the colder population.

| Gradient bin (km/s/kpc) | Total records | Cold `|e| > 10%` | Hot `|e| > 10%` | 95% Wilson width (at 80% det., cold) |
|---|---|---|---|---|
| 0 to 1 | 3,626 | 27 | 1 | 0.285 |
| 1 to 2 | 164 | 15 | 1 | 0.381 |
| 2 to 5 | 26 | 8 | 1 | 0.519 |
| 5 to 8 | 0 | 0 | 0 | 1.000 |
| > 8 | 0 | 0 | 0 | 1.000 |

**Design gap found:** most post-kick records (`t ≥ 100` Myr) decay into the 0–1 km/s/kpc bin, and **no** training records fall in 5–8 km/s/kpc. Only **3** hot-population records exceed `|e| > 10%`. Before locking the held-out catalog in `#94`, stronger breathing kicks (roughly 6–10 km/s) or early-window sampling should be added so the 2–5 and 5–8 km/s/kpc bins have enough high-error cases for a narrow confidence interval.

### Detection rate and separate false-positive rates (`#89`, `#122`)

For disturbed training records (`n = 3,816`, `n_high = 50` cold, `n_high = 3` hot):

| Threshold $T$ | Cold det. rate (`|e| > 10%`) | Disturbed-but-accurate FPR (cold) | Hot det. rate (`|e| > 10%`) | Disturbed-but-accurate FPR (hot) |
|---|---|---|---|---|
| 2% | 96.0% | 10.4% | 66.7% | 11.5% |
| 3% | 94.0% | 5.9% | 66.7% | 7.1% |
| 5% | 90.0% | 2.4% | 0.0% | 3.6% |
| 8% | 76.0% | 0.5% | 0.0% | 1.5% |
| 10% | 64.0% | 0.1% | 0.0% | 0.9% |

Because `n_high = 3` for the hot population, its detection rate CI spans 20.8%–93.9% at $T = 2\%$–3%.

Analytical steady-state false-positive rates (folded-normal exceedance with benchmark Jeans difference SE `0.04 √(10,000 / N)`):

| Stars $N$ | $T = 2\%$ | $T = 3\%$ | $T = 5\%$ | $T = 10\%$ |
|---|---|---|---|---|
| $\infty$ (noiseless) | 0.0% | 0.0% | 0.0% | 0.0% |
| 350,000 | 0.3% | 0.0% | 0.0% | 0.0% |
| 35,000 | 35.0% | 16.1% | 1.9% | 0.0% |
| 2,500 | 80.3% | 70.8% | 53.2% | 21.1% |

At `N = 2,500` (small real-data bins), a fixed 5% threshold produces a 53.2% steady-state FPR. Thresholds must therefore be quoted as significance ratios (e.g. `> 2σ` or `> 3σ`) alongside absolute fractions when star counts are finite.

### Conditional upper envelope (`#122`)

When populations agree within $X\%$, the true error on disturbed training records satisfies:

| Cap $X$ | Cases below | Cold $Y_{90}$ | Cold $Y_{95}$ | Cold $Y_{\max}$ | Hot $Y_{90}$ | Hot $Y_{95}$ | Hot $Y_{\max}$ |
|---|---|---|---|---|---|---|---|
| 2% | 3,375 (88.4%) | 1.5% | 1.9% | 12.4% | 0.6% | 1.1% | 13.2% |
| 5% | 3,680 (96.4%) | 2.3% | 3.3% | 14.7% | 0.8% | 1.3% | 13.2% |
| 10% | 3,781 (99.1%) | 2.7% | 4.2% | 17.6% | 0.8% | 1.4% | 13.2% |
| 15% | 3,801 (99.6%) | 2.8% | 4.5% | 17.6% | 0.9% | 1.5% | 13.2% |

Notice the gap between $Y_{95}$ and $Y_{\max}$: agreement within 2% keeps 95% of hot errors below 1.1%, yet the worst missed error reaches **13.2%** (from shared uniform-kick errors where both populations fail together).

### Model 8 velocity-test benchmark (400 pc fixed potential)

Representative Model 8 (`expected_velocity_test`) signal magnitudes and sampling standard errors (fractional relative to the true 400 pc pull):

| Kick | $t$ (Myr) | $\sigma$ (km/s) | `|signal|` | Jeans `|err|` | SE (`350k`) | SE (`35k`) | SE (`2.5k`) |
|---|---|---|---|---|---|---|---|
| Steady | 140–360 | 12 | 0.02%–0.07% | 1.4%–1.5% | 0.72% | 2.27% | 8.48% |
| Steady | 140–360 | 25 | 0.05%–0.06% | 0.97%–0.98% | 2.38% | 7.52% | 28.14% |
| Uniform 4 km/s | 140 | 12 | 1.1% | 15.8% | 0.73% | 2.32% | 8.68% |
| Uniform 4 km/s | 220 | 12 | 8.2% | 9.0% | 0.60% | 1.90% | 7.12% |
| Uniform 4 km/s | 360 | 12 | 26.2% | 4.7% | 0.92% | 2.90% | 10.85% |
| Breathing 3 km/s | 220 | 12 | 3.3% | 4.1% | 0.73% | 2.31% | 8.64% |
| Mixed 4 km/s | 220 | 12 | 3.1% | 7.5% | 0.66% | 2.07% | 7.75% |

For the 25 km/s population, Model 8's sampling error at `N = 35k` is **7.5%**, large enough to mask 3%–5% signals, whereas at `N = 350k` for 12 km/s it drops to **0.7%**. The steady-state Jeans error of ~1.0%–1.5% reflects the coarse 5-point Simpson window (`[300, 500]` pc).

## Model 3 and Model 9 population selection rule

`population_error_budget()` combines four fractional error terms in quadrature at 400 pc (`N = 35,000` stars):

* **Disequilibrium RMS** measured from the disturbed training runs: 2.19% (12 km/s), 1.28% (16 km/s), 0.90% (19 km/s), 0.73% (21 km/s), 0.52% (25 km/s), 0.30% (37 km/s).
* **Tilt residual** using `dualgrav.tilt.aligned_cross_term` with $\sigma_R = 2\sigma_z$, $R_\odot = 8{,}200$ pc, $h_\nu = h_C = 2{,}500$ pc, scaled by the uncorrected fraction `tilt_fraction`.
* **Selection error** growing linearly above 15 km/s at `selection_slope_per_10kms` per 10 km/s.
* **Sampling error** `0.02 × (σ / 12) × √(10,000 / N)`.

| `tilt_fraction` | Selection slope (/ 10 km/s) | Chosen $\sigma$ (km/s) | Chosen total RMS | Fixed 25 km/s RMS |
|---|---|---|---|---|
| 0.0 | 0.00 | 19.0 | 1.91% | 2.29% |
| 0.0 | 0.02 | 16.0 | 1.93% | 3.04% |
| 0.0 | 0.05 | 16.0 | 1.98% | 5.50% |
| 0.1 | 0.00 | 16.0 | 1.93% | 2.32% |
| 0.1 | 0.02 | 16.0 | 1.94% | 3.07% |
| 0.3 | 0.00 | 16.0 | 1.98% | 2.60% |
| 0.3 | 0.02 | 16.0 | 1.99% | 3.28% |
| 0.5 | 0.00 | 16.0 | 2.10% | 3.08% |
| 0.5 | 0.05 | 16.0 | 2.16% | 5.87% |

Across almost the entire grid of illustrative tilt and selection assumptions, **16 km/s** minimises total RMS error (~1.9%–2.2%), beating the fixed 25 km/s reference (2.3%–5.9%) because finite-sample variance, tilt and selection all grow with $\sigma_z$. Report the fixed **25 km/s** population alongside the chosen baseline in every comparison.

## Proposed updates to the study design

For human review in [#89](https://github.com/Joe-Heffer/dualgrav/issues/89), [#94](https://github.com/Joe-Heffer/dualgrav/issues/94) and [#122](https://github.com/Joe-Heffer/dualgrav/issues/122) (do **not** edit `docs/study/` until approved):

1. **Expand held-out breathing amplitudes (`#94`):** add stronger breathing and mixed kicks (6–10 km/s) so the 2–5 and 5–8 km/s/kpc bins each contain enough high-error cases (target ≥ 30 per population and bin, giving 95% Wilson CI width ≤ 0.30).
2. **Threshold and FPR split (`#89`, `#122`):**
   * Primary flagging threshold: $T = 5\%$ (at `N ≥ 35,000`) or `max(5%, 3σ_noise)` at smaller `N`.
   * Report **steady-state FPR** (target ≤ 5%) and **disturbed-but-accurate FPR** (target ≤ 10%) separately.
   * Report **detection rate** with 95% Wilson CI and exact `n_high` for `|e| > 10%` (target ≥ 80% for cold errors; report hot separately without collapsing).
   * Always report the **conditional upper envelope** $(X\%, Y_{90}, Y_{95}, Y_{\max})$ for $X \in \{2\%, 5\%, 10\%, 15\%\}$.
3. **Margin over Model 8 (`#89`):** require the population difference to beat Model 8 (at matched total star count `N`) by at least **+0.05 in ROC AUC** or **≥ 10 percentage points in detection rate at fixed FPR = 5%** before claiming Stage 1 superiority.
4. **Model 3 and Model 9 selection rule (`#3`):** adopt `population_error_budget` at nominal `tilt_fraction = 0.30` and `selection_slope_per_10kms = 0.02` (choosing 16 km/s here), re-run with real-data selection/tilt estimates once Stage 3 provides them, and always report the fixed **25 km/s** reference beside it.

## What this does not show

* These numbers come from **training-only 1D simulations** without radial motion, spiral-arm horizontal forces, dust extinction, or parallax errors.
* The self-gravity training runs use `n_particles = 25,000` (giving a 0.921% steady-state difference floor) and stop at 600 Myr.
* The Model 8 benchmark uses only 4 fixed-potential kicks on a coarse 5-point window; matched full-catalog Model 8 scoring belongs in the locked held-out run.
* The Model 3/9 selection rule uses illustrative linear selection and constant-fraction tilt models rather than Gaia-measured systematics.
