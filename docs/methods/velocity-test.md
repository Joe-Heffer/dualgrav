# The velocity test

This is [model 8](../study/comparisons.md#model-8-the-velocity-test), the baseline that two populations must beat. It asks one population whether its slow stars and its fast stars give the same acceleration. In a steady state they do. The code is `src/dualgrav/velocitytest.py`.

## The statistic

The obvious test compares [pointwise estimates](estimators.md#estimators) at different velocities. These need the gradients of a noisy density, and they fail where $\partial f/\partial v$ is close to zero. This version needs neither.

Multiply the steady-state Boltzmann equation by a window $K(z)$ and a function $g(v)$, and integrate over height and velocity. Integrating by parts moves the gradients on to $K$ and $g$, which are known exactly:

$$
a_g = -\frac{\sum_i v_i\,g(v_i)\,K'(z_i)}{\sum_i g'(v_i)\,K(z_i)}
$$

The sums are over stars. Any $g$ gives a valid estimate in a steady state, and $g = v$ gives the [Jeans estimate from stars](estimators.md#lists-of-stars). The test splits $v$ into two parts, using the dispersion $s$ of the stars in the window:

| Part | $g(v)$ | Share of the Jeans estimate, for Gaussian velocities |
|---|---|---|
| Slow | $v\,e^{-v^2/2s^2}$ | $1/2\sqrt2$, or 35% |
| Fast | $v\,(1 - e^{-v^2/2s^2})$ | 65% |

**The signal is the slow estimate minus the fast estimate.** The Jeans estimate is their weighted average.

* **Velocities where $\partial f/\partial v$ is near zero cause no trouble.** Each part is an average of pointwise estimates with weights $-g\,\partial f/\partial v$. A velocity where the gradient is zero gets no weight, so the pointwise estimate there does not matter
* **The split has no free setting.** It uses the measured dispersion. The Gaussian form was chosen for its simplicity
* **The mean velocity is subtracted first,** as a straight line in height. The test then ignores a constant error in the Sun’s velocity. Like `jeans_central`, it cannot see a disc that moves as a rigid body
* **The window** is $K = 1 - x^2$ over 200 pc either side of the central height, as for the [first-pass estimate](first-pass-jeans.md#choices)
* **The standard error** covers sampling noise only. It is the first-order error of a ratio of sums. The fitted mean and dispersion add nothing at that order in a steady state

### What it leaves out

* **Velocity errors are not corrected.** For Gaussian velocities with the same dispersion and the same error at every height, they change both parts by the same factor, and the signal stays at zero. Other cases have not been worked out
* **A mixture of populations can give a signal in a steady state.** Slow and fast stars then have different heights within the window, and true gravity changes with height. The size is reported below for the combined sample
* **It uses the size of the velocity only.** It does not compare stars moving up with stars moving down
* **It is one version of model 8.** Stage 1 also asks for the [ClearPotential measure](../project/prior-work.md#tests-on-one-population), which is not in the package

## The checks

`scripts/velocity_test_table.py` runs these. Everything in this section was fixed before the first run.

### Steady state

* **Noise-free:** the signal of each single population must be below 0.002 km/s/Myr, the [limit on numerical error](convergence.md#the-limit), at 400 and 800 pc in both potentials. The combined sample is reported without a pass mark
* **Random stars:** 400 mock samples with about 2,000 stars in the window. The mean signal must be within four standard errors of zero. The quoted error must match the scatter to within 14%, which is four standard errors of the scatter

### A trial of prediction

The signal must be [scored on how well it predicts the error](../study/comparisons.md#model-8-the-velocity-test), and not on its size. This trial uses the self-gravitating model.

| Choice | Value |
|---|---|
| Error to predict | `jeans_central` error of the 25 km/s population, averaged over the two sides. This is [model 9](../study/comparisons.md#models-3-and-9-the-best-single-population) with the fixed reference population |
| Predictors | The signal from the cold, hot and combined samples, and the cold minus hot difference in `jeans_central`. All are averaged over the two sides in the same way |
| Star numbers | 2,500, 35,000 and 350,000 in the two windows together, and no noise. The first two are close to the high-α and low-α [first-pass samples](sample.md) at ±400 pc. The third is ten times larger |
| Sharing the stars | Every predictor uses the same total. The combined sample and the difference use the same stars, half from each population |
| Kicks for fitting | Breathing and mixed, 5 km/s, with scale heights of 250 and 1,000 pc |
| Kicks for testing | Breathing and mixed, 3 km/s, with a scale height of 500 pc, and uniform, 3 km/s |
| Times | Every 10 Myr from 100 to 290 Myr |
| Fit | Error = factor × predictor, with one factor for each predictor, height and star number |
| Score | Error recovered: one minus the RMS residual divided by the RMS error. Noise in the predictor is included through its variance |

There is no pass mark for the trial. **It is not Stage 1.** The kicks are alike, the model is one-dimensional, and the runs used here are not held-out runs. The noise in the model 9 estimate is not included.

What had been seen: the early finding that the signal of a 25 km/s population [outlasts its error](../study/comparisons.md#model-8-the-velocity-test), from a script that is not in the repository. No signal had been calculated with this package.

### Changed after the first run

**Two predictors were added.** With no kick, the combined signal and the cold minus hot difference are [not zero](../results/estimator-checks.md#steady-state). Cold stars sit nearer the plane inside a window 400 pc wide, where gravity is weaker. The first run scored both with this offset included. Each is now also scored with its steady value subtracted. The original rows are kept and have not changed. In a real survey the offset would have to come from a model of the potential.

The script was also made faster, with identical results.
