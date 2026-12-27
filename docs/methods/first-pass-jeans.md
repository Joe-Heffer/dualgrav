# First-pass Jeans estimate

This page fixes how the vertical acceleration is estimated from the [first-pass sample](sample.md), and how the same code is checked on a mock. The estimator is `jeans_from_stars`, described in the [estimators page](estimators.md#the-two-jeans-forms).

**It supports no claim about gravity.** Selection is not modelled.

## Choices

| Choice | Value |
|---|---|
| Windows | 200 pc either side of −800, −400, +400 and +800 pc, as in the sample |
| Estimators | `jeans_central` is the main result. `jeans_raw` is reported beside it |
| Distance | The inverse of the corrected parallax, as in the sample |
| Vertical velocity | Radial velocity, proper motion and distance combined, plus 7.25 km/s for the Sun ([arXiv:0912.3693](https://arxiv.org/abs/0912.3693)) |
| Velocity errors | The variance from parallax, proper motion and radial velocity errors is subtracted from each star’s squared velocity |
| Velocity cuts | None. A cut would lower the dispersion by an amount that depends on the population |
| Error bars | One standard error, for sampling noise only |
| Difference | Low-α estimate minus high-α estimate. The two errors add in quadrature, because no star is in both |
| Main sample | Tier 2. Tier 1 is a check |

Two checks are reported with the result: Tier 1, and Tier 2 without subtracting velocity errors. Neither replaces the main result.

There is no pass mark for real stars. The difference and its error are reported for each window, whatever they are.

## The mock

The mock tests the whole chain, from Gaia measurements to acceleration. It uses the toy potential in a steady state, so the true acceleration is known.

* The populations have dispersions of 19 and 37 km/s, the values under [choosing populations](../study/data.md#velocity-dispersion)
* Stars are spread evenly over the area of the sample. They are turned into sky positions, parallaxes, proper motions and radial velocities
* Each window holds the same number of stars as the real Tier 2 sample
* It is run with perfect measurements, and with Gaussian errors of 0.02 mas in parallax, 0.02 mas/yr in proper motion and 1.5 km/s in radial velocity
* It is repeated 400 times

It contains no missing stars, dust, chemical mixing, tilt or disturbance.

### Pass marks

These apply to both estimators in every window.

* **Perfect measurements:** the mean estimate is within four standard errors of the truth, using the error on the mean of all the repeats
* **With measurement errors:** the mean estimate differs from the truth by less than the standard error of one sample

The true value is the average acceleration over the window, with the same weights as the estimate.

## Expected precision

For this estimator, the fractional error is about $3\,\sigma^2 / (w\,\lvert a\rvert\sqrt{N})$, with $w$ = 200 pc. That is $\sqrt{3}$ times the [formula used to plan the sample](sample.md#reasons-for-the-cuts). The planning formula covers only the density slope, with the best possible use of the stars and a known dispersion.

## What had been seen

These choices were fixed on 27 December 2026, before any velocity of a real star was downloaded. The star counts and a trial of the mock with four repeats had been seen. The pass marks were in the code before that trial.

### Added after the result

The density part and the counts by height were added to the output after the [first real result](../results/first-pass.md) had been seen. They are exploratory. No choice, cut or estimate above has changed.

When the draft was reviewed, four more one-off checks were made on the +400 pc window: the fastest stars, the loss of stars needed to explain the result, stars without AspGap chemistry, and three ranges of longitude. The longitude ranges were also tried in the other windows. These checks are exploratory too, and changed no choice, cut or estimate.
