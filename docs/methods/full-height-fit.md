# Full-height fit

This page sets out a test of whether using all heights at once can measure the acceleration well enough to compare two populations. The [results](../results/full-height-fit.md) are on their own page.

`jeans_central` remains the main estimator for [Stage 1](../study/stages.md#stage-1-shared-error). Nothing here changes a cut, a threshold or a first-pass estimate.

## Why it might help

In one 400 pc window, the high-α error is about 0.6 km/s/Myr, or 40% of the acceleration ([first pass](../results/first-pass.md)). A window sees only a small part of the fall in star numbers with height. A fit from 200 to 1,200 pc sees much more of it, but must assume how the acceleration changes with height.

## The estimators

All of them use stars 200 to 1,200 pc from the plane, on both sides. Each population is estimated alone.

| Name | Assumes | Unknowns |
|---|---|---|
| Fit, one scale | The population is isothermal, and the shape of the potential is known | The strength of the potential |
| Fit, disc and halo | The population is isothermal, and the disc’s scale height is known | The disc’s surface density and the halo’s density |
| Wide Jeans | The shape of the potential is known. The population need not be isothermal | The strength of the potential |
| Windowed Jeans | Neither | The acceleration near 400 pc and near 800 pc |

* **The fits** maximise the likelihood of the heights and velocities. The density is proportional to $\exp(-\Phi/\sigma^2)$ and the velocities are Gaussian with one dispersion $\sigma$. The mean velocity is a straight line in height across both sides. The error bars allow for a wrong model, but cover sampling noise only. Both `fit_isothermal` and `jeans_strength` accept per-star velocity measurement error variances (`noise_variance`) and subtract them from the squared residuals, matching `jeans_from_stars`
* **Wide Jeans** is `jeans_central` in one window of 500 pc either side of 700 pc, on each side of the plane. It finds one strength on each side, and averages them with equal weight. Errors from a disc moving as a whole then cancel to first order, even if one side has more stars
* **Windowed Jeans** is `jeans_central` as in the [first pass](first-pass-jeans.md), averaged over the two sides. It is the baseline

**The main fit is the one with one scale**, because it is the best case. The known shape is the true one of the mock, which real data would not supply.

Every estimate is divided by the true acceleration, so errors are percentages.

## The mocks

Low-α and high-α stars have dispersions of 19 and 37 km/s. They move in the [fixed potential](toy-models.md#model-1-fixed-potential), with perfect measurements and no missing stars.

| Case | Low-α | High-α |
|---|---|---|
| Isothermal | 19 km/s | 37 km/s |
| Dispersion rises with height | 90% at 16 and 10% at 26 km/s | 60% at 30 and 40% at 45 km/s |
| Wrong population | 1% of stars are high-α | 10% of stars are low-α |
| Wrong shape | As isothermal. The fit assumes a disc scale height of 150 or 400 pc instead of 250 | The same |
| Uniform and breathing kicks | 5 km/s kick, followed for 600 Myr | The same |

* The mixtures are shares of the density at the plane. They are steady, because each part is. The low-α mixture has 18.6 km/s at 400 pc and 22.4 at 800 pc, close to the [measured values](../results/first-pass.md#checks). The high-α mixture is an assumption
* The shares in the wrong population are shares of the stars between 200 and 1,200 pc. They are assumptions, fixed before the shares were [measured](../results/errors-and-selection.md#stars-in-the-wrong-population). If 1% of the low-α stars were labelled high-α, they would be about 8% of the high-α sample

Bias is found without noise, from the smooth model. Scatter is found from 400 random mocks. The kicks are also repeated with [self-gravity](toy-models.md#model-2-self-gravity), and with a 2 km/s breathing kick. The disc there has 43 M⊙/pc² of low-α stars and 10 of high-α stars, which is an assumption.

## Star numbers

| Name | Low-α | High-α | Reason |
|---|---|---|---|
| First pass | 41,781 | 5,114 | Tier 2 in the [slice](sample.md#star-counts) |
| Five times | 208,905 | 25,570 | The other 300° of longitude, if stars were spread evenly |
| Large | 939,000 | 115,000 | The number in the issue, in the same ratio |

## Pass marks

The target is a 3% difference at $3\sigma$, so an error of 1% on the difference. The marks apply to the fit with one scale. The other estimators are scored beside it. A mark that concerns windowed Jeans applies at both 400 and 800 pc.

1. **The code works.** In isothermal steady mocks, the mean is within four standard errors of the noise-free value, and the mean error bar is within 10% of the scatter
2. **Bias.** In a steady state, the false low-α minus high-α difference is below 1% of the acceleration in each of these cases: isothermal, rising dispersion, wrong population and both wrong shapes
3. **Precision.** The standard error on the difference is at most 1% with five times the stars
4. **Signal.** After a 5 km/s breathing kick with self-gravity, the fit keeps at least half of the RMS difference that windowed Jeans shows, at 100 to 300 Myr and at 300 to 600 Myr

**A full-height fit reaches the target** if marks 1, 2 and 3 are met. **It could be proposed for the comparison** if mark 4 is met too. Otherwise it could not.

Also reported, with no mark:

* The RMS difference divided by its standard error, for each estimator. This says which one would detect a disturbance best
* The number of high-α stars that each estimator needs for a 1% error on the difference
* Uniform kicks. Averaging the two sides removes most of their error, so little difference is expected

## Stars outside the slice

No data are downloaded. The slice count is scaled to the other 300° of longitude, for the same distances and heights. The density is taken to fall exponentially with distance from the Galactic centre, with scale lengths of 2 and 3.5 kpc, and also to be uniform. These lengths are assumptions. Dust and missing stars are taken to be the same as in the slice.

## What had been seen

The choices and marks above were fixed on 27 December 2026, before any of these estimators had been written or run. Already known were the first-pass result, the count audit, and the rough estimate in [issue 78](https://github.com/Joe-Heffer/dualgrav/issues/78) of a 5% high-α error from a fit. That estimate implies that mark 3 will probably fail. The dispersions of the mixtures were calculated while the shares were being chosen.

**Change of code for the fits.** They now use a SciPy solver, and no longer our own. This was changed after the results had been seen. The likelihood is the same. The two were compared on every input of `scripts/full_height_table.py`, with 5 random mocks of each kind instead of 400. Accelerations and their errors differed by less than 4 parts in 10⁹. The published tables were made with the old code.
