# First-pass Jeans estimate

This page fixes how the vertical acceleration is estimated from the [first-pass sample](sample.md), and how the same code is checked on a mock. The estimator is `jeans_from_stars`, described in the [estimators page](estimators.md#the-two-jeans-forms).

**It supports no claim about gravity.** Selection is not modelled.

## Choices

| Choice | Value |
|---|---|
| Windows | 200 pc either side of −800, −400, +400 and +800 pc, as in the sample |
| Estimators | `jeans_central` is the main result. `jeans_raw` is reported beside it |
| Distance | The inverse of the corrected parallax, as in the sample |
| Vertical velocity | Radial velocity, proper motion and distance combined, plus 7.25 km/s for the Sun ([arXiv:0912.3693](https://arxiv.org/abs/0912.3693)). It is measured along the normal to [the plane](sample.md#the-plane) |
| Velocity errors | The variance from parallax, proper motion and radial velocity errors is subtracted from each star’s squared velocity. It includes [Gaia’s correlations](#correlated-errors) between the parallax and proper motion errors |
| Velocity cuts | None. A cut would lower the dispersion by an amount that depends on the population |
| Error bars | One standard error, for sampling noise only |
| Difference | Low-α estimate minus high-α estimate. The two errors add in quadrature, because no star is in both |
| Main sample | Tier 2. Tier 1 is a check |

Two checks are reported with the result: Tier 1, and Tier 2 without subtracting velocity errors. Neither replaces the main result.

There is no pass mark for real stars. The difference and its error are reported for each window, whatever they are.

### Correlated errors

Gaia fits parallax and proper motion together, so their errors are correlated. The correlations depend on how Gaia scanned each part of the sky, so they can change with height. Gaia publishes them for each star as `parallax_pmra_corr`, `parallax_pmdec_corr` and `pmra_pmdec_corr`. The radial velocity comes from a separate instrument, and its error is taken to be independent.

The errors are carried through to first order, with exact derivatives. This is a poor guide when the parallax error is a large part of the parallax. The sample keeps it [below 10%](sample.md#cuts).

## The mock

The mock tests the whole chain, from Gaia measurements to acceleration. It uses the toy potential in a steady state, so the true acceleration is known.

* The populations have dispersions of 19 and 37 km/s, the values under [choosing populations](../study/data.md#velocity-dispersion)
* Stars are spread evenly over the area of the sample. They are turned into sky positions, parallaxes, proper motions and radial velocities
* Each window holds the same number of stars as the real Tier 2 sample
* It is run with perfect measurements, and with Gaussian errors of 0.02 mas in parallax, 0.02 mas/yr in proper motion and 1.5 km/s in radial velocity. Over 500 to 2,000 pc, 0.02 mas is a fractional parallax error of 1 to 4%, well below the 10% sample cut; `scripts/parallax_smearing_table.py` tests larger errors up to the 10% cut
* It is repeated 400 times

Its measurement errors are independent of each other. It contains no missing stars, dust, chemical mixing, tilt or disturbance.

### Pass marks

These apply to both estimators in every window.

* **Perfect measurements:** the mean estimate is within four standard errors of the truth, using the error on the mean of all the repeats
* **With measurement errors:** the mean estimate differs from the truth by less than the standard error of one sample

The true value is the average acceleration over the window, with the same weights as the estimate.

## Expected precision

For this estimator, the fractional error is about $3\,\sigma^2 / (w\,\lvert a\rvert\sqrt{N})$, with $w$ = 200 pc. That is $\sqrt{3}$ times the [formula used to plan the sample](sample.md#reasons-for-the-cuts). The planning formula covers only the density slope, with the best possible use of the stars and a known dispersion.

## Effects left out

Two effects are left out of the estimates. `scripts/tilt_table.py` gives their size in each window, using `src/dualgrav/tilt.py`. **This does not change the estimates.**

### Tilt

Away from the plane, stars moving outwards also tend to move away from the plane. In a steady disc that is the same all the way round, the acceleration is the Jeans estimate plus

$$
C\left(\frac{1}{R} - \frac{1}{h_\nu} - \frac{1}{h_C}\right)
$$

Here $C$ is the covariance of radial and vertical velocity, or cross term. $R$ is the distance from the Galactic centre. The number of stars and $C$ are taken to fall exponentially with radius, on lengths $h_\nu$ and $h_C$. This assumes axisymmetry ($\partial/\partial\phi = 0$) and zero mean radial and vertical velocities, leaving out the [3D advection and azimuthal cross-covariance terms](error-formulae.md#three-dimensional-terms-left-out).

| Choice | Value |
|---|---|
| Cross term | Measured from the same stars, with the same weights in height as the estimate |
| Mean velocities | A linear trend in height, radius and azimuth is subtracted from each. A trend in height alone is a check |
| Measurement errors | Their variance and covariance are subtracted. One wrong parallax changes both velocities of a star, so errors alone can look like tilt |
| Length for the number of stars, $h_\nu$ | 2.6 ± 0.5 kpc for low-α stars and 2.0 ± 0.2 for high-α stars, the thin and thick disc values of [Bland-Hawthorn and Gerhard (2016)](https://doi.org/10.1146/annurev-astro-081915-023441) |
| Length for the cross term, $h_C$ | 4.53 ± 1.61 kpc and 5.03 ± 1.36 kpc, from [Cheng et al. (2024)](../literature/cheng-et-al-2024.md) |
| Sun | 8.2 kpc from the centre, moving at 11.1 km/s inwards and 242.24 km/s along rotation |
| Error | One standard error. Sampling noise and the errors in both lengths, added in quadrature |

The lengths are not measured here, because the slice covers a narrow range of radius and missing stars are not modelled.

### Different mean radii

Gravity is stronger nearer the Galactic centre. If the two populations have different mean radii, they measure it in different places. The mean radii use the same weights in height as the estimate.

The pull is the sum of two parts, in the shares of the toy potential. Each falls exponentially with radius on its own length.

| Part | Length (kpc) | Reason |
|---|---|---|
| Disc | 2.6 ± 0.5 | That of the thin disc, as for the [number of stars](#tilt) |
| Dark matter halo | 5.1 ± 1.0 | The local slope of density in an NFW halo with the scale radius of [McMillan (2017)](https://arxiv.org/abs/1608.00971), 19.0 ± 4.9 kpc. That error adds only 0.4 kpc. The rest allows for other shapes: 4.1 kpc if density falls as $R^{-2}$, and 5.8 if the pull is that of a sphere |

The table also gives the difference in radius that is left after **matching**. Low-α stars are weighted so that their radii have the same distribution as those of high-α stars, in steps of 100 pc. High-α stars keep their weights, because they set the noise. High-α stars in a step with no low-α stars are left out.

Both effects are compared with the pull of the toy potential, because the first-pass estimates are too noisy to divide by.

## What had been seen

These choices were fixed on 27 December 2026, before any velocity of a real star was downloaded. The star counts and a trial of the mock with four repeats had been seen. The pass marks were in the code before that trial.

### Added after the result

The density part and the counts by height were added to the output after the [first real result](../results/first-pass.md) had been seen. They are exploratory. No choice, cut or estimate above has changed.

When the draft was reviewed, four more one-off checks were made on the +400 pc window: the fastest stars, the loss of stars needed to explain the result, stars without AspGap chemistry, and three ranges of longitude. The longitude ranges were also tried in the other windows. These checks are exploratory too, and changed no choice, cut or estimate.

The rotation to [the plane](sample.md#the-plane) was added to the heights, velocities and mock after all of these results had been seen. It corrects an error in the coordinates. [Its effect](../results/first-pass.md#tilt-of-the-plane) is small.

The section on [effects left out](#effects-left-out) was also added after the result. Its choices were fixed before any radial velocity from the Galactic centre, cross term or mean radius had been calculated. The first-pass estimates, the vertical dispersions and a rough estimate of the tilt term with assumed dispersions had been seen.

The two parts of the pull, and the matching of radii, were added after the size of the [radius effect](../results/first-pass.md#different-mean-radii) with a single length of 2.6 kpc had been seen. They were chosen before their own results were seen.

### Changed after the result

The [correlations between Gaia’s errors](#correlated-errors) were added after the first-pass and tilt results had been seen. Before that, the errors were treated as independent. The noise in the radial velocity also came from finite differences with steps of one standard error, which overstated the effect of the parallax error. It now comes from exact derivatives. Both changes correct the error propagation, and no cut or other choice changed. The [first pass page](../results/first-pass.md#checks) gives their effect.
