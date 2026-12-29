# Null Test 2

[Null Test 2](../study/false-signals.md#null-tests) asks how much two populations disagree in a steady Galaxy, once realistic selection and measurement effects are added. This page sets out the mock, for [issue 185](https://github.com/Joe-Heffer/dualgrav/issues/185).

!!! warning "Provisional. The thresholds are not locked"

    The project owner agreed the rule and the inputs on 28 December 2026, before any false difference had been seen. The changing mix of stars is still a planning value, and the thresholds are not agreed, so the [results](../results/null-test-2.md) are provisional. No survey data were used or downloaded.

## The mock

* **Steady state.** Stars are in equilibrium in the toy potential, so the true difference is known
* **Same volume, windows and estimator as the [first pass](first-pass-jeans.md).** The estimator is `jeans_central` with weighted stars
* **Low-α stars** are half 16 and half 21 km/s, close to the [two halves measured at ±400 pc](../results/errors-and-selection.md#dispersions-and-a-third-population). **High-α stars** have 37 km/s
* **Paired.** Every case uses the same stars and the same random numbers. The change from the case with no effects is therefore less noisy than either estimate
* **The baseline is exact.** Two populations weight the heights in a window differently, so their averages differ slightly in perfect data. This is calculated, and the paired change is added to it. The case with no effects is a check on this (Null Test 1)

## Effects

Each is added alone, then all together.

| Case | What is added | Source |
|---|---|---|
| `selection` | South of −200 pc, both populations lose stars steadily, to 30% at −1,150 pc. North of +200 pc, high-α stars lose 40% at 200 pc, falling by a factor of e every 200 pc | [Count audit](../results/count-audit.md). The southern loss is its worst case. The northern one was chosen by hand to give gradients like those implied by its dust weights |
| `selection_left` | The same, with 20% of ln(share kept) left over after a correction | **Planning value.** It must be replaced by the error measured in the slice |
| `radius` | The pull falls with radius, on the [lengths used before](first-pass-jeans.md#different-mean-radii). Each population is given its measured mean radius in each window | [First pass](../results/first-pass.md#different-mean-radii) |
| `radius_matched` | The same, with low-α stars weighted to the radii of high-α stars in steps of 100 pc | [Matching in radius](../study/data.md#matching-in-radius) |
| `velocity_errors` | Quoted errors of 0.02 mas/yr and 1.5 km/s. The true errors are 1.22 and 1.4 times larger | Sizes from the [first-pass mock](first-pass-jeans.md#the-mock), and [factors](#quoted-errors) from the literature |
| `distance_errors` | A quoted error of 0.02 mas in parallax. The true error is 1.22 times larger | As above |
| `distance_errors_worse` | The same, with 1.30 | Sensitivity test |
| `distance_errors_at_cut` | 10% of the parallax for every star, with the 10% cut | Stress test |
| `distance_errors_truncated` | 0.05 mas, with the 10% cut, which removes distant stars | Stress test |
| `zero_point_plus`, `zero_point_minus` | All parallaxes wrong by 0.015 mas | [Zinn (2021)](https://arxiv.org/abs/2101.07252), as [below](#zero-point) |
| `binaries` | Velocities from unresolved companions of 35% of stars, as [below](#binaries) | [Badenes et al. (2018)](https://arxiv.org/abs/1711.00660) |
| `binaries_more_high` | The same, with companions for 70% of high-α stars | As above |
| `stellar_mix_plus`, `stellar_mix_minus` | The colder half of the low-α stars is lost at 20% per kpc of distance from the Sun, more or less than the hotter half | **Planning value,** with no outside support. It must be measured in the slice |
| `wrong_population` | 1% of low-α stars are labelled high-α, and 5% of high-α stars are labelled low-α, at every height | Chosen by hand to be [close to the shares found with APOGEE](#wrong-labels) |
| `combined_uncorrected` | All of them at realistic size, with `selection` and `radius` | |
| `combined_plus_plus` and three more | All of them, with `selection_left`, `radius_matched` and `binaries`, for each sign of the zero point and then of the stellar mix | |

The two stress tests are not in the combined cases. In the slice, [over 99% of stars](../results/count-audit.md#where-stars-are-lost) have a parallax error below 10%.

### Quoted errors

* **Parallax:** Gaia’s errors for 2,000 giants at G = 9 to 13 are too small by 22 ± 6% ([Zinn (2021)](https://arxiv.org/abs/2101.07252)). [El-Badry et al. (2021)](https://arxiv.org/abs/2101.05282) find up to about 30% for bright, isolated stars
* **Proper motion:** the same factor is used, because one fit gives both. No direct measurement was found
* **Radial velocity:** Equation 1 of [Babusiaux et al. (2022)](https://arxiv.org/abs/2206.05989) gives factors of about 1.42, 1.23 and 0.98 at G_RVS = 10, 11 and 12. The mock uses 1.4 for every star. Real stars should use the equation. The [first pass](first-pass-jeans.md) does not yet

### Zero point

[Zinn (2021)](https://arxiv.org/abs/2101.07252) finds that the corrected parallaxes of giants brighter than G of about 10.8 are too large by 0.015 ± 0.003 mas. [Huang et al. (2021)](https://arxiv.org/abs/2101.09691) find that offsets above 0.010 mas remain in some parts of the sky for red clump stars. The mock gives every star the same offset.

### Binaries

* **Share and periods:** [Badenes et al. (2018)](https://arxiv.org/abs/1711.00660) find that red clump stars vary in velocity as stars at the tip of the giant branch do. Giants fit a 35% share of stars with companions, with the log-normal periods of [Raghavan et al. (2010)](https://arxiv.org/abs/1007.0414) (mean log P = 5.03 with P in days, spread 2.28) and no short periods
* **Shortest period:** 630 days, from their critical value of log P = 2.8 at the tip, for a star of one solar mass. Using it for the red clump is our reading
* **By population:** they find 2 to 3 times more multiple stars below [Fe/H] = −0.5 than above 0. High-α stars are poorer in metals, so one case doubles their share
* **Assumed:** mass ratios are spread evenly from 0.1 to 1, the star has 1.2 solar masses and orbits are circular. Velocities are averaged over 34 months, the length of the Gaia DR3 data
* The companion’s light and the RUWE cut are ignored. Both make the effect larger than it should be
* A companion’s effect on the parallax is left out

### Wrong labels

Constant rates of 1% and 5% give shares that change with height, because high-α stars become more common away from the plane. The mock’s shares are beside those [found with APOGEE](../results/errors-and-selection.md#stars-in-the-wrong-population):

| Distance from the plane (pc) | High-α among low-α, mock | APOGEE | Low-α among high-α, mock | APOGEE |
|---|---|---|---|---|
| 200 to 400 | 0.3% | 1 of 304 | 16% | 3 of 13 |
| 400 to 600 | 0.6% | 2 of 165 | 9% | 2 of 26 |
| 600 to 800 | 1.1% | 4 of 163 | 5% | 3 of 37 |
| 800 to 1,200 | 2.6% | 6 of 222 | 2% | 2 of 135 |

The APOGEE shares are a best case, because AspGap was trained on APOGEE labels.

## Threshold

In each height window, the population difference is **flagged** if

$$
\lvert \Delta \rvert > B + 2.50\,\sigma_\Delta
$$

* **$B$ allows for bias.** It is the larger of two sizes, each with two standard errors added:
    * the sum of the sizes of every corrected effect and of the baseline, whatever their signs. Where an effect has two versions, the larger counts
    * the largest combined case
* **Why a sum.** The signs of several effects are not known, so they may cancel in a combined case and add up in the Galaxy. The sum is an upper limit if the effects are small enough to add linearly. The combined cases test that
* **$\sigma_\Delta$ is the standard error of the difference** in the real sample
* **2.50** keeps the false-alarm rate at or below 5% over the four windows together, for Gaussian noise and any bias up to $B$. An exact limit would fall from 2.50 to 2.24 as $B$ grows. The simpler rule is slightly cautious
* **A flag is not a 3σ detection.** Over four windows that needs 3.40 in place of 2.50

$B$ is a share of the low-α pull in the toy potential. The rule keeps bias and noise apart, so $B$ need not be run again for a larger sample. It does need to be run again if the cuts or the selection model change. $B$ covers only the effects listed here. Tilt needs its own correction and error.

## Size of the full run

The default is 200 repeats, each with 400,000 stars in each population. Scaling from the pilot, the standard error on the false difference is then at most about 0.6% of the pull in the cases that set $B$. This is small beside $\sigma_\Delta$, which was [40 to 50% of the pull](../results/first-pass.md) in the first pass. Two standard errors are included in $B$, so a shorter run tends to raise the threshold.

## What has to happen before the thresholds are locked

1. Model dust and missing XP spectra in the slice, and measure how much of the loss is left after correction. This replaces the 20%. **Done for Tier 2,** with an [error too large to be useful](../results/selection-model.md#what-it-means-for-null-test-2). The sum that sets $B$ now uses it. The combined cases still use the 20%
2. Measure how the mix of low-α stars changes with distance
3. Replace the mean radii with the full measured distributions
4. Repeat the run from a clean commit, and commit the values of $B$

## What this does not test

* **Disequilibrium.** That is Null Test 3
* **Tilt.** Each radius is treated as a separate one-dimensional problem
* **The shape of the radial distribution.** Only the mean radius is matched to the real stars
* **Selection that varies across the sky,** apart from north and south
* **Bayesian distances and tighter parallax cuts,** which issue 185 also asks for
* **Correlations between Gaia’s errors**

## Measured inputs from the slice

**Added on 29 December 2026, after the results with the planning values had been seen,** and before either measurement below had been made. Both use the Tier 2 first-pass stars.

### Radii

In each window and for each population, mock stars in the radius cases are weighted to the measured distribution of distance from the Galactic centre, in steps of 100 pc. This replaces matching the mean radius only. Steps that hold real stars and no mock stars are left out, and the share of real stars in them is reported.

### Mix of low-α stars

The mock changes the mix by losing colder stars with distance from the Sun. No star can be labelled as one of the colder half, so the change is read from the spread of velocities.

* **Fit:** squared vertical velocity, less its error variance, over the mean of that in the window. One fit for all four windows, with a constant and a slope with distance from the plane in each, and one slope each with distance from the Galactic centre and from the Sun
* **Errors in velocity:** radial velocity errors follow Babusiaux et al. (2022), and the others are 1.22 times the quoted ones, as [above](#quoted-errors)
* **Conversion:** with equal halves of 16 and 21 km/s, a gradient $m$ per kpc changes the mean square velocity by $m\,(21^2 - 16^2)/4$ per kpc
* **Value used:** the size of the fitted $m$ plus two standard errors, from 1,000 random draws of 7.3° cells of the sky. It replaces the 20% per kpc, whether it is larger or smaller

This reads any change in spread with distance from the Sun as a change of mix. It cannot tell a change of mix from errors that are larger than assumed.

### Two checks on the first pass

These change no mock and no threshold. The first-pass estimates are repeated with (a) radial velocity errors corrected by Equation 1 of [Babusiaux et al. (2022)](https://arxiv.org/abs/2206.05989), and (b) a parallax error limit of 5% in place of 10%. The change in each pull is reported.

## What had been seen

All the pages that the table links to had been read, including the first-pass estimates and the [parallax smearing](../results/first-pass.md#what-is-not-yet-trusted) figures. The choices on this page were written before any run of `scripts/null_test_2.py`. The unit tests had been run, and report only whether each check passed. A pilot of 8 repeats with seed 999 was then run at the commit that added this page. Only its run time and standard errors were looked at, and no false difference. The rule and inputs were then revised from the literature, with no false difference seen: $B$ became a sum, understated parallax errors were added, and the zero point, velocity errors and binaries were changed. The earlier version is in commit `e0d2f1c`. **The provisional results have now been seen.** Any later change to the rule or inputs must say so. The shares in the [table of labels](#wrong-labels) were calculated to check an input.
