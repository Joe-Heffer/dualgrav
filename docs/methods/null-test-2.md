# Null Test 2

[Null Test 2](../study/false-signals.md#null-tests) asks how much two populations disagree in a steady Galaxy, once realistic selection and measurement effects are added. This page sets out the mock, for [issue 185](https://github.com/Joe-Heffer/dualgrav/issues/185).

!!! warning "Draft. The thresholds are not locked"

    The full run has not been made, and there are no results. The choices marked **to confirm** need the project owner’s agreement first. No survey data were used or downloaded to write this page.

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
| `selection_left` | The same, with 20% of ln(share kept) left over after a correction | **To confirm.** A planning value. It must be replaced by the error measured in the slice |
| `radius` | The pull falls with radius, on the [lengths used before](first-pass-jeans.md#different-mean-radii). Each population is given its measured mean radius in each window | [First pass](../results/first-pass.md#different-mean-radii) |
| `radius_matched` | The same, with low-α stars weighted to the radii of high-α stars in steps of 100 pc | [Matching in radius](../study/data.md#matching-in-radius) |
| `velocity_errors` | 0.02 mas/yr and 1.5 km/s, with quoted errors 20% too small | Sizes from the [first-pass mock](first-pass-jeans.md#the-mock). The 20% is assumed. **To confirm** |
| `distance_errors` | 0.02 mas in parallax | First-pass mock |
| `distance_errors_at_cut` | 10% of the parallax for every star, with the 10% cut | Stress test |
| `distance_errors_truncated` | 0.05 mas, with the 10% cut, which removes distant stars | Stress test |
| `zero_point_plus`, `zero_point_minus` | All parallaxes wrong by 0.01 mas | Assumed. **To confirm** |
| `binaries` | Velocities from unresolved companions, as [below](#binaries) | Assumed for giants. **To confirm** |
| `stellar_mix` | The colder half of the low-α stars is lost at 20% per kpc of distance from the Sun, more than the hotter half | Assumed. **To confirm** |
| `wrong_population` | 1% of low-α stars are labelled high-α, and 5% of high-α stars are labelled low-α, at every height | Chosen by hand to be [close to the shares found with APOGEE](#wrong-labels) |
| `combined_uncorrected` | All of them at realistic size, with `selection` and `radius` | |
| `combined_plus`, `combined_minus` | All of them, with `selection_left` and `radius_matched`, for each sign of the zero point | |

The two stress tests are not in the combined cases. In the slice, [over 99% of stars](../results/count-audit.md#where-stars-are-lost) have a parallax error below 10%.

### Binaries

* The share with companions (46%) and the log-normal periods (mean log P = 5.03 with P in days, spread 2.28) are those of nearby Sun-like stars in [Raghavan et al. (2010)](https://arxiv.org/abs/1007.0414)
* Pairs with periods below 100 days are removed, because the star would have swallowed its companion as a giant. Mass ratios are spread evenly from 0.1 to 1, and the star has 1.2 solar masses. These are assumptions
* Orbits are circular. Velocities are averaged over 34 months, the length of the Gaia DR3 data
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

## Proposed threshold

**To confirm.** It must be agreed before the full run.

In each height window, the population difference counts as a detection if

$$
\lvert \Delta \rvert > B + 2.50\,\sigma_\Delta
$$

* **$B$ allows for bias.** It is the largest size of the false difference, plus two standard errors, over the cases that describe the corrected analysis. Those are `none`, every single effect except the two stress tests, `selection` and `radius`, and the two combined cases. The largest single effect is included because effects can cancel when combined
* **$\sigma_\Delta$ is the standard error of the difference** in the real sample
* **2.50** gives a false-alarm rate of 5% over the four windows together, for Gaussian noise

$B$ is a share of the low-α pull in the toy potential. The rule keeps bias and noise apart, so $B$ need not be run again for a larger sample. It does need to be run again if the cuts or the selection model change.

## Size of the full run

The default is 200 repeats, each with 400,000 stars in each population. Scaling from the pilot, the standard error on the false difference is then at most about 0.6% of the pull in the cases that set $B$. This is small beside $\sigma_\Delta$, which was [40 to 50% of the pull](../results/first-pass.md) in the first pass. Two standard errors are included in $B$, so a shorter run tends to raise the threshold.

## What has to happen before the thresholds are locked

1. Agree the choices marked above, and the rule
2. Model dust and missing XP spectra in the slice, and measure how much of the loss is left after correction. This replaces the 20%
3. Replace the mean radii with the full measured distributions
4. Make the full run from a clean commit, and commit the values of $B$

## What this does not test

* **Disequilibrium.** That is Null Test 3
* **Tilt.** Each radius is treated as a separate one-dimensional problem
* **The shape of the radial distribution.** Only the mean radius is matched to the real stars
* **Selection that varies across the sky,** apart from north and south
* **Bayesian distances and tighter parallax cuts,** which issue 185 also asks for
* **Correlations between Gaia’s errors**

## What had been seen

All the pages that the table links to had been read, including the first-pass estimates and the [parallax smearing](../results/first-pass.md#what-is-not-yet-trusted) figures. The choices on this page were written before any run of `scripts/null_test_2.py`. The unit tests had been run, and report only whether each check passed. A pilot of 8 repeats with seed 999 was then run at the commit that added this page. Only its run time and standard errors were looked at, and no false difference. The shares in the [table of labels](#wrong-labels) were calculated to check an input.
