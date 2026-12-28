# First pass: real stars

!!! warning "Draft. This is not a measurement of gravity"

    The estimates below do not allow for missing stars, dust or stars in the wrong population. They test the chain from data to result.

The first pass runs the whole method once, on a small sample, to find its weakest step. It estimates the vertical acceleration from low-α and high-α red clump stars in the [development slice](../methods/sample.md#the-development-slice), and compares the two.

## The stars

![Counts of real red clump stars in [α/M] against [M/H]. High-α stars lie above the dividing line, low-α stars below it, and stars in the gap between them are not used](../images/first_pass_abundance.png)

The stars are split by chemistry, not by motion. The two groups are distinct at low [M/H], and merge above about −0.2. Some stars near the line will be in the wrong population. The [sample page](../methods/sample.md) explains the cuts.

## Result

![Estimated pull towards the plane from low-α and high-α stars in four height windows, beside the difference between them](../figures/explain_first_pass.png)

The table gives the pull towards the plane in km/s/Myr, with one standard error. A negative value means that the estimate points away from the plane. The estimator is `jeans_central`, which subtracts the mean velocity.

| Height (pc) | Low-α stars | Low-α pull | High-α stars | High-α pull | Low-α minus high-α |
|---|---|---|---|---|---|
| −800 | 2,297 | 1.68 ± 0.23 | 855 | 2.99 ± 0.76 | −1.31 ± 0.79 |
| −400 | 15,188 | 1.39 ± 0.06 | 1,274 | 1.14 ± 0.60 | 0.26 ± 0.61 |
| +400 | 20,059 | 1.46 ± 0.05 | 1,283 | −0.46 ± 0.62 | 1.91 ± 0.62 |
| +800 | 3,483 | 1.61 ± 0.15 | 1,051 | 1.45 ± 0.74 | 0.16 ± 0.75 |

* **The two populations agree in three windows,** within 1.7 standard errors. The errors there are too large for this to say much.
* **They disagree at +400 pc,** by 3.1 standard errors. With no true difference, noise alone would give a gap this large in at least one of four windows about 0.8% of the time.
* **The high-α estimate at +400 pc has the wrong sign.** Gravity pulls towards the plane, so this value cannot be right. It is within one standard error of zero.
* **The test is too weak for its purpose.** The [study design](../study/data.md#precision-needed) expects differences of a few per cent of the acceleration. The errors on the differences are 0.61 to 0.79, 40 to 50% of it.

The other form, `jeans_raw`, gives differences of −1.39, 0.25, 1.95 and 0.18, in the same order.

## What drives the odd window

This was examined after the result was seen, so it is exploratory. It does not change any estimate.

The Jeans estimate depends mostly on how fast stars thin out with height. At +400 pc, high-α stars do not thin out. Counts in steps of 100 pc, moving away from the plane, are 313, 323, 293 and 354.

![Star counts against height for low-α and high-α stars. Low-α counts fall steeply away from the plane on both sides. High-α counts stay level across the +400 pc window](../images/first_pass_heights.png)

*Tier 2 stars, in the same cuts as the estimates. [Parameters, counts and commit](../images/first_pass_stars.json), for this figure and the one of chemistry.*

* **The star counts cause it.** If every star is given the same dispersion, the pull is still −0.41.
* **A few extreme stars do not.** Leaving out the 2% or 5% of stars furthest from the mean velocity gives −0.07 ± 0.52 and −0.36 ± 0.42. This lowers the dispersion, which moves the estimate towards zero, but it does not restore the pull.
* **Missing stars could be enough, but the loss would have to be large.** If only high-α stars were lost, about 12% would have to be missing for each 100 pc nearer the plane, beyond any loss at the far edge, to match the low-α estimate. If both populations lost the same share, it would take 16 to 17%. Both estimates would then be about 2.1, so the low-α estimate would be too small as well.
* **Missing AspGap chemistry is not the main cause.** Only 80 of the 23,071 stars in this window that pass the other cuts have no AspGap chemistry. If all 80 were high-α, the pull would be about 0.3, still well below the low-α value.
* **It may depend on direction.** The high-α pull is 1.30 ± 0.80 for longitude 60° to 80°, −1.94 ± 1.14 for 80° to 100° and −3.77 ± 1.76 for 100° to 120°. This was one of several splits examined.
* **Dust is the likely main cause.** A later [audit of the counts](count-audit.md) found that high-α stars are 5 to 11% of stars behind little dust, and 0.3 to 2% behind heavy dust, at 200 to 500 pc north of the plane. The dust there is thickest near the plane, so it hides the fall in numbers with height. Giving dusty areas the high-α share of clear ones changes the pull from −0.46 to between 0.64 and 1.38, depending on how it is done.
* **Chance alone is unlikely,** because the high-α share falls with dust by many standard errors. It could account for the gap that is left.
* **Tier 1 is not explained.** Its pull at +400 pc keeps the wrong sign in the same test.

## North and south

There are more stars north of the plane than south, by 1.35 for low-α stars and 1.14 for high-α stars. This too was examined after the result, and is exploratory.

* **Missing spectra make part of it.** Up to 30% of stars south of the plane have no Gaia XP spectrum, and the share grows with height. Both catalogues need these spectra. Allowing for this and the quality cuts gives ratios of 1.21 and 0.94.
* **It affects the estimates in the south.** The same allowance lowers the high-α pull from 2.99 to 2.54 at −800 pc and from 1.14 to 0.77 at −400 pc. The low-α pull falls by 0.1 to 0.2.
* **A wrong mid-plane does not explain it.** The best offset is 32 pc for low-α stars and 102 pc for high-α stars. In Tier 1 they are 0 and 142 pc. One offset would have to fit them all.
* **Low-α stars north of the plane have a mean velocity towards it,** of 1.0 ± 0.1 km/s at 200 to 400 pc and 2.3 ± 0.3 km/s at 400 to 600 pc. In the south the mean is within 0.3 km/s of zero at the same distances. The estimator subtracts the mean velocity.

## Effects left out

The estimates leave out tilt, and the different mean radii of the populations. The [method](../methods/first-pass-jeans.md#effects-left-out) explains both. This is their size in the same Tier 2 stars. **No estimate above has been changed.**

### Tilt

The table gives the pull that tilt adds, in km/s/Myr and as a share of the toy model’s pull. A positive value means that the estimate without it is too small. The errors cover sampling noise and the scale lengths.

| Height (pc) | Low-α tilt | Share | High-α tilt | Share | Low-α minus high-α |
|---|---|---|---|---|---|
| −800 | 0.046 ± 0.016 | 2.5 ± 0.9% | 0.173 ± 0.058 | 9.5 ± 3.2% | −0.128 ± 0.060 |
| −400 | 0.014 ± 0.005 | 0.9 ± 0.3% | 0.105 ± 0.045 | 7.0 ± 3.0% | −0.092 ± 0.045 |
| +400 | 0.012 ± 0.004 | 0.8 ± 0.3% | −0.024 ± 0.050 | −1.6 ± 3.3% | 0.036 ± 0.050 |
| +800 | 0.050 ± 0.015 | 2.8 ± 0.8% | −0.007 ± 0.050 | −0.4 ± 2.7% | 0.057 ± 0.052 |

It comes from these measurements. The last two columns give the cross term expected if the velocity ellipsoid pointed at the Galactic centre, with the measured dispersions.

| Height (pc) | Low-α radial dispersion (km/s) | High-α radial dispersion (km/s) | Low-α cross term (km²/s²) | High-α cross term (km²/s²) | Low-α expected | High-α expected |
|---|---|---|---|---|---|---|
| −800 | 41.9 ± 0.7 | 57.2 ± 1.5 | −92 ± 26 | −294 ± 91 | −115 | −179 |
| −400 | 37.1 ± 0.2 | 60.0 ± 1.4 | −28 ± 7 | −179 ± 73 | −46 | −104 |
| +400 | 37.2 ± 0.2 | 65.7 ± 1.5 | 23 ± 6 | −42 ± 85 | 44 | 141 |
| +800 | 42.4 ± 0.6 | 59.7 ± 1.5 | 101 ± 21 | −12 ± 85 | 121 | 216 |

* **For low-α stars the effect is 1 to 3%,** measured at about three standard errors in each window.
* **For high-α stars it is not well measured.** The error is about 3% of the pull, as large as the differences that the study looks for.
* **North of the plane, high-α stars show no tilt.** Their cross term is 2.1 and 2.7 standard errors below the expected value. Missing stars, stars in the wrong population or a disturbance could each do this. It has not been examined. With the expected cross term, the tilt would be about 6% at +400 pc and 7% at +800 pc.
* **At ±400 pc the low-α cross term is about half to 60% of the expected value.**
* **Tilt does not explain the odd window at +400 pc.** The gap there is 1.91.

### Different mean radii

Low-α stars in the sample are further from the Galactic centre than high-α stars, where the pull is weaker. The columns for pull and share give the difference that this alone would cause.

| Height (pc) | Low-α mean radius (pc) | High-α mean radius (pc) | Low-α minus high-α (pc) | Difference in pull | Share | Offset after matching (pc) | Low-α stars kept |
|---|---|---|---|---|---|---|---|
| −800 | 8,325 | 8,218 | 107 ± 19 | −0.066 ± 0.016 | −3.6 ± 0.9% | 1.6 | 93% |
| −400 | 8,285 | 8,198 | 86 ± 13 | −0.046 ± 0.011 | −3.1 ± 0.7% | 0.5 | 95% |
| +400 | 8,351 | 8,097 | 254 ± 11 | −0.129 ± 0.023 | −8.8 ± 1.6% | 1.9 | 72% |
| +800 | 8,356 | 8,147 | 209 ± 16 | −0.127 ± 0.023 | −7.0 ± 1.3% | −0.4 | 79% |

* **The method changed after this was first measured.** The first table took the whole pull to fall on 2.6 kpc, and gave −4.1, −3.3, −9.2 and −7.7%. The [method](../methods/first-pass-jeans.md#different-mean-radii) now lets the halo’s part fall more slowly. Those numbers had been seen when it was changed. The stars were also downloaded again, which moved the mean radii by up to 2 pc
* **Matching the radii removes nearly all of the offset.** Low-α stars are weighted to have the radii of the high-α stars. The last column is the effective share of low-α stars left. This table shows only the radii. The pull has not been measured again with the weights
* **This is larger than the 1% guessed before it was measured,** and larger than the differences of a few per cent that the study looks for.
* **It is far below the present noise,** which is 0.61 to 0.79.
* **It has the opposite sign to the gap at +400 pc,** so it does not explain it.
* **It depends on which stars are missing.** The radii are those of the stars in the sample. Dust that hides high-α stars in some directions would change them, and the offset is largest north of the plane, where the [audit](count-audit.md) found that dust matters most.

### Limits

* **The scale lengths are assumed.** They come from other samples, and red clump stars split by AspGap may differ. The slice cannot test them until missing stars are modelled.
* **The disc is taken to be steady and the same all the way round.** A disturbance can change the cross term.
* **Tier 1 gives the same picture.** Its tilt is 1.0 to 2.5% for low-α stars and −2.4 to 6.4% for high-α stars, with errors of 3 to 4% for high-α stars. The difference in radius is 118 to 226 pc, or 4.2 to 7.5% of the pull. These are not independent stars.
* **The way the mean flow is subtracted hardly matters.** With a trend in height alone, no tilt value changes by more than 0.002 in Tier 2.

## Tilt of the plane

The estimates above were made with an error in the coordinates. Heights and velocities were measured from Galactic latitude zero, which is tilted by 0.15° from [the plane](../methods/sample.md#the-plane). The code now corrects this. **The other tables and figures on this page have not been updated,** because some of the checks were one-off calculations that cannot be repeated. This table compares both versions of the code on one download, for Tier 2 and `jeans_central`, in km/s/Myr.

| Height (pc) | Low-α pull, before | After | High-α pull, before | After | Difference, before | After |
|---|---|---|---|---|---|---|
| −800 | 1.68 ± 0.23 | 1.65 ± 0.23 | 2.99 ± 0.76 | 2.90 ± 0.76 | −1.31 ± 0.79 | −1.24 ± 0.80 |
| −400 | 1.39 ± 0.06 | 1.39 ± 0.06 | 1.14 ± 0.60 | 1.12 ± 0.60 | 0.26 ± 0.61 | 0.27 ± 0.61 |
| +400 | 1.46 ± 0.05 | 1.45 ± 0.05 | −0.46 ± 0.62 | −0.41 ± 0.62 | 1.91 ± 0.62 | 1.87 ± 0.62 |
| +800 | 1.61 ± 0.15 | 1.63 ± 0.15 | 1.45 ± 0.74 | 1.46 ± 0.74 | 0.16 ± 0.75 | 0.17 ± 0.75 |

* **No conclusion changes.** The largest change is 0.14 standard errors here and 0.20 in Tier 1. The gap at +400 pc is 3.0 standard errors, against 3.1
* **The low-α cross term rises by 2.6 to 2.8 km²/s² in every window,** as expected from the size of the tilt. At ±400 pc it goes from −28 to −25 and from 23 to 26, so the two sides now agree better. The error on each is 6 to 7
* **The effects left out change little.** The added pull from [tilt](#tilt) changes by up to 0.0014 for low-α stars and 0.0035 for high-α stars. The [mean radius](#different-mean-radii) offsets change by up to 3 pc
* **The mock still passes 16 of 16** in both cases, with the same largest errors to three decimals. It uses the same rotation as the analysis, so it could not have found this error. A comparison with astropy checks the rotation

## Does the code work?

Mock stars with a known acceleration went through the same code, 400 times. Each mock had as many stars in each window as the real sample. The [method](../methods/first-pass-jeans.md) sets out the pass marks, which were fixed first.

| Mock | Largest average error, low-α | Largest average error, high-α | Pass marks met |
|---|---|---|---|
| Perfect measurements | 0.003 | 0.037 | 16 of 16 |
| With measurement errors | 0.008 | 0.065 | 16 of 16 |

Each estimate came within its own standard error of the truth in 65 to 75% of mocks. About 68% is expected. The code therefore recovers a known acceleration, with error bars of the right size, when no stars are missing and the disc is steady.

## Checks

* **Dispersions:** 18.5 km/s for low-α stars and 38 km/s for high-α stars at ±400 pc. [Sun et al. (2025)](https://arxiv.org/abs/2504.18014) give 19.2 for the thin disc and 37.0 for the thick disc. Low-α stars reach 22 to 23 km/s at ±800 pc.
* **Velocity errors:** the RMS error in vertical velocity is 0.4 to 1.3 km/s. Leaving out its correction changes no estimate by more than 0.003.
* **Correlated errors:** the estimates were first made with Gaia’s errors treated as independent. [Including their correlations](../methods/first-pass-jeans.md#changed-after-the-result) changes no estimate or tilt value by more than 0.0001 in either tier, so no value of either on this page changes. This says nothing about fainter samples, where the errors are larger.
* **Purer sample (Tier 1):** the differences are −1.30 ± 1.04, 0.77 ± 0.79, 2.67 ± 0.77 and −0.02 ± 0.76. The odd window remains. Every Tier 1 star is also in Tier 2, so this is not an independent check.
* **The tiers differ for low-α stars.** At ±400 pc, their dispersion is about 22 km/s in Tier 1 and 18.5 in Tier 2. The choice of catalogue changes the mix of stars.

## What is not yet trusted

1. **Missing stars.** No correction is made for stars missed by Gaia or the red clump catalogue, or for dust. The [audit](count-audit.md) found losses of both kinds that change with height. A given loss with height affects high-α stars about four times as much, because the false acceleration grows as $\sigma^2$.
2. **The high-α numbers.** There are 8 to 12 times fewer stars than planned.
3. **Stars in the wrong population.** The share is [small, but may change with height](errors-and-selection.md#stars-in-the-wrong-population).
4. **Impurity in the red clump sample,** especially in Tier 2.
5. **The error bars.** They cover sampling noise only.
6. **One dimension.** Tilt, which couples radial and vertical motion, is left out ([Büdenbender et al. (2015)](https://arxiv.org/abs/1407.4808)). So are changes across the 1.5 kpc width of the sample. Both are [well below the noise here](#effects-left-out), but as large as the differences sought.
7. **Disequilibrium.** The method assumes a steady state, but the disc is disturbed ([Antoja et al. (2018)](https://arxiv.org/abs/1804.10196)). A disturbance of the size the study design expects is far below the noise here.
8. **Distances.** Each distance is the inverse of a parallax, with no allowance for the bias this causes ([Luri et al. (2018)](https://arxiv.org/abs/1804.09376)). The first-pass mock only tested a fixed 0.02 mas parallax error (1 to 4% at 0.5 to 2 kpc), well below the sample’s 10% cut (`MAX_PARALLAX_ERROR_FRACTION = 0.1`). A follow-up mock (`scripts/parallax_smearing_table.py`, 40 repeats of 300,000 stars, `jeans_central`) shows that at 5 to 8% fractional parallax error the pull bias stays around 1 to 3%, whereas right at 10% with the 10% cut applied it biases pulls low by 3.5 to 6.2% (low-α) and 7.4 to 10.8% (high-α), creating a false low-α minus high-α difference of +1.8 to +4.9%. For a fixed 0.05 mas error reaching 10% at 2 kpc, the 3D `parallax_error / parallax < 0.10` cut also trims stars at the far edge of the planar cylinder preferentially at high $|z|$, biasing pulls upward by 3 to 10% (low-α) and 15 to 35% (high-α). Testing the sensitivity of the real development-slice estimates to tightening the cut (e.g. to 5%) and comparing $1/\varpi$ against a Bayesian distance prior remains to be run on a local survey download.

## The weakest step

**The weakest step is the missing correction for stars that the catalogues miss at different heights.** Its size is only partly known, it can produce differences as large as the one at +400 pc, and it affects the two populations differently. More stars would shrink the error bars, but would not remove it.

The small number of high-α stars comes second. It sets the size of the error bars.

## How it was made

*The [tilt of the plane](#tilt-of-the-plane) was corrected later, so the present code gives the “after” values in that table. The commits below give the other numbers.*

*Every number in the results table, the mock table and the checks was regenerated from a fresh download on 27 December 2026, at commit `5b937b8`. Real stars: `scripts/first_pass_jeans.py --real`. Mock: the same script without `--real`, with random seed 1. [Getting started](../code/getting-started.md#sample-of-real-stars) has the commands.*

*The sizes of the [effects left out](#effects-left-out) are from `scripts/tilt_table.py`, run on 27 December 2026 at commit `8e7376f` on a fresh download that gave the same star counts and estimates.*

*The effect of correlated errors is from both scripts, run on 27 December 2026 at commit `6829f77` and with the code before it, on one fresh download.*

*The checks of extreme stars, missing stars, AspGap and direction were one-off calculations that are not in the package. The audit of dust, north and south is in `scripts/audit_counts.py`.*

*The choices were committed before any velocity of a real star was downloaded. That commit, `f4bae28`, is kept in [pull request 58](https://github.com/Joe-Heffer/dualgrav/pull/58/commits) and not in the main history.*

*An AI tool helped to write this draft and made these checks. That is [not independent review](../code/ai-use.md).*
