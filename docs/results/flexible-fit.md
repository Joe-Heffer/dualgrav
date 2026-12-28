# Flexible full-height fit

Can an estimate that allows several dispersions, or a wider choice of stars, make the real comparison precise enough? The [method and pass marks](../methods/flexible-fit.md) were fixed first. The estimators were tested on simulated stars. The star counts come from Gaia DR4, in the development slice.

**The new fit removes one large bias, but fails five of its six marks.** `jeans_central` stays the main estimator.

* **Mixed dispersions no longer matter without noise.** The mixture fit has a false difference of at most 0.3% there, against 3 to 9.5% for the fit with one scale
* **The assumed shape of the potential now limits it.** With a scale height of 400 pc in place of 250, the false difference is up to 4.2%
* **Noise adds a bias of its own.** For isothermal high-α stars, the mean result moves from −0.4% to −1.5% at the first-pass numbers
* **It needs as many stars as before.** That is 112,000 high-α stars for a 1% error, or up to 156,000 if the population is a mixture
* **There may be enough giants, but not enough red clump stars.** Giants to 3 kpc are estimated at 145,000 high-α stars outside the slice. More stars would not reduce the bias from the shape

## Pass marks for the mixture fit

| Mark | Limit | Result | Met |
|---|---|---|---|
| 1. Largest offset from the noise-free value | 4 standard errors | **6.0** | No |
| 1. Error bar against scatter | 10% | **12%** | No |
| 2a. False difference, mixed dispersions | 1% | 0.3% | Yes |
| 2b. False difference, wrong shape | 1% | **4.2%** | No |
| 3. Error on the difference, five times the stars | 1% | **2.1%** | No |
| 4. Smallest share of the signal kept | 50% | **47%** | No |

No other estimator passes every mark either. Smooth Jeans, 3 and 2, passes marks 1, 2a and 4.

Mark 3 was [expected to fail](../methods/flexible-fit.md#pass-marks). Mark 4 fails narrowly, as it did for the fit with one scale.

## Bias from noise

Mean strength of the isothermal high-α population in the mocks, against its true value, for the mixture fit. The error on each mean is 0.23% at the first-pass numbers and 0.10% with five times the stars.

| Stars | Without noise | Mean of 400 mocks | Offset in standard errors |
|---|---|---|---|
| First pass | −0.4% | −1.5% | −4.8 |
| Five times | −0.4% | −1.0% | −6.0 |

* **The false difference grows with it.** Low-α stars barely move, so the mean false difference is 1.4% at the first-pass numbers and 0.9% with five times the stars. Mark 2a uses results without noise, so it does not show this
* **A likely cause is that shares cannot be negative.** Noise can then only widen a population that has one dispersion. This explanation was not tested
* **The other cases stay within the limit.** The largest offset is 2.8 standard errors, for high-α stars in the wrong population case
* **The error bars are safe but too large.** In the worst case they are 12% wider than the scatter. In no case are they narrower by more than 3%

## Bias in a steady state

False low-α minus high-α difference without noise, as a percentage of the true acceleration. Where a cell has two values, they are at 400 and 800 pc.

| Case | Mixture fit | Smooth Jeans, 2 and 1 | Smooth Jeans, 3 and 2 | Fit, one scale | Wide Jeans |
|---|---|---|---|---|---|
| Isothermal | 0.3 | 0.8 | 0.5 | 0.0 | 0.0 |
| Dispersion rises with height | 0.0 | −1.1 | −0.4 | −7.5 | 0.0 |
| Wrong population | 0.0 | −0.1 | 0.7 | −9.5 | 0.0 |
| Broad | 0.0 | −1.0 | −0.4 | −3.1 | 0.0 |
| Assumed scale height 150 pc | −1.4, −1.3 | −3.5, −3.3 | −3.8, −3.6 | −1.9, −1.8 | −2.5, −2.4 |
| Assumed scale height 400 pc | 3.7, 4.2 | 7.0, 8.1 | 6.8, 7.8 | 3.2, 3.7 | 4.2, 4.9 |

* **The small false difference in the isothermal case** probably comes from the mixture’s fixed steps in dispersion, which do not land exactly on the true value
* **The smooth Jeans estimates are worse** than the mixture fit in every case. Their polynomials do not follow the true curves
* **Every case is a mixture of isothermal parts,** which suits the mixture fit. Other steady populations were not tested
* **The wrong shapes are large errors.** Both are far from the true 250 pc

## Precision

Standard errors, as a percentage of the true acceleration, for isothermal populations.

| Estimator | Low-α, first pass | High-α, first pass | Difference, five times the stars | High-α stars needed for 1% |
|---|---|---|---|---|
| Mixture fit | 0.9 | 4.6 | 2.1 | 112,000 |
| Fit, one scale | 0.9 | 4.6 | 2.1 | 111,000 |
| Wide Jeans | 1.0 | 7.2 | 3.2 | 268,000 |
| Smooth Jeans, 2 and 1 | 1.3 | 7.2 | 3.3 | 276,000 |
| Smooth Jeans, 3 and 2 | 1.6 | 9.0 | 4.1 | 431,000 |

The mixture fit needs 134,000 high-α stars in the wrong population case, 145,000 if the dispersion rises with height, and 156,000 in the broad case.

## How much of the signal survives

RMS low-α minus high-α difference after a breathing kick of 5 km/s with self-gravity, as a percentage of the acceleration.

| Time (Myr) | Mixture fit | Share of the signal at 400 pc | Share at 800 pc |
|---|---|---|---|
| 100 to 300 | 9.0 | 111% | 72% |
| 300 to 600 | 2.4 | 357% | 47% |

The signal is smaller at 400 pc than at 800 pc. One strength for all heights falls between them, so a share above 100% is not a gain. At 300 to 600 Myr, the difference is only 1.2 times its error with five times the stars.

After a uniform kick with self-gravity, the mixture fit shows a difference of 7 to 8% that comes from the moved mid-plane, like the [fit with one scale](full-height-fit.md#uniform-kicks). Every Jeans estimate stays below 1%.

## Other stars in Gaia DR4

Estimated high-α stars outside the slice. This takes the red clump share of high-α stars for every type, and five times the counts in the slice. Bold values reach the 112,000 needed.

| Stars | G_RVS below | To 2 kpc | To 3 kpc | To 4 kpc |
|---|---|---|---|---|
| Red clump | 13 | 27,000 | 61,000 | 93,000 |
| Red clump | 14 | 27,000 | 62,000 | 101,000 |
| All giants | 13 | 74,000 | **145,000** | **210,000** |
| All giants | 14 | 77,000 | **176,000** | **277,000** |
| Giants and subgiants | 13 | **126,000** | **197,000** | **262,000** |
| Giants and subgiants | 14 | **256,000** | **382,000** | **484,000** |
| All types | 13 | **145,000** | **216,000** | **281,000** |
| All types | 14 | **436,000** | **563,000** | **665,000** |

* **These are rough estimates.** Stars are denser towards the Galactic centre, which would raise them. Thicker dust there would lower them, and so would stars without a usable abundance
* **A larger volume brings new problems.** The pull changes across it, and so does the mix of stars. The [mean radii](first-pass.md#different-mean-radii) of the two populations can differ more
* **Giants to 3 kpc have the numbers only if the population is close to isothermal.** In the broad case the fit needs 156,000

## What this means for real data

* **A 1% comparison is not shown to be possible.** Star numbers alone might allow it with giants. The shape of the potential would then have to be known, or fitted, well enough to keep its false difference below 1%. That was not tested
* **With red clump stars to 2 kpc, a realistic error is about 2%.** With 27,000 to 30,000 high-α stars, the mixture fit has a random error of about 2%, so a $3\sigma$ detection needs a difference of about 6%. Biases from the shape and from noise are extra
* **A strong and recent kick could give a difference that large.** The 5 km/s breathing kick gives 9% at 100 to 300 Myr, and 2.4% after that

## What this does not show

* The mocks have one dimension, perfect measurements and no missing stars
* Combining many locations was not tried
* The high-α share was measured for red clump stars only, and may differ for other types and distances
* The numbers needed come from the scatter of simulated samples of the first-pass size, scaled to larger samples

## How it was run

Default settings of `scripts/flexible_fit_table.py`, random seed 2 and 400 repeats, at commit `74ac545`. The computer’s time limit stopped the first attempt at the mocks. They were then run one case at a time and saved, with the same functions, seeds and settings. The [method page](../methods/flexible-fit.md#what-had-been-seen) lists two changes to the solver, and what had been seen before each.
