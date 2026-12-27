# First pass: real stars

!!! warning "Draft. This is not a measurement of gravity"

    The estimates below do not allow for missing stars, dust or stars in the wrong population. They test the chain from data to result.

The first pass runs the whole method once, on a small sample, to find its weakest step. It estimates the vertical acceleration from low-α and high-α red clump stars in the [development slice](specs/development-slice.md), and compares the two.

## Result

![Estimated pull towards the plane from low-α and high-α stars in four height windows, beside the difference between them](figures/explain_first_pass.png)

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
* **The test is too weak for its purpose.** The [plan](plan/data.md#precision-needed) expects differences of a few per cent of the acceleration. The errors on the differences are 0.61 to 0.79, 40 to 50% of it.

The other form, `jeans_raw`, gives differences of −1.39, 0.25, 1.95 and 0.18, in the same order.

## What drives the odd window

This was examined after the result was seen, so it is exploratory. It does not change any estimate.

The Jeans estimate depends mostly on how fast stars thin out with height. At +400 pc, high-α stars do not thin out. Counts in steps of 100 pc, moving away from the plane, are 313, 323, 293 and 354.

* **The star counts cause it.** If every star is given the same dispersion, the pull is still −0.41.
* **A few extreme stars do not.** In a one-off check, removing the fastest 2% or 5% of stars gave −0.20 and −0.48.
* **Missing stars could be enough.** To bring the high-α estimate up to the low-α one, about 12% of stars would have to be missing for each 100 pc nearer the plane, beyond any loss at the far edge. Dust, crowding or the catalogues could do this, and none has been measured.
* **Chance is also possible.** The cause is not known.

## Does the code work?

Mock stars with a known acceleration went through the same code, 400 times. Each mock had as many stars in each window as the real sample. The [specification](specs/first-pass-jeans.md) sets out the pass marks, which were fixed first.

| Mock | Largest average error, low-α | Largest average error, high-α | Pass marks met |
|---|---|---|---|
| Perfect measurements | 0.003 | 0.037 | 16 of 16 |
| With measurement errors | 0.008 | 0.065 | 16 of 16 |

Each estimate came within its own standard error of the truth in 65 to 75% of mocks. About 68% is expected. The code therefore recovers a known acceleration, with error bars of the right size, when no stars are missing and the disc is steady.

## Checks

* **Dispersions:** 18.5 km/s for low-α stars and 38 km/s for high-α stars at ±400 pc. The [plan](plan/data.md#velocity-dispersion) quotes about 19 and 37. Low-α stars reach 22 to 23 km/s at ±800 pc.
* **Velocity errors:** the RMS error in vertical velocity is 0.4 to 1.3 km/s. Leaving out its correction changes no estimate by more than 0.003.
* **Purer sample (Tier 1):** the differences are −1.30 ± 1.04, 0.77 ± 0.79, 2.67 ± 0.77 and −0.02 ± 0.76. The odd window remains. Every Tier 1 star is also in Tier 2, so this is not an independent check.
* **The tiers differ for low-α stars.** At ±400 pc, their dispersion is about 22 km/s in Tier 1 and 18.5 in Tier 2. The choice of catalogue changes the mix of stars.

## What is not yet trusted

1. **Missing stars.** No correction is made for stars missed by Gaia, the red clump catalogue or AspGap, or for dust. A given loss with height affects high-α stars about four times as much, because the false acceleration grows as $\sigma^2$.
2. **The high-α numbers.** There are 8 to 12 times fewer stars than planned.
3. **Stars in the wrong population.** The share is [not measured](https://github.com/Joe-Heffer/dualgrav/issues/18), and may change with height.
4. **Impurity in the red clump sample,** especially in Tier 2.
5. **The error bars.** They cover sampling noise only.
6. **One dimension.** Tilt, which couples radial and vertical motion, is left out. So are changes across the 1.5 kpc width of the sample.
7. **Disequilibrium.** The method assumes a steady state. A disturbance of the size the plan expects is far below the noise here.
8. **Distances.** Each distance is the inverse of a parallax, with no allowance for the bias this causes. The mock suggests that it is small.

## The weakest step

**The weakest step is the missing correction for stars that the catalogues miss at different heights.** Its size is unknown, it can produce differences as large as the one at +400 pc, and it affects the two populations differently. More stars would shrink the error bars, but would not remove it.

The small number of high-α stars comes second. It sets the size of the error bars.

## How it was made

*Real stars: `scripts/first_pass_jeans.py --real` at commit `4a31dc2`. Mock: the same script without `--real`, at commit `f4bae28`, with random seed 1. The choices were committed in `f4bae28` before any velocity of a real star was downloaded. [Getting started](getting-started.md#sample-of-real-stars) has the commands.*
