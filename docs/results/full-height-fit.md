# Full-height fit

This page reports whether using all heights from 200 to 1,200 pc at once can measure the acceleration well enough to compare two populations. The [method and pass marks](../methods/full-height-fit.md) were fixed first. Everything here is simulated, except the star counts.

**It does not reach the target.** `jeans_central` stays the main estimator.

* **It is much more precise, but not enough.** With five times the first-pass stars, the error on the low-α minus high-α difference is 2.1% of the acceleration. The target is 1%
* **It needs about four times more high-α stars than there are.** That is 111,000, against an estimated 26,000 to 30,000 outside the slice
* **It is biased by things that real populations do.** A dispersion that rises with height, or a few stars in the wrong population, makes a false difference of 7 to 9%
* **A wide Jeans estimate avoids those two biases,** but is less precise and still needs the shape of the potential

## Pass marks

| Mark | Limit | Fit, one scale | Fit, disc and halo | Wide Jeans | Windowed Jeans |
|---|---|---|---|---|---|
| 1. Largest offset from the noise-free value | 4 standard errors | 2.1 | 3.0 | 2.2 | 3.9 |
| 1. Error bar against scatter | 10% | 5% | 5% | 4% | 7% |
| 2. Largest false difference | 1% | **9.5%** | **23%** | **4.9%** | 0.02% |
| 3. Error on the difference, five times the stars | 1% | **2.1%** | **4.7%** | **3.2%** | **12.6%** |
| 4. Smallest share of the signal kept | 50% | **47%** | 76% | **32%** | 100% |

Bold values fail. The decision rests on the fit with one scale, which fails marks 2, 3 and 4. No estimator passes all of them.

* Mark 4 is a narrow failure. A run with finer settings gives 46%, so it is not caused by the grid
* The 3.9 for windowed Jeans comes from the 10 pc height step of the smooth model, which shifts its noise-free value by 0.1%. With a 2.5 pc step the shift is under 0.01%

## Precision

Standard errors for isothermal populations, as a percentage of the true acceleration. Windowed Jeans averages the two sides.

| Estimator | Height (pc) | Low-α, first pass | High-α, first pass | Difference, first pass | Difference, five times | High-α stars needed for 1% |
|---|---|---|---|---|---|---|
| Fit, one scale | All | 0.9 | 4.6 | 4.7 | 2.1 | 111,000 |
| Wide Jeans | All | 1.0 | 7.2 | 7.2 | 3.2 | 268,000 |
| Fit, disc and halo | 400 | 1.2 | 10.5 | 10.6 | 4.7 | 571,000 |
| Fit, disc and halo | 800 | 1.4 | 6.0 | 6.2 | 2.8 | 194,000 |
| Windowed Jeans | 400 | 2.2 | 26.6 | 26.7 | 11.9 | 3,600,000 |
| Windowed Jeans | 800 | 4.5 | 27.8 | 28.2 | 12.6 | 4,100,000 |

* **The rough estimate in [issue 78](https://github.com/Joe-Heffer/dualgrav/issues/78) was right:** a 5% high-α error, and about 115,000 stars
* **No unbiased estimate can beat the first row** under the same assumptions, because the fit reaches the smallest possible error for an isothermal population
* The last column keeps the ratio of low-α to high-α stars. High-α stars set almost all of the error

## Bias in a steady state

False low-α minus high-α difference, as a percentage of the true acceleration. It should be zero. Where a cell has two values, they are at 400 and 800 pc.

| Case | Fit, one scale | Fit, disc and halo | Wide Jeans | Windowed Jeans |
|---|---|---|---|---|
| Isothermal | 0.0 | 0.0 | 0.0 | 0.0 |
| Dispersion rises with height | −7.5 | −1.4, −22.7 | 0.0 | 0.0 |
| Wrong population | −9.5 | −23.5, −3.9 | 0.0 | 0.0 |
| Assumed scale height 150 pc | −1.9, −1.8 | −1.3, 1.3 | −2.5, −2.4 | Not assumed |
| Assumed scale height 400 pc | 3.2, 3.7 | 2.1, −1.5 | 4.2, 4.9 | Not assumed |

* **The fits read a mixture of dispersions as stronger gravity.** With a rising dispersion, the one-scale fit is 8% too high for low-α stars and 15% for high-α stars. These errors are larger than the signal
* **Jeans estimates are not affected by either mixture,** because a mixture of steady populations is still steady. This holds only if the share of stars in the wrong population depends on energy alone. If it depended on height through dust, for example, it would bias them too
* **A wrong shape makes a false difference,** because the two populations weight heights differently. The scale heights tried are far from the true 250 pc, so these are large errors in shape

## How much of the signal survives

RMS low-α minus high-α difference after a breathing kick with self-gravity, as a percentage of the acceleration. The second number is the difference divided by its standard error, with five times the first-pass stars.

| Kick | Time (Myr) | Fit, one scale | Wide Jeans | Windowed Jeans, 400 pc | Windowed Jeans, 800 pc |
|---|---|---|---|---|---|
| 5 km/s | 100 to 300 | 7.7 (3.7) | 9.7 (3.0) | 7.7 (0.6) | 12.2 (1.0) |
| 5 km/s | 300 to 600 | 2.3 (1.1) | 1.6 (0.5) | 0.8 (0.1) | 5.0 (0.4) |
| 2 km/s | 100 to 300 | 3.1 (1.5) | 3.9 (1.2) | 3.1 (0.3) | 4.9 (0.4) |
| 2 km/s | 300 to 600 | 1.0 (0.5) | 0.6 (0.2) | 0.3 (0.03) | 2.0 (0.2) |

* **At 400 pc the signal is not smoothed away.** At 800 pc, the fit keeps 63% of it at 100 to 300 Myr and 47% at 300 to 600 Myr
* **The fit has the best ratio of signal to noise,** by a factor of 3 to 18 over windowed Jeans. Only a strong and recent kick passes 3
* **The false differences above are as large as the signal.** The ratio in brackets therefore overstates what the fit could detect in real data
* **Finer settings change little.** The 5 km/s values move by up to 0.4 at 100 to 300 Myr and 0.2 at 300 to 600 Myr. Part of this is from the finer run’s longer gap between snapshots, 20 Myr against 10

In the fixed potential, the fit keeps 40% of the 800 pc signal at 100 to 300 Myr after a 5 km/s breathing kick. It keeps more than all of it at 300 to 600 Myr, when little signal is left (0.8% or less).

### Uniform kicks

| Potential | Time (Myr) | Fit, one scale | Wide Jeans | Windowed Jeans, 400 pc | Windowed Jeans, 800 pc |
|---|---|---|---|---|---|
| Fixed | 100 to 300 | 1.2 | 1.6 | 1.9 | 2.9 |
| Self-gravity | 100 to 300 | 7.6 | 0.2 | 0.5 | 0.1 |

**With self-gravity, the fit shows a difference that is not useful.** The disc swings up to about 235 pc through the halo as one body. The fit assumes that the acceleration is centred on z = 0, so a moved mid-plane looks like a population difference. An observer would measure heights from the disc’s own mid-plane, which should remove most of this. That was not tested. Both Jeans estimates are averaged over the two sides, and do not have the problem. The [mid-plane of the real sample](count-audit.md#north-and-south) is uncertain.

## High-α stars outside the slice

Scaled from the 5,114 in the slice, with no data downloaded.

| Density towards the Galactic centre | High-α stars outside |
|---|---|
| Uniform | 25,600 |
| Scale length 3.5 kpc | 27,200 |
| Scale length 2 kpc | 30,000 |

With 30,000 stars, the one-scale fit would have an error of 1.9% on the difference, so $3\sigma$ needs a difference of about 6%. Dust towards the Galactic centre is likely to be thicker than in the slice, and would lower these counts.

Gaia DR4 may not help much inside the same volume. The [count audit](count-audit.md#where-stars-are-lost) found that nearly every giant there already has a radial velocity in DR3. More stars would have to come from a larger volume, or from a wider choice of star types. Both were [counted later](flexible-fit.md#other-stars-in-gaia-dr4).

## What this does not show

* The mocks have one dimension, perfect measurements and no missing stars. Tilt, dust and selection would add errors to every estimator
* The best case uses the true shape of the potential, which is not known for the Galaxy
* The shares in the mixtures and in the wrong population are assumptions
* A fit that allows several dispersions in each population was not tried here. It was [tested later](flexible-fit.md)
* Combining many locations was not tried

## What had been seen

No pass mark, case or estimator was changed after the first run. While the script was being written, the steady results were seen before the kicked ones. The self-gravity grid was then made coarser, and the time step of the kicked mocks longer, because the first version was too slow. The check with finer settings was made after the full run, for the 5 km/s breathing kick only. It is not in the script.

The wide Jeans estimate was changed after these results were seen. It used to weight each side of the plane by its stars, and now [gives the two sides equal weight](https://github.com/Joe-Heffer/dualgrav/issues/123). The whole script was then run again. Only the wide Jeans values after a uniform kick changed, from 1.5 to 1.6 in the fixed potential and from 8.6 to 0.2 with self-gravity. No pass mark changed its result.

*Run at commit `db78e1e` with the default settings of `scripts/full_height_table.py`, random seed 1 and 400 repeats.*
