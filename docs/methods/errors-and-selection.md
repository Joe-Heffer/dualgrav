# Errors and selection

How the project sizes velocity errors, selection effects and mixing between populations, for [issue 4](https://github.com/Joe-Heffer/dualgrav/issues/4). The [results](../results/errors-and-selection.md) are on their own page. The effects themselves are explained under [False signals](../study/false-signals.md).

**Everything on this page was fixed before the first run,** except where marked. What had been seen is [listed at the end](#what-had-been-seen).

## Velocity errors

A velocity error with variance $s^2$, the same at every height, raises $\sigma^2$ to $\sigma^2 + s^2$. The steady-state pull then rises by the share $s^2/\sigma^2$. The false difference between a colder and a hotter population is

$$
\frac{s_1^2}{\sigma_1^2} - \frac{s_2^2}{\sigma_2^2}
$$

as a share of the pull. The $s^2$ is a mean square, so it is larger than the square of the median error.

* **Three sources.** Each star’s vertical velocity error is split into the parts from radial velocity, proper motion and parallax. The correlations between Gaia’s errors make a fourth part, which can be negative. The parts add up to `vertical_velocity_variance`
* **DR3 stars:** the [first-pass sample](sample.md), Tier 2, by population and height window
* **DR4 stars:** giants in the [development slice](sample.md#the-development-slice) with the colour and brightness of the red clump, as defined in the [count audit](../results/count-audit.md#where-stars-are-lost), of 3,500 to 6,500 K and brighter than G_RVS = 12, 13 or 14, with the distance, height, RUWE and parallax error cuts of the first pass
* **Chemistry in DR4:** those stars that are also in the first-pass sample keep their population. The rest have none, so the false difference assumes the same errors in both populations
* **Not included:** errors in Gaia’s own error estimates, binaries, and the systematic error of the parallax zero point

No acceleration is calculated from DR4 velocities. The proper motions and radial velocities are used only to find the size of the errors.

## Star counts in DR4

The archive counts stars in the slice of 3,500 to 6,500 K with a valid radial velocity, in steps of G_RVS. The red clump stars among them are counted in two ways:

* **Candidates:** the colour and brightness limits above. Some are giants of other types
* **Tier 2 members:** candidates with the same Gaia identifier as a Tier 2 star. Identifiers can change between releases, so this is a lower limit

Candidates are counted with and without the volume of the first pass.

**Changed before any count had been seen, apart from archive speed tests on single degrees of longitude.** Tier 2 members were also to be counted outside the volume. The archive was stopping large jobs, so only stars inside the volume are downloaded.

## A third population

With three populations, a term proportional to $\sigma^2$ [can be fitted](../study/false-signals.md#testing-for-selection-effects-with-sigma2) with one estimate to spare.

**The choice:** split the low-α stars in two, by distance below the [dividing line](sample.md#the-line) in [α/M], at the median. The half nearer the line is the third population. High-α stars and the half further from the line are the other two.

* **Why:** at a given metallicity, [α/M] rises with age, and dispersion rises with age. So the half nearer the line should be hotter than the other half, and cooler than high-α stars. It is chosen by chemistry, not motion
* **An alternative for comparison:** a split at the median [M/H]. It is reported, and does not replace the choice whatever it shows
* **It is useful if** each half has at least 2,000 stars in each height window, which is the low-α minimum of the first pass, and its dispersion differs from those of both neighbours by at least three standard errors and by at least 10% in every window

Scatter in AspGap [α/M] moves stars across the median, which makes the halves more alike.

## Dispersions

The dispersion of each group in each window is the square root of the mean square velocity, after a linear mean flow in height is removed and the error variance is subtracted. Stars have the weights of the [Jeans estimate](first-pass-jeans.md). The error covers sampling noise only.

## Error against dispersion

This repeats the lost script `baseline-population-check.py`, whose settings were not recorded in full. For each population it combines, in the fixed potential:

| Part | Value |
|---|---|
| Dispersions | 8, 12, 16, 20, 25, 30, 37 and 45 km/s |
| Disturbance | The RMS error of `jeans_central` and of `least_squares` in a time window, on one side of the plane, after a uniform or breathing kick of 5 km/s |
| Heights | 200, 400 and 800 pc |
| Times | 0 to 100, 100 to 300, 300 to 600 and 600 to 1,000 Myr |
| Selection | A gradient of 10% per kpc that is not modelled |
| Tilt | 30% of the tilt term, for a velocity ellipsoid pointing at the Galactic centre, radial dispersion 1.7 times the vertical one, and the low-α [scale lengths](first-pass-jeans.md#tilt) |
| Noise | 1 million stars, with the [formula for star numbers](sample.md#reasons-for-the-cuts) for a window of 200 pc on each side |

Selection and tilt are added to each other, because both have a constant sign. Their sum is combined with the other two in quadrature.

* **Compared with the early figures:** at 400 pc, 600 to 1,000 Myr after a uniform kick, the best dispersion was 16 km/s with a total error of 0.035, against 0.073 at 25 km/s. A match is within 0.005. The early count of the best population in 24 cases is compared without a pass mark, because its heights are not known

## Selection, smoothing and the σ² fit

These port checks 4 to 6 of `archive/dual-species-diagnostic-checks.py`. The [early figures](../study/false-signals.md) are 0.064 and 0.015 km/s/Myr for a 10% per kpc gradient, shifts of −3.6%, −2.2%, +7.0% and +1.6% from smoothing, and errors of 0.17 for the four-population fit against 0.07 for 25 km/s alone. Each must be reproduced to its last quoted digit, plus the 0.002 km/s/Myr [limit on numerical error](convergence.md#the-limit).

## Purity of the sample

These checks belong to [issue 18](https://github.com/Joe-Heffer/dualgrav/issues/18) and [issue 80](https://github.com/Joe-Heffer/dualgrav/issues/80). They use APOGEE DR17 stars in the slice, matched by Gaia identifier to stars that pass every first-pass cut. The archive filters APOGEE by longitude, so nothing outside the slice is downloaded.

* **Wrong population:** the APOGEE [α/M] and [M/H] go through the same dividing line and gap. The table gives the share of AspGap low-α and high-α stars that APOGEE puts in the other population, by distance from the plane and by dust
* **Effect of leakage:** the leaked share is reported by height. A share that is constant with height does not bias a steady-state estimate of a mixture, but it dilutes a difference
* **Ages and masses:** from the DistMass catalogue in APOGEE DR17. “Young” means below 1.3 Gyr, the limit [discussed for the study](../study/data.md#very-young-stars)
* **Tier 1 against Tier 2:** low-α stars in Tier 1 are compared with those only in Tier 2 in dispersion, chemistry, colour, height and age. The Tier 2-only stars are then reweighted to the Tier 1 distribution in [M/H], [α/M] and height. If the dispersions then agree within two standard errors, the mix of chemistry and height is enough to explain the gap
* **APOGEE stars are not a random sample.** APOGEE chose its fields and targets, and AspGap was trained on APOGEE labels. Agreement between the two is therefore the best case. No cut is changed in response

## What had been seen

The first-pass sample, its counts, dispersions, estimates and velocity errors, the [count audit](../results/count-audit.md) and the early figures. No DR4 star, no APOGEE star, and no dispersion of any part of the low-α population had been looked at, apart from five test rows of DR4 magnitudes, temperatures and radial velocity errors used to check the archive. The total number of APOGEE rows in the slice was also known.
