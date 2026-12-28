# Errors and selection

Results of the checks set out under [methods](../methods/errors-and-selection.md), where every choice was fixed before the first run.

## Which population is best

This repeats the lost script `baseline-population-check.py` in the fixed potential, with [assumed selection and tilt errors](../methods/errors-and-selection.md#error-against-dispersion). Total errors are in km/s/Myr, with `jeans_central`, at 400 pc and 600 to 1,000 Myr after a uniform kick:

| Dispersion (km/s) | Disturbance | Selection and tilt | Star numbers | Total |
|---|---|---|---|---|
| 12 | 0.047 | 0.017 | 0.004 | 0.050 |
| 16 | 0.018 | 0.030 | 0.005 | **0.035** |
| 20 | 0.009 | 0.046 | 0.008 | 0.048 |
| 25 | 0.005 | 0.073 | 0.012 | 0.074 |
| 37 | 0.002 | 0.159 | 0.030 | 0.162 |

* **The early figures are reproduced.** They were 0.035 at 16 km/s and 0.073 at 25 km/s
* **The best dispersion falls as the disturbance ages.** Over two kicks and three heights it is 25 to 30 km/s in the first 100 Myr, and 12 to 20 km/s at 600 to 1,000 Myr
* **The hottest populations are never best.** This holds for 37 and 45 km/s in all 24 cases, with both estimators
* **The count of best cases differs from the early one.** For `jeans_central`, 25 km/s is best in 6 of 24 cases, a cooler population in 13 and a hotter one in 5. For least squares the numbers are 9, 14 and 1. The early count was 13, 8 and 3, for heights that were not recorded

The assumed selection and tilt errors decide where the balance falls. They are not measurements, so this does not choose a population for real data.

## The early figures for selection and smoothing

All 11 figures from checks 4 to 6 of the diagnostic script are reproduced within the tolerance fixed first.

| Quantity | Early | Package |
|---|---|---|
| False pull from 10% per kpc of selection, 12 km/s | 0.015 | 0.0147 |
| The same, 25 km/s | 0.064 | 0.0639 |
| Smoothing by 100 pc and 4 km/s, 12 km/s, at 400 and 800 pc | −3.6%, +7.0% | −3.59%, +7.00% |
| The same, 25 km/s | −2.2%, +1.6% | −2.21%, +1.63% |
| $\sigma^2$ fit to four populations, uniform kick | 0.17 | 0.173 |
| 25 km/s alone, uniform kick | 0.07 | 0.074 |
| False selection gradient from disequilibrium, per kpc | 14% | 14.3% |
| $\sigma^2$ fit to two populations, breathing kick | 0.180 | 0.180 |
| 25 km/s alone, breathing kick | 0.034 | 0.034 |

## Velocity errors of real stars

These are the errors in vertical velocity of stars in the development slice. The false pull is $s^2/\sigma^2$, with the [measured dispersions](#dispersions-and-a-third-population) and no correction for errors.

### Gaia DR3

| Height (pc) | Population | Stars | Median error (km/s) | RMS error (km/s) | Share from parallax | Share from radial velocity | False pull |
|---|---|---|---|---|---|---|---|
| −800 | Low-α | 2,298 | 0.54 | 0.89 | 76% | 23% | 0.15% |
| −800 | High-α | 858 | 0.89 | 1.27 | 96% | 4% | 0.11% |
| −400 | Low-α | 15,192 | 0.32 | 0.52 | 89% | 7% | 0.08% |
| −400 | High-α | 1,272 | 0.59 | 0.93 | 97% | 1% | 0.06% |
| +400 | Low-α | 20,053 | 0.23 | 0.37 | 74% | 19% | 0.04% |
| +400 | High-α | 1,283 | 0.35 | 0.58 | 94% | 4% | 0.02% |
| +800 | Low-α | 3,490 | 0.30 | 0.43 | 76% | 20% | 0.04% |
| +800 | High-α | 1,047 | 0.42 | 0.68 | 90% | 10% | 0.03% |

* **The false difference is below 0.04% in every window.** This is far below the 3 to 5% that the [study design](../study/data.md#precision-needed) aims to detect
* **Parallax is the largest source,** at 74 to 97% of the variance. Proper motion error gives at most 7%. An estimate that uses radial velocity errors alone is too small, by a factor of 2 to 9 in RMS

### Gaia DR4

The volume holds 62,896 red clump candidates brighter than G_RVS = 14. This table is for the limit of 13.

| Height (pc) | Candidates | Median error (km/s) | RMS error (km/s) | False difference, 12 and 25 km/s | 16 and 21 km/s | 19 and 37 km/s | Measured pair |
|---|---|---|---|---|---|---|---|
| −800 | 5,792 | 0.29 | 0.54 | 0.16% | 0.05% | 0.06% | 0.04% |
| −400 | 23,539 | 0.16 | 0.31 | 0.05% | 0.02% | 0.02% | 0.02% |
| +400 | 24,301 | 0.12 | 0.23 | 0.03% | 0.01% | 0.01% | 0.01% |
| +800 | 6,588 | 0.18 | 0.41 | 0.09% | 0.03% | 0.03% | 0.02% |

* **The magnitude limit makes almost no difference in this volume.** Limits of 12, 13 and 14 give 60,728, 62,769 and 62,896 candidates. No false difference changes by more than 0.003 percentage points
* **The largest false difference is 0.17%.** It uses the errors of the high-α stars at −800 pc with the 12 and 25 km/s pair
* **DR4 halves the DR3 errors.** For the same stars, the RMS falls by a factor of 1.7 to 2.2
* **A few stars set the RMS.** At +800 pc, 70% of the candidates’ variance comes from radial velocities, although the median error is small

These figures hold for red clump stars in the [volume of the first pass](../methods/sample.md). Fainter or more distant samples have larger errors. The median radial velocity error of candidates in the whole slice is 0.27, 0.50, 1.1 and 2.6 km/s at G_RVS = 11, 12, 13 and 14. This is about two thirds of the figures [read for all stars of 3,500 to 6,500 K](../study/false-signals.md#gaia-dr4-velocity-errors).

## Star counts in Gaia DR4

Stars of 3,500 to 6,500 K with a valid radial velocity, at longitudes 60° to 120°:

| Brighter than G_RVS | All stars | Red clump candidates | Tier 2 members | Candidates in the volume | Tier 2 members in the volume |
|---|---|---|---|---|---|
| 12 | 823,124 | 164,181 | 107,771 | 60,728 | 39,421 |
| 13 | 1,997,618 | 308,435 | 196,763 | 62,769 | 40,743 |
| 14 | 4,530,710 | 471,033 | 272,822 | 62,896 | 40,789 |

* **A fainter limit adds stars outside the volume,** and almost none inside it. The volume columns also have the RUWE and parallax error cuts
* **These are not counts for the whole sky.** The slice is one sixth of the longitudes, and the number of stars varies with longitude
* **Candidates are too many and members too few.** Candidates include other giants. Of the first-pass stars, 72 to 81% of low-α and 87 to 89% of high-α ones are among the DR4 candidates. The colour limits remove 7 to 17%. Temperature, a missing velocity and changed identifiers could remove the rest, and were not separated

## Dispersions and a third population

Dispersions in km/s, Tier 2, after errors are removed. The two halves are split at the median [α/M] distance from the dividing line.

| Height (pc) | All low-α | Half far from the line | Half near the line | High-α | Passes |
|---|---|---|---|---|---|
| −800 | 22.9 ± 0.5 | 23.3 ± 1.4 (545 stars) | 22.8 ± 0.6 (1,753) | 37.5 ± 1.2 | No |
| −400 | 18.4 ± 0.2 | 15.6 ± 0.2 (7,825) | 20.8 ± 0.2 (7,367) | 38.1 ± 0.9 | Yes |
| +400 | 18.8 ± 0.1 | 16.1 ± 0.2 (11,367) | 21.5 ± 0.2 (8,686) | 38.5 ± 0.9 | Yes |
| +800 | 22.2 ± 0.4 | 20.9 ± 0.8 (1,053) | 22.6 ± 0.5 (2,437) | 36.9 ± 0.9 | No |

* **The third population fails the test fixed first,** which had to be passed in every window. It is usable at ±400 pc only. At ±800 pc the two halves have the same dispersion within the errors, and one of them is too small
* **The alternative also fails.** A split at the median [M/H] gives 16.3 and 20.5 km/s at −400 pc, and 16.7 and 20.6 at +400. At ±800 pc the halves differ more, at 18.9 and 25.1, and 19.5 and 23.8. They fail there on star numbers, with 923 to 2,068 stars
* **So a $\sigma^2$ fit with one estimate to spare is possible at ±400 pc only,** with these stars. More stars could change the verdict for the [M/H] split. That would need a new test, because this result has been seen
* **The measured pair is close to the assumed 19 and 37 km/s near the plane.** At ±800 pc it is nearer 22 and 37

## Purity of the sample

These checks cover [issue 18](https://github.com/Joe-Heffer/dualgrav/issues/18) and [issue 80](https://github.com/Joe-Heffer/dualgrav/issues/80). No cut was changed in response.

### Stars in the wrong population

APOGEE has good chemistry for 854 low-α and 211 high-α stars of Tier 2 that pass every cut. The table gives the number that APOGEE puts in the other population.

| Distance from the plane (pc) | Low-α stars checked | High-α by APOGEE | High-α stars checked | Low-α by APOGEE |
|---|---|---|---|---|
| 200 to 400 | 304 | 1 (0.3%) | 13 | 3 |
| 400 to 600 | 165 | 2 (1.2%) | 26 | 2 |
| 600 to 800 | 163 | 4 (2.5%) | 37 | 3 |
| 800 to 1,200 | 222 | 6 (2.7%) | 135 | 2 (1.5%) |
| All | 854 | 13 (1.5 ± 0.4%) | 211 | 10 (4.7 ± 1.5%) |

Another 27 of the low-α and 33 of the high-α stars fall in the gap between the populations by APOGEE.

* **Few low-α stars are in the wrong population,** at any height sampled. Near the plane the high-α share is larger, from very few stars
* **The share changes with height.** It rises for low-α stars and falls for high-α stars. High-α stars become more common away from the plane, so some change is expected even if AspGap makes mistakes at a constant rate. There are too few stars to say whether the rate changes too
* **Dust could not be tested.** Only one high-α star with APOGEE chemistry lies in a cell with A_Ks above 0.08
* **This is the best case.** AspGap was trained on APOGEE labels, and may have been trained on some of these stars

### Star type and age

| Tier 2 stars | Distance from the plane (pc) | With APOGEE | Red clump by gravity | Median age (Gyr) | Below 1.3 Gyr |
|---|---|---|---|---|---|
| Low-α | 200 to 600 | 469 | 96% | 3.9 | 3.8 ± 0.9% |
| Low-α | 600 to 1,200 | 385 | 98% | 5.5 | 2.1 ± 0.7% |
| High-α | 200 to 600 | 39 | 87% | 8.9 | None |
| High-α | 600 to 1,200 | 172 | 91% | 8.6 | None |

* **“Red clump by gravity”** uses equations 2 and 3 of [Bovy et al. (2014)](https://arxiv.org/abs/1405.1032), made for an earlier APOGEE scale. The paper estimates that 23% of stars chosen this way are ordinary giants, unless a further cut is made. That cut is not made here, so the true purity is lower
* **Young stars are present, but few.** The same paper says that stars are old enough to be in the compact red clump at roughly 1.5 Gyr. The ages come from a model of APOGEE spectra, and their errors are not included
* **In Tier 1 the red clump share is 96 to 99%,** and one low-α star of 328 is below 1.3 Gyr

### Why low-α stars are hotter in Tier 1

Low-α stars in Tier 1 are compared with low-α stars that are only in Tier 2. “Matched” means that the second group is reweighted to the [M/H], [α/M] and height of the first. Matched values leave out stars with no counterpart and use equal weights in height, so both columns change.

| Height (pc) | Tier 1 (km/s) | Tier 2 only (km/s) | Tier 1, matched | Tier 2 only, matched | Gap left, in standard errors |
|---|---|---|---|---|---|
| −800 | 24.0 ± 0.8 | 21.8 ± 0.8 | 24.3 ± 0.7 | 25.2 ± 1.2 | −0.6 |
| −400 | 21.4 ± 0.3 | 16.7 ± 0.2 | 21.7 ± 0.3 | 20.9 ± 0.5 | 1.3 |
| +400 | 22.4 ± 0.3 | 17.5 ± 0.2 | 22.6 ± 0.3 | 20.6 ± 0.3 | **4.9** |
| +800 | 23.9 ± 0.7 | 20.6 ± 0.4 | 23.4 ± 0.6 | 23.6 ± 1.0 | −0.2 |

* **Most of the gap is a different mix of stars.** Tier 1 holds more low-α stars of low metallicity, with [α/M] higher by about 0.035 dex near the plane. Such stars are older and hotter. Matching the mix is enough by the rule fixed first, in three of four windows
* **At +400 pc, 2.0 of the 4.9 km/s is left.** The Tier 2-only stars there have twice the dust (median A_Ks of 0.08 against 0.03) and are redder. More of them are below 1.3 Gyr (6 ± 2% against 2 ± 2%), and fewer pass the gravity test (93% against 98%). Young stars and errors in chemistry behind dust could both contribute. These data do not separate them
* **The pulls differ by more than noise in two windows.** Towards the plane they are 1.59 ± 0.13 and 1.29 ± 0.06 km/s/Myr at −400 pc, and 1.18 ± 0.14 and 1.54 ± 0.06 at +400 pc. The signs are opposite, so this is not one effect of population. Both are 2.2 to 2.4 standard errors
* **So the low-α dispersion depends on the catalogue.** At ±400 pc it is 18.4 to 18.8 km/s in Tier 2 and 21.4 to 22.4 km/s in Tier 1. Quote the tier with any dispersion

### Checks that were already done

* **Repeating the analysis with Tier 1** is on the [first pass page](first-pass.md#checks)
* **Missing stars against height** are in the [count audit](count-audit.md#where-stars-are-lost). Tier 2 keeps 68 to 75% of the parent stars with little change with height. Tier 1 keeps a share that rises steeply with height

## Limits

* All real stars are from one sixth of the longitudes
* Gaia’s own error estimates are assumed to be right. Binaries and the error in the parallax zero point are left out
* The error bars on dispersions cover sampling noise only. The dispersions are not corrected for missing stars or for stars in the wrong population
* The DR4 population labels come from DR3 chemistry

## How it was made

Commit `2fdf234`, with no uncommitted changes. No random numbers are used.

```sh
uv run python scripts/errors_table.py
uv run python scripts/errors_table.py --real
uv run python scripts/purity_table.py
```

The data come from `scripts/fetch_development_slice.py`, with no option and then with `--velocities`, `--parent`, `--dr4` and `--apogee`. The number of DR4 rows matches the archive’s own count.

Three figures came from a separate check on the same data, which is not in the repository: the comparison of DR3 and DR4 errors for the same stars, the shares of first-pass stars found in DR4, and the median radial velocity errors within 0.1 of each magnitude.
