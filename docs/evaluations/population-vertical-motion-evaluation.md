# Vertical motion by population: evaluation of the literature search

26 December 2026. Evaluates an automated review of how mean vertical motion differs between stellar populations. Script: `claude/observed-breathing-check.py`.

## Verdict

The report is useful and open about its limits. Its main conclusion is safe to use: breathing by population is barely measured. Its table of bending and breathing by age should not be used as simulation input.

Two findings affect the plan:

1. **Most reported breathing is weaker than the plan assumes.** The plan quotes 4 to 8 km/s/kpc. The one measurement by age gives about 1 to 2.3 km/s/kpc, in a region chosen for its strong signal
2. **The 12 and 25 km/s populations do not match the usual splits.** Splitting by age gives roughly 16 and 21 km/s. Splitting by chemistry gives about 19 and 37 km/s

The project’s novelty is unaffected. The report found no study that uses differences in mean vertical velocity to test or correct vertical acceleration. It screened mostly on titles, so this is provisional.

## Checks on the report

| Claim in the report | Result |
|---|---|
| Zhou et al. (2026): differences of 1.48 ± 0.46 and 1.49 ± 0.52 km/s at 9 to 12 kpc | Confirmed. The paper does not analyse breathing |
| Ghosh et al. (2022): gradients of −1.61, −2.28 and −1.02 km/s/kpc for young, intermediate and old stars | Sizes confirmed. The sign is unclear: the extracted text gives positive values in one place and negative in another. Check the PDF |
| Young and intermediate stars differ by only 1.8σ in Ghosh et al. | Confirmed |
| Katz et al. (2018): breathing mostly below 1 km/s for giants within 800 pc | Confirmed |
| Sun et al. (2025): dispersions of 19.2 and 37.0 km/s for thin and thick discs | Confirmed (19.19 and 37.03) |
| Bennett and Bovy (2021): amplitude falls as dispersion rises, with little change in wavelength | Confirmed. This test has no self-gravity |
| Ding et al. (2021): amplitudes appear only in figures | Incomplete. The text gives breathing of about 5 km/s at 1 kpc height for 8 to 10 kpc, and 0 to 2 km/s for 10 to 15 kpc |
| Cheng et al. (2024): dispersion fits of 17.0 + 8.8\|z\| and 35.8 + 3.2\|z\| | Not confirmed. The extracted text gives no numbers |
| Dispersions of about 16 to 21 km/s by age | Not confirmed. The report read them from figures |

## The table derived from Sun et al. (2024)

The report digitised a figure and calculated bending and breathing for three age groups. Sun et al. do not analyse breathing. I would not use these values, for four reasons:

* **The uncertainties are too small.** They measure only the scatter between two to four neighbouring radial bins. Measurement, age, distance and solar motion errors are left out, as the report says
* **They disagree with Ding et al.** For stars near the Sun at about 1 kpc height, the table gives breathing of 1 km/s or less. Ding et al. give about 5 km/s, also from LAMOST giants
* **Azimuth is not controlled**, and bends and breathing vary with azimuth
* **The layer is thick.** It runs from 0.5 to 1.5 kpc, and populations fill it differently

The table does support one cautious statement. Bending looks similar between ages at 7 to 9 kpc, and may differ by 2 to 3 km/s at 9 to 11 kpc. If so, the outer disc is where averaging the two sides is most likely to leave a population difference.

## What weak breathing means for the test

The self-gravitating 1D model was run with breathing kicks of 1 and 2 km/s. Extra dispersions were added as massless tracers. Values are RMS over each time window. Errors are a share of the true acceleration, which is 1.31 km/s/Myr at 400 pc and 1.74 at 800 pc.

### Error against observed breathing

For most cases above the noise, the steady-state error is about 3 to 5% for each 1 km/s/kpc of breathing gradient measured in the same population. The ratio is nearly the same from 12 to 25 km/s.

| Source | Breathing gradient (km/s/kpc) | Implied error |
|---|---|---|
| Ghosh et al., by age | 1.0 to 2.3 | 3 to 12% |
| Ding et al., 8 to 10 kpc at 1 kpc height | about 5 | 15 to 25% |
| Quoted by Banik et al. | 4 to 8 | 12 to 40% |

This is a typical size only. The gradient and the error peak at different times, so one cannot be read from the other in a snapshot. It applies to a disc oscillating freely after a kick. Slow forcing by spiral arms gives smaller errors.

The plan’s second threshold concerns errors above 10%. At the lower gradients, few cases would reach it.

### Difference between populations

Results for a 2 km/s kick. At 100 to 300 Myr this gives gradients of 0.5 to 2.0 km/s/kpc for dispersions of 12 to 25 km/s. The last three columns give the precision needed per population for 3σ.

| Height (pc) | Time (Myr) | Difference, 12 and 25 | Difference, 16 and 21 | Difference, 19 and 37 | Need, 12 and 25 | Need, 16 and 21 | Need, 19 and 37 |
|---|---|---|---|---|---|---|---|
| 400 | 100 to 300 | 4.8% | 1.9% | 2.6% | 1.1% | 0.4% | 0.6% |
| 400 | 300 to 600 | 1.7% | 0.5% | 0.5% | 0.4% | 0.1% | 0.1% |
| 800 | 100 to 300 | 7.0% | 2.8% | 4.6% | 1.7% | 0.7% | 1.1% |
| 800 | 300 to 600 | 4.5% | 1.5% | 1.5% | 1.1% | 0.4% | 0.4% |

* **The pairs that are easy to select are less sensitive.** The signal is 1.5 to 3.4 times smaller for the chemical pair and 2.5 to 3.4 times smaller for the age pair
* **Greater height helps.** The signal at 800 pc is 1.5 to 3 times larger than at 400 pc
* **Cold stars supply the signal.** Populations near 12 km/s are likely to be young, which conflicts with the plan’s check on stars under 1.3 Gyr

Limits: one dimension, one shape of kick, no tilt, selection or star-count noise. With no kick, the numerical noise is up to 0.6% at 12 km/s and 0.1 to 0.5% for the differences. The 0.5% values at 400 pc are therefore approximate.

## What the project takes from this

Made in version 2.10 of the plan.

1. Widen the range of breathing strengths in Stage 1 to 1 to 8 km/s/kpc, matched to the gradient at the time of observation
2. Add realistic pairs of dispersions beside 12 and 25 km/s, and test 800 pc as well as 400 pc
3. Report how many held-out cases have an error above 10%, so that the second threshold is not judged on too few
4. Give every population the same disturbance when a run starts before it. The report recommends this, and the plan already does it
5. Use Zhou et al. as a check on 3D runs, by averaging the simulation over the same heights. It is not a breathing input

Not adopted: the table derived from Sun et al., and separate starting motions for each population.

## A measurement worth making

No study found reports bending and breathing by population with full uncertainties at matched radius, azimuth and height. Gaia with APOGEE or LAMOST could supply this. It would set the inputs for Stage 1 and could stand as a short paper. This is an option, and is not in the plan.

## What was checked

* **Read by automated extraction:** Zhou (2610.38235), Ghosh (2009.02343), Sun (2310.15408 and 2504.18014), Ding (2106.04158), Bennett and Bovy (2010.04165), Cheng (2309.17405), Katz (1804.09380) and Gaia Collaboration (2101.05811). The last three were long or lacked the numbers sought. Check figures against the PDFs before quoting them
* **Not checked:** the other papers in the report, and its digitised data, notes and search log, which were not supplied
* **Calculated here:** all results in “What weak breathing means for the test”
