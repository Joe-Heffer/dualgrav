# Is the hottest population the right baseline?

26 December 2026. Script: `claude/baseline-population-check.py`.

## Verdict

Not as a fixed rule. The hottest population usually has the smallest disequilibrium error in the toy model. It also suffers most from selection and tilt errors, which grow as σ². With moderate values for these, the best dispersion is usually 16 to 25 km/s, and the hottest population tested (45 km/s) is never best.

The plan now uses the **best single population**, chosen on training simulations for each method and height. The 25 km/s population stays as a fixed reference.

The FIRE-2 result supports caution about hot stars. It does not show that cool stars are better for this project.

## What the FIRE-2 paper shows

[Oeur et al. (2025)](https://arxiv.org/abs/2505.05590) tested Orbital Torus Imaging (OTI) in 16 regions of one simulated galaxy, m12i.

* **It compared regions, not populations.** Regions with older stars and larger scale heights gave worse results. The authors did not split the stars within a region and rerun the method
* **The evidence is modest.** The correlation between the fraction of old stars and χ² is 0.56. With 16 independent regions, that gives p ≈ 0.02 and a 95% range of 0.09 to 0.83 (calculated here). Several properties were examined, which weakens it further
* **Other causes are possible.** Age correlates with scale height (0.66). Low surface density also goes with poor results (−0.49, p ≈ 0.05)
* **χ² mixes bias with the size of the error bars.** A higher value need not mean a larger error in acceleration
* **The proposed cause is orbital.** Older stars have more eccentric orbits, so vertical and radial motion no longer separate cleanly. The galaxy was quiet, so this says little about a recent disturbance
* **Jeans estimates were not tested in this way**

Coupling between radial and vertical motion also affects Jeans estimates, through the tilt term. The 1D toy model leaves it out, so the toy model favours hot stars by construction.

## Toy model: disequilibrium only

The potential and 5 km/s kicks are the same as before. Eight dispersions were tested, from 8 to 45 km/s, with five estimators at three heights. This table shows the RMS error in km/s/Myr at 400 pc after a uniform kick, using the local least-squares fit. The true acceleration is 1.54.

| Time (Myr) | 12 km/s | 16 km/s | 20 km/s | 25 km/s | 35 km/s | 45 km/s |
|---|---|---|---|---|---|---|
| 0 to 100 | 0.24 | 0.22 | 0.20 | 0.18 | 0.15 | 0.13 |
| 100 to 300 | 0.18 | 0.14 | 0.10 | 0.08 | 0.05 | 0.05 |
| 300 to 600 | 0.08 | 0.05 | 0.03 | 0.02 | 0.01 | 0.01 |
| 600 to 1000 | 0.03 | 0.02 | 0.01 | 0.01 | 0.00 | 0.00 |

* **Hotter is usually better, for every estimator.** This covers local fits, Jeans estimates, an absolute-value loss, and smooth fits to a whole region
* **There are exceptions.** For a whole-region abundance fit at 1,200 pc, 600 to 1,000 Myr after a uniform kick, the error is 0.010 at 16 km/s, 0.033 at 25 and 0.018 at 45. For the local fit at 400 pc, late after a breathing kick, 12 km/s is best (0.013 against 0.023 at 25)
* **Abundance does not change the ranking by itself.** If mean abundance rises linearly with energy, the abundance fit has the same weights as the star-count fit, so the results are identical. Other abundance profiles change the weights, which produces the first exception above

The abundance fit is a simple stand-in for OTI. It uses the correct disc scale height and has no radial motion.

## Adding the other errors

Three errors were added in quadrature. The sizes are illustrative.

| Error | How it changes with σ | “Middle” case |
|---|---|---|
| Unmodelled selection gradient | σ² | 10% per kpc |
| Uncorrected tilt | σ², and grows with height | 30% of the tilt term |
| Sampling noise | Worst for cold stars high up, and for very hot stars | 1 million stars in the column |

The table shows the best dispersion in the middle case, with the total error there and at 25 and 45 km/s. The estimator is the local fit.

| Kick | Height (pc) | Time (Myr) | Best σ (km/s) | Error at best | At 25 | At 45 |
|---|---|---|---|---|---|---|
| Uniform | 400 | 100 to 300 | 25 | 0.104 | 0.104 | 0.255 |
| Uniform | 400 | 300 to 600 | 20 | 0.055 | 0.076 | 0.250 |
| Uniform | 400 | 600 to 1000 | 16 | 0.035 | 0.073 | 0.250 |
| Uniform | 800 | 300 to 600 | 25 | 0.105 | 0.105 | 0.268 |
| Breathing | 400 | 100 to 300 | 20 | 0.074 | 0.081 | 0.250 |
| Breathing | 400 | 300 to 600 | 16 | 0.042 | 0.074 | 0.250 |
| Breathing | 800 | 300 to 600 | 20 | 0.096 | 0.099 | 0.268 |
| Breathing | 1200 | 100 to 300 | 30 | 0.241 | 0.266 | 0.316 |

Across all 24 combinations of kick, height and time in the middle case:

* 25 km/s is best in 13, a cooler population in 8, and a hotter one in 3
* 45 km/s is never best, and is always worse than 25 km/s
* Cooler populations win late and close to the plane. Hotter ones win early and high up

The spiral’s likely age is several hundred Myr, so the late rows matter most. There, 25 km/s can have about twice the error of the best choice at 400 pc.

These results depend on the assumed errors. With no selection, tilt or noise, the hottest population wins in nearly every row.

## The velocity test

The velocity test (model 8) uses the change in the estimate with velocity at fixed height.

* **Its signal is usually stronger in cold stars.** At 400 pc, 300 to 600 Myr after a uniform kick, it is 0.33 at 12 km/s and 0.21 at 25
* **A strong signal does not mean a large error.** At 600 to 1,000 Myr, the 25 km/s signal is still 0.15, while the error is only 0.006. Mixing leaves fine structure that averages out of the acceleration

Model 8 therefore detects disequilibrium well, but its size alone would raise false alarms about the acceleration. It should be calibrated to predict the error, and the best population for detection may differ from the best one for acceleration.

## Plan changes

Made in version 2.5.

1. Model 3 becomes the best single population. It is chosen on training runs and fixed before the held-out runs
2. The 25 km/s population is kept as a fixed reference, and results are reported against both
3. The Stage 1 and Stage 4 thresholds keep their 20% values, but now refer to the new model 3. This makes them as hard to pass or harder, apart from chance differences between training and held-out runs
4. Stage 1 adds a sweep over dispersion for each method, with tilt and selection included
5. Model 8 is scored on how well it predicts the error, and not on signal size alone

## Limits

* The toy model has one dimension and no self-gravity
* The tilt estimate is separate from the simulation. It assumes σ_R = 1.8 σ_z for all populations, a velocity ellipsoid pointing at the Galactic centre, a density scale length of 3 kpc and a scale length of 7 kpc for σ². Real populations differ in all of these
* Selection and tilt errors could partly cancel. Adding them in quadrature ignores this
* The true dispersion of the best population for Gaia is unknown until the 3D runs are done
* Oeur et al. was read by automated extraction. Check its figures against the PDF before quoting them
