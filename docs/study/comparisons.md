# Models and measures

The nine models that Stages 1 to 5 compare, and how they are scored. The estimators themselves are under [methods](../methods/estimators.md).

## Models to compare

| Model | Description | Role |
|---|---|---|
| 1 | All stars together, steady state | The published approach |
| 2 | Each population separately, steady state | Gives the population difference |
| 3 | The best single population, chosen on training simulations for each method and height | One-sided baseline, reported beside model 9 |
| 4 | A shared potential with a separate flow for each population, steady state | Joint fit |
| 5 | A shared potential with a disequilibrium term for each population | Joint fit that allows for change |
| 6 | An oracle that uses the true time derivative | Simulations only |
| 7 | A phase-spiral fit | Check on models 1 to 5 |
| 8 | A velocity test on one population, which measures how the steady-state estimate changes with velocity at fixed height | Baseline to beat for detecting and predicting error |
| 9 | The best single population, averaged over the two sides of the plane | Baseline to beat for acceleration |

Use Jeans estimates first. Move to the public [Deep Potential](https://arxiv.org/abs/2507.03742) code only after Stage 1. The main Jeans estimate subtracts the mean velocity. Report the form that uses $\langle v^2\rangle$ beside it. The [estimators page](../methods/estimators.md#the-two-jeans-forms) gives the reasons.

### Models 3 and 9: the best single population

Model 9 is the baseline to beat for the acceleration itself. Report model 3 beside it.

* Choose the population for each on training runs that include tilt and selection, using total error. Fix it before looking at the held-out runs. The best population may differ between the two
* Report results against the 25 km/s population too, as a fixed reference
* For a fair comparison with model 9, average the other models over the two sides as well, and use the same total number of stars. Score all of them against the true acceleration averaged in the same way
* Report the true north–south difference separately, because averaging hides it

### Model 8: the velocity test

Model 8 is the baseline to beat for detecting and predicting error.

* Score it on how well it predicts the error. In the toy model at 400 pc, 600 to 1,000 Myr after a uniform kick, the 25 km/s signal is still 0.15 km/s/Myr when the error is only 0.006, so signal size alone would give false alarms
* Run it on the cold population, the hot population and the combined sample
* Match the total number of stars in every comparison. The test needs gradients of the distribution at each velocity, which will be noisier than Jeans estimates

### Model 4: the shared potential

Model 4 may not beat the better of its populations. In 1D, with a squared loss, its answer at each point is a weighted average of the single-population answers. It can beat the better one only if their errors have opposite signs.

For Gaussian populations of 12 and 25 km/s with equal local density, the cold one gets 90% of the weight if the loss is $(\partial f/\partial t)^2$, and 81% if it is $(\partial f/\partial t)^2/f$. The cold population usually has the larger disequilibrium error.

Report the weights, and also run model 4 with weights chosen on training runs. Deep Potential’s loss differs, and its weights have not been calculated.

### Model 5: the disequilibrium term

The disequilibrium term in model 5 must be constrained, or it could absorb any acceleration. A shared disturbance is not a sufficient constraint by itself.

The H3 disturbance class is **C3b**: a finite-dimensional, shared-parameter linearised response subspace built by singular value decomposition of a training bank of multi-population kick and forcing responses, with amplitudes shared across populations. The [H3 disturbance class page](../methods/h3-disturbance-class.md#decision-adopting-c3b-for-h3) gives the joint-test results and Stage 4 protocol:

* Every basis size and training bank must pass the [joint test](../project/theory.md#when-one-snapshot-fixes-the-acceleration) and absorb at most 50% of any linear combination of the halo, disc-density and scale-height trial errors, under the exact inference weighting
* Fix the training banks, basis size and weighting before looking at held-out runs
* Because the basis depends on the training bank, repeat model 5 with at least two distinct training banks and report the change
* Test model 5 on disturbances outside the training bank to measure model-mismatch bias

### Model 7: the phase-spiral fit

Model 7 assumes a static potential and uses the same stars, so it is only partly independent. Its published accuracy of about 7% is for the potential at 1 kpc in a simulation. In the toy model at 100 to 300 Myr after a uniform kick, the steady-state error at 400 pc is about 12% for the cold population and 4.5% for the hot one. A single spiral fit might therefore catch the cold error and miss the hot one. Its accuracy for acceleration must be measured first.

The spiral is not equally useful in every population. In Tian et al. (2026), about 20,000 stars were marginal for seeing it at ages of 3 to 5 Gyr, and 79,000 were too few at 8 to 13 Gyr. Very cold stars also wind slowly: in the toy potential, about 0.8 turns after 500 Myr at 12 km/s, against 1.5 at 18 km/s and 2.0 at 25 km/s. Test model 7 on stars of intermediate dispersion as well as on the cold and hot populations.

## Measures of success

The [rules for comparing](../methods/estimators.md#rules-for-comparing) also apply.

* **Error recovered.** The fractional reduction in RMS error, on held-out simulations, when the population difference is used to correct model 9. Zero means that the difference adds nothing. Report uniform, breathing and mixed disturbances separately
* **Gain over one population.** The error recovered by the population difference, minus the error recovered by model 8 with the same number of stars
* **Error missed.** The size of the true error when the populations agree within 2%, 5%, 10% and 15%. Report the 90th and 95th percentiles and the largest error, for model 9 and for the cold and hot populations, by type of disturbance. Give this at a single height, and also in windows with the noise of realistic star numbers
* **False-alarm rates.** Give two: the rate in steady discs, and the rate among disturbed cases whose error is 10% or less. Give a 95% Wilson interval with each rate that is counted from cases. The steady rate from star noise is calculated from the size of the noise, so state that size. The limits are in the [Stage 1 decision](stages.md#stage-1-decision)
* **Coverage** of the stated uncertainties
* **Agreement with pulsar accelerations**

Do not use the correlation between the difference and the cold population’s error, because it is high by construction. If any correlation is reported, show the value expected from unrelated errors beside it.

Test prediction across space within single snapshots, since the Galaxy itself provides only one.
