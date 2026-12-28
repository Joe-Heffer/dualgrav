# Estimator checks

Results for the [velocity test](../methods/velocity-test.md) (model 8), for [fits with other losses](../methods/estimators.md#other-fits), and a review of the early diagnostic script. All are one-dimensional simulations. Accelerations and errors are in km/s/Myr.

## Summary

* **The velocity test works as designed.** It is zero in a steady state for a single population, and its quoted noise matches random samples
* **It is noisy.** With 2,500 stars, one standard error is 0.09 for the cold population and 0.23 for the hot one at 400 pc. That is 7% and 15% of the pull
* **In a small trial, the cold population’s signal was the best predictor of the hot error.** It recovered 34% at 400 pc and 14% at 800 pc without noise. The cold minus hot difference recovered 3% and 1%. This is not Stage 1, and it settles nothing about H6
* **A window mixes true gravity into a population difference.** With no disturbance, 12 and 25 km/s stars differ by 0.083 at 400 pc
* **Deep Potential’s loss has no fixed population weights.** They depend on its $\alpha$. In every case tried, the joint fit was worse than the hot population alone

## The velocity test

### Steady state

Both [pass marks](../methods/velocity-test.md#the-checks) were met on the first run. The noise-free signal of each single population is below 0.0001 in both potentials. In random samples, the mean signal is within 1.9 standard errors of zero, and the quoted error is within 7% of the scatter.

Some quantities are not zero in a steady state, because cold stars sit nearer the plane inside a window 400 pc wide:

| Steady value | Potential | 400 pc | 800 pc |
|---|---|---|---|
| Signal of the combined sample | Fixed | 0.034 | 0.013 |
| Signal of the combined sample | Self-gravity | 0.033 | 0.019 |
| Cold minus hot Jeans estimate | Fixed | 0.087 | 0.032 |
| Cold minus hot Jeans estimate | Self-gravity | 0.083 | 0.047 |

* **This is a false disagreement of up to 7%.** It comes from the window, and not from the estimator. Results elsewhere on this site that compare populations at a single height do not have it
* **For 19 and 37 km/s the difference is 0.035 and 0.014** in the fixed potential. This is small beside the errors in the [first estimates from real stars](first-pass.md), which use the same windows
* **Stage 1 needs to allow for it,** with a narrower window or by subtracting the value for a steady model

### Noise

One standard error in a steady state in the fixed potential, for stars split equally between the two sides and then averaged:

| Sample | Height (pc) | 2,500 stars | 35,000 stars | 350,000 stars | Jeans estimate, 35,000 stars |
|---|---|---|---|---|---|
| Cold | 400 | 0.092 | 0.025 | 0.008 | 0.016 |
| Hot | 400 | 0.225 | 0.060 | 0.019 | 0.052 |
| Combined | 400 | 0.226 | 0.061 | 0.019 | 0.042 |
| Cold | 800 | 0.115 | 0.031 | 0.010 | 0.019 |
| Hot | 800 | 0.234 | 0.063 | 0.020 | 0.053 |
| Combined | 800 | 0.242 | 0.065 | 0.020 | 0.045 |

The signal is 1.2 to 1.6 times noisier than the Jeans estimate from the same stars. The first-pass sample has about 2,500 high-α and 35,000 low-α stars at ±400 pc.

### The trial of prediction

The table gives the share of the hot population’s two-sided error that each predictor recovers, at 100 to 290 Myr. Zero means that it adds nothing. A negative value means that correcting makes the estimate worse. The steady value has been subtracted from the last two predictors, which was [decided after the first run](../methods/velocity-test.md#changed-after-the-first-run).

| Kick | Height (pc) | Predictor | No noise | 2,500 stars | 35,000 stars | 350,000 stars |
|---|---|---|---|---|---|---|
| Breathing | 400 | Cold signal | 0.34 | 0.07 | 0.29 | 0.33 |
| Breathing | 400 | Hot signal | 0.12 | 0.00 | 0.03 | 0.10 |
| Breathing | 400 | Combined signal | 0.02 | 0.00 | 0.01 | 0.02 |
| Breathing | 400 | Cold minus hot difference | 0.03 | 0.00 | 0.01 | 0.02 |
| Mixed | 400 | Cold signal | 0.35 | −0.28 | 0.18 | 0.32 |
| Mixed | 400 | Hot signal | 0.11 | −0.08 | −0.17 | 0.04 |
| Mixed | 400 | Combined signal | 0.03 | −0.01 | 0.00 | 0.02 |
| Mixed | 400 | Cold minus hot difference | 0.03 | −0.01 | 0.00 | 0.02 |
| Breathing | 800 | Cold signal | 0.14 | 0.10 | 0.14 | 0.14 |
| Breathing | 800 | Hot signal | 0.08 | 0.01 | 0.06 | 0.08 |
| Breathing | 800 | Combined signal | 0.01 | 0.00 | 0.01 | 0.01 |
| Breathing | 800 | Cold minus hot difference | 0.01 | 0.01 | 0.01 | 0.01 |

Mixed kicks at 800 pc give similar values to breathing ones without noise. With the steady value left in, as first planned, the combined signal and the difference recover at most 0.05.

* **The size of the signal is a poor guide.** At 400 pc after the breathing kick, the cold and hot signals have the same RMS size, 0.05, while the error to predict is 0.028. They differ in how well they follow the error
* **The cold signal is not a pure one-population test here.** It uses cold stars to predict the error of hot stars
* **A uniform kick leaves nothing to correct.** The averaged error is below 0.001, and every signal is below 0.001 once steady values are removed. Correcting with 35,000 noisy stars leaves an error of 0.001 to 0.016

What the trial does not show:

* The kicks used for fitting and testing have the same form, so the scores may be optimistic
* It scores a correction with one factor. It does not measure detection or false alarms, and one factor cannot use the age of the disturbance
* Noise in the Jeans estimate itself is left out
* Star numbers are matched, but real samples have far more low-α than high-α stars
* These figures have now been seen. They should not be used to set the Stage 1 [margin over model 8](https://github.com/Joe-Heffer/dualgrav/issues/89) without saying so

*Run at commit `fa2820a` with the default settings of `scripts/velocity_test_table.py` and random seed 1. The definitions and pass marks were fixed at commit `cd368ad`, before the first run.*

## Weights in Deep Potential’s loss

### Gaussian populations

Suppose each population gives one answer at every velocity. The joint fit then [returns one of the two answers](../methods/estimators.md#deep-potentials-loss), with no averaging. For 12 and 25 km/s stars, the table gives the local number of cold stars per hot star above which the cold answer wins.

| Loss | Small $\alpha$ | Large $\alpha$ |
|---|---|---|
| $\partial f/\partial t$ | 0.48 | 0.80 |
| $\partial(\ln f)/\partial t$ | 0.48 | 0.90 |

‘Large’ is 1,000 for the dimensionless reach in `scripts/diagnostic_checks.py`. With equal local numbers the cold population takes all the weight. The [squared losses](../study/comparisons.md#model-4-the-shared-potential) give it 90% or 81%.

### After a kick

The estimates then vary with velocity, and the joint answer usually lies between the two. RMS errors at 100 to 290 Myr after a breathing kick, in the fixed potential, with equal local numbers and the $\partial f/\partial t$ loss:

| Height (pc) | $\alpha$ × peak density (Myr) | Cold alone | Hot alone | Joint | Joint minus cold | Joint minus hot |
|---|---|---|---|---|---|---|
| 400 | 1 | 0.215 | 0.130 | 0.191 | 0.042 | 0.106 |
| 400 | 100 | 0.252 | 0.133 | 0.222 | 0.047 | 0.143 |
| 400 | 10,000 | 0.416 | 0.192 | 0.215 | 0.342 | 0.125 |
| 800 | 1 | 0.277 | 0.199 | 0.250 | 0.053 | 0.074 |
| 800 | 100 | 0.793 | 0.210 | 0.523 | 0.490 | 0.389 |
| 800 | 10,000 | 0.689 | 0.260 | 0.314 | 0.553 | 0.065 |

* **The weights depend on $\alpha$.** With the smallest $\alpha$ the joint answer follows the cold population in most cases. With the largest it follows the hot one
* **The joint fit was worse than the hot population alone in all 24 cases,** and better than the cold one. The cases are two kicks, two heights, two forms of the loss and three values of $\alpha$
* **The two larger values of $\alpha$ gave larger errors than the smallest.** Compare the least-squares errors for the same kick and times, 0.14 (cold) and 0.03 (hot) at 400 pc
* **Halving the velocity step or the height step** changed the values for the breathing kick by up to 0.014 for the two larger values of $\alpha$, apart from one gap between the joint and hot answers at 800 pc, which rose from 0.066 to 0.126. That was for the largest $\alpha$ with the logarithmic loss. Small changes in the data can move the answer from one velocity to another

**Limits.** Deep Potential fits a smooth potential to all heights together, in three dimensions. This check fits one height and time alone, with noise-free gradients, so its errors do not carry over. The published $\alpha$ was not matched to this scale.

## The early figures

The first run compared seven early figures with the package.

| Quantity, at 400 pc, 100 to 300 Myr | Early | Package | Within tolerance |
|---|---|---|---|
| Absolute loss, hot, uniform kick | 0.174 | 0.174 | Yes |
| Absolute loss, hot, breathing kick | 0.124 | 0.124 | Yes |
| Absolute loss, hot, uniform kick, two-sided | 0.068 | 0.070 | Yes |
| Absolute loss, hot, breathing kick, self-gravity, two-sided | 0.162 | 0.161 | Yes |
| Mean abundance, uniform kick | 0.20 | 0.201 | Yes |
| Free density, hot, breathing kick | 0.230 | 0.225 | **No** |
| Free density, cold, breathing kick | 0.451 | 0.446 | **No** |

**The two misses are explained by the time between snapshots, which was found afterwards.** This estimate changes quickly with time, so its RMS value depends on which moments are sampled:

| Time between snapshots (Myr) | Cold | Hot |
|---|---|---|
| 1 | 0.443 | 0.223 |
| 2 (planned) | 0.446 | 0.225 |
| 4 | 0.451 | 0.230 |
| 5 | 0.453 | 0.232 |
| 10 | 0.462 | 0.243 |

The original script probably used 4 Myr. It was not found, so this is a guess. The conclusion does not depend on it: leaving the density free makes the disequilibrium error several times larger.

### Correlations

`difference_correlation` gives the correlation of the population difference with the cold error, beside the value that unrelated errors of the same sizes would give. The two agree to within 0.09 in all 18 cases, and are between 0.74 and 1.00. **The correlation is therefore not evidence that the comparison works.**

*Run at commit `fa2820a` with the default settings of `scripts/diagnostic_checks.py`. No random numbers.*

## Review of the diagnostic script

`archive/dual-species-diagnostic-checks.py` was run again, unmodified. Its six checks were compared with the figures quoted in the documentation.

| Check | Quoted in | Result of the review |
|---|---|---|
| 1. Errors and correlations, for cold, hot and combined samples | [Early checks](early-checks.md#noise-free-check) | All figures match |
| 2. Other ways of solving the Boltzmann equation | [Early checks](early-checks.md#noise-free-check) | The absolute loss matches and is now in the package. The unweighted least-squares fit is not quoted anywhere, and was not ported |
| 3. Prediction across height in one snapshot | [Early checks](early-checks.md#noise-free-check) | Matches. The median correlation is −0.01 for the case quoted |
| 4. False acceleration from selection | [False signals](../study/false-signals.md#selection-and-smoothing) | Matches |
| 5. Smoothing a steady state | [False signals](../study/false-signals.md#selection-and-smoothing) | The sizes match. The page leaves out the signs, which differ: smoothing lowers the pull’s size by 3.6% (cold) and 2.2% (hot) at 400 pc, and raises it by 7.0% and 1.6% at 800 pc |
| 6. The $\sigma^2$ fit | [False signals](../study/false-signals.md#testing-for-selection-effects-with-sigma2) | Matches |

Checks 4 to 6 are now [in the package](errors-and-selection.md#the-early-figures-for-selection-and-smoothing).

The script has two limits. It uses the fixed potential, so its large differences after a uniform kick [vanish with self-gravity](toy-models.md#averaging-the-two-sides-of-the-plane). Its correlations describe errors that vary smoothly with time, so neighbouring snapshots are not independent.
