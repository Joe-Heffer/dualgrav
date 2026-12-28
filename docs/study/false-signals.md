# False signals and null tests

Several effects can make two populations disagree when the Galaxy is in a steady state. This page estimates their sizes and sets out the tests for them. The estimates come from the 1D toy model, for populations of 12 km/s (cold) and 25 km/s (hot) unless stated. Accelerations are in km/s/Myr. The [theory page](../project/theory.md#selection-errors) gives the formula for selection errors.

## Selection and smoothing

* **Selection.** An unmodelled selection gradient adds a false acceleration of about $\sigma^2\,\nabla\ln(S_\text{true}/S_\text{model})$. A gradient of 10% per kpc adds 0.064 to the hot population and 0.015 to the cold one. The same mistake affects the hot baseline more. It would take about 30% per kpc to imitate the whole difference at 100 to 300 Myr after a uniform kick.
* **Smoothing.** Smoothing a steady-state distribution by 100 pc and 4 km/s shifts the cold and hot results by 3.6% and 2.2% at 400 pc, and by 7.0% and 1.6% at 800 pc. The amount of smoothing in a trained flow is unknown.

## Different mean radii

Gravity is stronger nearer the Galactic centre. If one population has a smaller mean radius, it feels a stronger pull, and the two disagree in a steady state. In the first-pass red clump stars this [makes a false difference](../results/first-pass.md#different-mean-radii) of −3.1 to −8.8% of the pull. That is as large as the signal sought.

[Matching the stars in radius](data.md#matching-in-radius) brings the mean radii within 2 pc of each other. It does not remove selection effects that depend on radius.

## Velocity errors in Gaia DR3

An uncorrected error of 6.4 km/s, the median for Gaia radial velocities at G_RVS = 14, raises $\sigma^2$ by 28% for the cold population and 7% for the hot one. At G_RVS = 12 the error is 1.3 km/s, giving 1.2% and 0.3%. The effect on vertical velocity depends on direction.

## Gaia DR4 velocity errors

Median errors for stars of 3,500 to 6,500 K were read from Figure 6 of [arXiv:2612.05093](https://arxiv.org/abs/2612.05093), to about 10%. The last three columns give the false difference between two populations, as a share of the true acceleration, if the errors are not corrected. They use the root mean square error, which is larger than the median, and assume a vertical line of sight, which is the worst case.

| G_RVS | Median error (km/s) | 12 and 25 km/s | 16 and 21 km/s | 19 and 37 km/s |
|---|---|---|---|---|
| 11 | 0.37 | 0.1% | 0.03% | 0.04% |
| 12 | 0.75 | 0.4% | 0.1% | 0.2% |
| 13 | 1.7 | 2.1% | 0.6% | 0.8% |
| 14 | 4.0 | 11% | 3.5% | 4.4% |
| 15 | 9.1 | 56% | 17% | 21% |

* **The error rises quickly beyond magnitude 12.** To keep the false difference below 0.4%, the uncorrected limits are 12.0, 12.7 and 12.5 for the three pairs. If the squared error can be corrected to 10%, they become 13.4, 14.1 and 13.9.
* **Hotter stars are worse.** From 6,500 to 8,500 K, the median is about 2.4 km/s at magnitude 12 and 5.5 km/s at 13.
* **The magnitude limit depends on temperature.** Valid velocities stop at 14 for 6,500 to 8,500 K and for the coolest stars, at 12 above 8,500 K, and at 16 for the rest. This changes the mix of stars with distance.
* **Red clump stars are little affected nearby.** With an assumed absolute magnitude of −0.4 and no dust, they reach magnitude 11.1 at 2 kpc.

This assumes that both populations have the same errors at each height. Proper motion and distance errors are not included, and they matter most near the plane. For red clump stars in the volume of the first pass, all three have been [measured](../results/errors-and-selection.md#velocity-errors-of-real-stars). Parallax is the largest source in most cases, and the false difference is at most 0.17% in DR4.

## Null tests

Random splits of the same stars measure training scatter. They cannot reveal selection or smoothing effects that depend on velocity dispersion, because both halves have the same dispersion. Use three further tests on simulations:

| Test | Galaxy | Selection | What it measures |
|---|---|---|---|
| 1 | Steady, two dispersions | None | Method bias and scatter |
| 2 | Steady, two dispersions | Realistic dust and Gaia selection, added in steps | Added selection effect |
| 3 | Disturbed | Realistic dust and Gaia selection | Detection power |

Set the false-alarm threshold for real data from tests 1 and 2.

In test 2, add one effect at a time: spatial selection, different mean radii, velocity errors, distance errors and zero point, unresolved binaries, a mix of stars that changes with distance, and abundance errors that move stars between populations. Then run them all together. No paper found measures how these bias a comparison between populations. The existing [first-pass mock](../methods/first-pass-jeans.md#the-mock) only tested a fixed 0.02 mas parallax error (1 to 4% at 0.5 to 2 kpc), so test 2 must cover parallax errors up to the 10% cut (`MAX_PARALLAX_ERROR_FRACTION = 0.1`), including both height smearing and volume-edge or noise-truncation bias from the cut.

For different mean radii, give the two populations the radial distributions measured in the real sample, in a potential whose pull falls with radius. Run the test with and without matching. The 1D models have no radius, so this needs a model with one.

## Testing for selection effects with $\sigma^2$

Selection error grows as $\sigma^2$, while the disequilibrium error usually falls with $\sigma$. With four or more populations, a term proportional to $\sigma^2$ can be fitted. Estimates that settle down as $\sigma$ increases are not proof of accuracy, because selection error grows in the same direction.

**This fit cannot serve as a correction by itself.** In the toy model, with four populations and no selection error, it gave an error of 0.17 at 100 to 300 Myr after a uniform kick, against 0.07 for the 25 km/s population alone. Disequilibrium also imitated selection gradients that varied by about 14% per kpc. Use the fit only with an independent limit on the selection gradient, or together with a constrained disequilibrium term.

**With two populations, the fit becomes an exact solution.** If both share the same selection at each position, then $a = 1.30\,a_\text{cold} - 0.30\,a_\text{hot}$ for 12 and 25 km/s. In the toy model this removes shared selection completely. It increases the disequilibrium error, to 0.180 against 0.034 for the hot population alone at 400 pc, 100 to 300 Myr after a breathing kick. It beats the hot population only when selection is strong or the disturbance is old, and it leaves nothing to test for disequilibrium.

## Testing for selection effects with abundances

Spatial selection biases star counts. It cancels in mean abundance if it does not depend on abundance. Comparing the two estimates for the same stars could therefore expose a selection error.

They also weight stars differently, so disequilibrium can make them disagree too. Calibrate the comparison on null tests 1 to 3 before using it on real data.
