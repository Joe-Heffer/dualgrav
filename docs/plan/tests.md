# Null and selection tests

These tests measure how often effects other than disequilibrium make populations disagree. The expected sizes are under [False signals](false-signals.md).

## Null tests

Random splits of the same stars measure training scatter. They cannot reveal selection or smoothing effects that depend on velocity dispersion, because both halves have the same dispersion. Use three further tests on simulations:

| Test | Galaxy | Selection | What it measures |
|---|---|---|---|
| 1 | Steady, two dispersions | None | Method bias and scatter |
| 2 | Steady, two dispersions | Realistic dust and Gaia selection, added in steps | Added selection effect |
| 3 | Disturbed | Realistic dust and Gaia selection | Detection power |

Set the false-alarm threshold for real data from tests 1 and 2.

In test 2, add one effect at a time: spatial selection, velocity errors, distance errors and zero point, unresolved binaries, a mix of stars that changes with distance, and abundance errors that move stars between populations. Then run them all together. No paper found measures how these bias a comparison between populations.

## Testing for selection effects with $\sigma^2$

Selection error grows as $\sigma^2$, while the disequilibrium error usually falls with $\sigma$. With four or more populations, a term proportional to $\sigma^2$ can be fitted. Estimates that settle down as $\sigma$ increases are not proof of accuracy, because selection error grows in the same direction.

**This fit cannot serve as a correction by itself.** In the toy model, with four populations and no selection error, it gave an error of 0.17 at 100 to 300 Myr after a uniform kick, against 0.07 for the 25 km/s population alone. Disequilibrium also imitated selection gradients that varied by about 14% per kpc. Use the fit only with an independent limit on the selection gradient, or together with a constrained disequilibrium term.

**With two populations, the fit becomes an exact solution.** If both share the same selection at each position, then $a = 1.30\,a_\text{cold} - 0.30\,a_\text{hot}$ for 12 and 25 km/s. In the toy model this removes shared selection completely. It increases the disequilibrium error, to 0.180 against 0.034 for the hot population alone at 400 pc, 100 to 300 Myr after a breathing kick. It beats the hot population only when selection is strong or the disturbance is old, and it leaves nothing to test for disequilibrium.

## Testing for selection effects with abundances

Spatial selection biases star counts. It cancels in mean abundance if it does not depend on abundance. Comparing the two estimates for the same stars could therefore expose a selection error.

They also weight stars differently, so disequilibrium can make them disagree too. Calibrate the comparison on null tests 1 to 3 before using it on real data.
