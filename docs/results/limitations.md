# Limitations

Nothing here yet supports a claim about the Milky Way’s gravity. A [first pass on real stars](first-pass.md) has been run, but it does not allow for missing stars.

## The toy models

* **The fixed potential exaggerates the difference after a uniform kick.** With self-gravity, both populations have the same error, so their difference disappears. This holds for least squares and for the main Jeans estimator. The second Jeans form still shows a difference, because the disc’s own motion adds to $\langle v^2\rangle$.
* **One early figure is not reproduced.** For the mixed kick, the early check gave a cold–hot difference of 0.074 km/s/Myr. This model gives 0.087 north of the plane and 0.070 south. The [early figure probably shows another quantity](toy-models.md#the-mixed-kick-figure), but its script is lost.
* **Self-gravity is not accurate enough at late times.** Between 300 and 600 Myr, the default velocity step misses the project’s [limit on numerical error](../methods/convergence.md#results). From 600 to 1,500 Myr, [no settings tested](../methods/convergence.md#result-for-the-candidate) meet it for every kick. The best reach 0.0026 km/s/Myr.
* **The halo does not respond.** Its density is uniform and it stays still.
* **The models have one dimension.** They leave out tilt, the coupling between vertical and radial motion. [Büdenbender et al. (2015)](https://arxiv.org/abs/1407.4808) conclude that it cannot be ignored near the Sun.
* **They have no selection effects or measurement errors.** Only the mock samples have sampling noise. They use the fixed potential, without self-gravity.
* **The kicks are idealised.** Their size and shape are not fitted to the Milky Way.

## Calibration and checks

* **The calibration uses training runs only.** The held-out runs [have not been made](../methods/stage1-design.md#what-is-settled-and-what-is-left).
* **No specialist has reviewed the proofs.** The Lean proofs and algebra checks pass, but still need review against the written claims ([#96](https://github.com/Joe-Heffer/dualgrav/issues/96), [#139](https://github.com/Joe-Heffer/dualgrav/issues/139)).
* **Pulsars cannot yet detect a shared error of 5 to 10%.** The [present limit](../methods/pulsar-detectability.md) is about 35 to 38%.

## The sample of real stars

* **There are too few high-α stars** in every height window, by a factor of 8 to 12.
* **The rest of the sky is unlikely to hold enough high-α stars.** Even a [best-case fit over all heights](full-height-fit.md) needs about four times as many as the other 300° of longitude are likely to hold. Giants of all kinds [may be numerous enough](flexible-fit.md#other-stars-in-gaia-dr4), but the assumed shape of the potential then adds a bias of up to 4%.
* **The counts are not corrected** for stars missed by the catalogues, or for dust. [Cantat-Gaudin et al. (2023)](https://arxiv.org/abs/2208.09335) model how complete Gaia DR3 is, but this project does not use their model yet.
* **Some stars will be in the wrong population.** APOGEE puts [1.5% of low-α and 4.7% of high-α stars](errors-and-selection.md#stars-in-the-wrong-population) in the other one. This is a best case.
* **Splitting by chemistry does not remove selection effects.** The same error in selection has a larger effect on the hotter population.
* **The first estimates are noisy, and one has the wrong sign.** The [first pass](first-pass.md#what-is-not-yet-trusted) lists what is not yet trusted.
* **Selection sets how small a difference can be believed.** In a [provisional test](null-test-2.md), steady populations disagree by up to 8 to 28% of the pull when a fifth of the assumed loss is left uncorrected. A [model of the real losses](selection-model.md) leaves more than that, so the allowance would be roughly 27 to 116%.
* **Tilt and different mean radii are left out.** Between the populations, each [can shift the difference](first-pass.md#effects-left-out) by several per cent of the pull. That is as large as the signal sought.

## Reading a comparison

**A small difference between populations does not mean a small error.** They can agree and both be wrong. [Banik, Widrow and Dodelson (2017)](https://doi.org/10.1093/mnras/stw2603) show a simulated example, described in the [summary of the paper](../literature/banik-widrow-dodelson-2017.md). This package [only partly reproduces it](toy-models.md#repeating-banik-et-al), but finds the same effect at another time.
