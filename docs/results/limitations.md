# Limitations

Nothing on this site yet supports a claim about the Milky Way’s gravity or local dark matter density. A [first pass on real stars](first-pass.md) has been run in the development slice only, and it does not correct for missing stars or dust.

## The toy models

* **The fixed potential exaggerates the difference after a uniform kick.** With self-gravity, both populations have the same error, so their difference disappears. This holds for least squares and for the main Jeans estimator. The second Jeans form still shows a difference, because the disc’s own motion adds to $\langle v^2\rangle$.
* **One early figure is not reproduced.** For the mixed kick, the early check gave a cold–hot difference of 0.074 km/s/Myr. This model gives 0.087 north of the plane and 0.070 south. The [early figure probably shows another quantity](toy-models.md#the-mixed-kick-figure), but its script is lost.
* **Self-gravity convergence past 600 Myr is not yet shown.** From 300 to 600 Myr, halving the velocity step (`n_v` = 2,401) now passes the [0.002 km/s/Myr limit](../methods/convergence.md#proposed-settings-for-300-to-600-myr) for uniform, breathing and mixed kicks. From 600 to 1,500 Myr, [no tested height step or particle count passes](../methods/convergence.md#late-times-600-to-1500-myr-self-gravity): particle noise explains much of the change, but a small residual near 0.002 km/s/Myr remains open ([#93](https://github.com/Joe-Heffer/dualgrav/issues/93)).
* **The halo does not respond.** Its density is uniform and it stays still.
* **The models have one dimension.** They leave out tilt, the coupling between vertical and radial motion. [Büdenbender et al. (2015)](https://arxiv.org/abs/1407.4808) conclude that it cannot be ignored near the Sun.
* **They have no selection effects or measurement errors.** Only the mock samples have sampling noise, and the main mock runs use the fixed potential without self-gravity.
* **The kicks are idealised.** Their size and shape are not fitted to the Milky Way.

## Calibration, verification and independent checks

* **Held-out Stage 1 runs are still locked.** Only the 1D training split has been run ([Stage 1 design](../methods/stage1-design.md)). It exposed a design gap in strong-breathing bins (no records in 5 to 8 km/s/kpc, and only 3 hot records with $|e| > 10\%$). Held-out runs await human sign-off on thresholds and catalog updates ([#89](https://github.com/Joe-Heffer/dualgrav/issues/89), [#94](https://github.com/Joe-Heffer/dualgrav/issues/94), [#122](https://github.com/Joe-Heffer/dualgrav/issues/122)).
* **Formal proofs and symbolic checks are not independently reviewed.** The Lean 4 proofs and SymPy tests pass automated CI checks, but still need specialist human review against the written claims ([#96](https://github.com/Joe-Heffer/dualgrav/issues/96), [#139](https://github.com/Joe-Heffer/dualgrav/issues/139)).
* **Current pulsar timing cannot detect 5 to 10% shared errors.** Including model-choice systematics, the 3σ detection limit is roughly 35 to 38% ([pulsar detectability](../methods/pulsar-detectability.md)). Reaching 5% requires around 1,000 or more well-measured pulsars and systematics below 1%.

## The sample of real stars

* **There are too few high-α stars** in every height window, by a factor of 8 to 12.
* **The rest of the sky is unlikely to hold enough high-α stars.** Even a [best-case fit over all heights](full-height-fit.md) needs about four times as many as the other 300° of longitude are likely to hold, and Gaia DR4 adds almost no red clump candidates inside the same volume ([errors and selection](errors-and-selection.md#star-counts-in-gaia-dr4)).
* **The counts are not corrected** for stars missed by the catalogues, or for dust. [Cantat-Gaudin et al. (2023)](https://arxiv.org/abs/2208.09335) model how complete Gaia DR3 is, but this project does not use their model yet.
* **Some stars are in the wrong population.** APOGEE puts [1.5% of low-α and 4.7% of high-α stars](errors-and-selection.md#stars-in-the-wrong-population) in the other one. This is a best case, and dusty cells could not be tested.
* **Splitting by chemistry does not remove selection effects.** The same error in selection has a larger effect on the hotter population, because the bias scales as $\sigma^2$.
* **The first estimates are noisy, and one has the wrong sign.** The [first pass](first-pass.md#what-is-not-yet-trusted) lists what is not yet trusted.
* **Tilt and different mean radii are left out.** Between the populations, each [can shift the difference](first-pass.md#effects-left-out) by several per cent of the pull (up to −8.8% from differing radii alone). That is as large as the signal sought.
* **Inverse-parallax distances and the 10% cut can bias pulls.** Follow-up mocks show that at 10% fractional parallax error, $1/\varpi$ with the 10% cut creates a false low-α minus high-α difference of +1.8 to +4.9% ([first pass](first-pass.md#what-is-not-yet-trusted)).

## Reading a comparison

**A small difference between populations does not mean a small error.** They can agree and both be wrong. [Banik, Widrow and Dodelson (2017)](https://doi.org/10.1093/mnras/stw2603) show a simulated example, described in the [summary of the paper](../literature/banik-widrow-dodelson-2017.md). This package [only partly reproduces it](toy-models.md#repeating-banik-et-al), but finds the same effect at another time. In the Stage 1 training catalog, agreement within 2% keeps 95% of hot errors below 1.1%, yet the worst missed error reaches 13.2% from shared errors.
