# Data and populations

The data the full study needs. The sample used so far is described under [methods](../methods/sample.md).

## Data

* **Gaia DR3** for development inside the slice, and for the [Stage 3](stages.md#stage-3-gaia-dr3) comparison outside it. Published maps exist to compare with
* **Gaia DR4**, released on 2 December 2026, for the [Stage 5](stages.md#stage-5-gaia-dr4) comparison and the local dark matter range. It has 84.7 million valid radial velocities, against more than 33 million in DR3. One study found 78.0 million with full 6D data and a positive corrected parallax ([arXiv:2612.25759](https://arxiv.org/abs/2612.25759)). Many of the extra stars are faint, with larger velocity errors, so the usable gain will be smaller
* **Spectroscopic surveys** such as APOGEE and GALAH for chemical abundances, and to check Gaia’s own. APOGEE observes separate fields, which would create false spatial gradients if used directly in a flow. Gaia’s abundance samples have selection effects too
* **Pulsar accelerations**, as a check that does not assume a steady state. The latest sample has 26 binary pulsar measurements, and 50 in total once spin data are added and outliers removed. The binary measurements are the more direct
* **Simulated galaxies** with known accelerations, such as Auriga and FIRE-2, including disturbed examples

## Choosing populations

Start with two populations, then use four or more. Use at least three wherever selection and disequilibrium must be separated.

* **Split by chemical abundance where possible,** because it stays nearly fixed over a star’s life. Avoid splitting by velocity or orbit, which would build in a difference
* **Compare populations only where both are well sampled,** and model the selection function for each
* **Compare accelerations at several heights,** and not only the density at the plane

### Velocity dispersion

Measure the dispersion of each real population before fixing the pair. The 12 and 25 km/s pair is a reference for simulations. Very cold samples are likely to be young.

The [measured dispersions](../results/errors-and-selection.md#dispersions-and-a-third-population) of red clump stars split by chemistry, in the development slice, are:

| Height (pc) | Low-α (km/s) | High-α (km/s) |
|---|---|---|
| ±400 | 19 | 38 |
| ±800 | 22 | 37 |

Splitting the low-α stars again by [α/M] gives 16 and 21 km/s at ±400 pc. At ±800 pc the two halves do not differ, so this third population can be used near the plane only. Low-α dispersions [depend on the catalogue](../results/errors-and-selection.md#why-low-stars-are-hotter-in-tier-1).

### Very young stars

Check the effect of leaving out stars younger than about 1.3 Gyr. Some may have formed after the disturbance, so they would not share the response of older stars. The cold population is the most exposed to this. The limit is provisional, because the date of the disturbance is uncertain.

### Matching the stars

Compare stars of similar type, such as red clump stars, within the same brightness, colour and distance limits. This reduces differences in selection. It does not remove the $\sigma^2$ effect, because the same selection error still has a larger effect on the hotter population.

Use an absolute magnitude range that is complete over the whole volume. Otherwise the mix of ages and types changes with distance, which changes the velocity distribution. Correct each population’s dispersion for velocity errors.

### Matching in radius

Give the two populations the same distribution of Galactocentric radius, at each height. Otherwise their [mean radii differ](false-signals.md#different-mean-radii), and so does the pull that they measure.

* **Method.** Weight the low-α stars so that their radii have the same distribution as those of the high-α stars, in steps of 100 pc. The high-α stars are fewer and set the noise, so they keep their weights
* **Cost.** In the first-pass stars, this leaves an effective [72 to 95%](../results/first-pass.md#different-mean-radii) of the low-α stars
* **Report** the difference in mean radius after matching, beside each comparison

The pull has not yet been measured with these weights.

### Limits for DR4

For DR4, start with stars of 3,500 to 6,500 K brighter than G_RVS = 13, corrected for velocity errors. Repeat at 12 and 14 to check that the result does not move. Prefer red clump stars. For red clump stars in the volume of the first pass, the three limits select [almost the same stars](../results/errors-and-selection.md#gaia-dr4), so this is a weak check there. These limits are provisional. The reasons are under [Gaia DR4 velocity errors](false-signals.md#gaia-dr4-velocity-errors).

## Precision needed

The working target is about 0.9% in each population’s acceleration, for a $3\sigma$ detection at one location. It is uncertain in both directions, and applies only to breathing modes.

* **Where it comes from.** The phase spiral suggests a disturbance 300 to 900 Myr ago, averaging about 500 ([arXiv:2212.11987](https://arxiv.org/abs/2212.11987)). The matching row of the [toy model](../results/early-checks.md#uniform-kick-with-particles), 300 to 600 Myr, gives 0.9%. The 100 to 300 Myr row gives 3%
* **Self-gravity.** The 0.9% figure uses a uniform kick in a fixed potential. With self-gravity, that difference disappears. A breathing kick with self-gravity gives a difference of 0.046 km/s/Myr at 300 to 600 Myr, which needs about 0.8%
* **Age of the disturbance.** In an N-body simulation, the disc moved coherently for at least 300 Myr before a clear spiral formed ([arXiv:2510.11801](https://arxiv.org/abs/2510.11801)). That could keep the steady-state errors large for longer. The same work revises the age of the disturbance to about 0.6 to 1.2 Gyr, which gives the errors more time to decay
* **Weaker breathing.** These figures use a 5 km/s kick and the 12 and 25 km/s pair. With a 2 km/s kick and the chemical pair, the need at 300 to 600 Myr is about 0.1% at 400 pc and 0.4% at 800 pc. If breathing is this weak and old, a detection at one location is unlikely, and many locations must be combined

Stage 1 tests this in more realistic cases.

### What Gaia can reach

[Stage 3](stages.md#gaia-dr3-jeans-analysis-and-null-tests) asks how to make up the shortfall in high-α stars. These figures come from simulated stars and from counts in the development slice. They are the best cases, with perfect measurements and no missing stars.

| Stars | High-α stars outside the slice | Random error on the difference |
|---|---|---|
| Red clump, to 2 kpc | About 27,000 to 30,000 | About 2% |
| All giants, to 3 kpc | About 145,000 | About 0.9% |

* **The errors are for the [mixture fit](../results/flexible-fit.md) over 200 to 1,200 pc,** and for an isothermal population. Mixed populations have larger errors. Estimates in windows of height need [over a hundred times more red clump stars](../results/full-height-fit.md#precision) than there are
* **The assumed shape of the potential adds a bias.** It reaches 4.2% with a scale height of 400 pc in place of 250. [Noise adds a smaller one](../results/flexible-fit.md#bias-from-noise), of about 1%
* **Plan for an upper limit.** With red clump stars, a $3\sigma$ detection at one location needs a difference of about 6%. Only a strong and recent disturbance gave that in the simulations. If no difference is found, report the largest one that the data allow
* **Use red clump stars first,** because their abundances and distances are the best tested. Add other giants out to 3 kpc as a second sample, once their high-α share, abundances and completeness have been checked. A larger volume also needs [matching in radius](#matching-in-radius) and a model of how the pull changes across it
* **Do not use the full-height fit for a detection** until both biases are below 1%. The shape would have to be fitted too, or known well enough

The Deep Potential authors report gradient variations of about 20% between training runs. Averaging many runs and combining locations will help, but only with the random part. This is a main technical risk.
