# Data and populations

The data the full study needs. The sample used so far is described under [methods](../methods/sample.md).

## Data

* **Gaia DR3** for development, because published maps exist to compare with
* **Gaia DR4**, released on 2 December 2026, for the main result. It has 84.7 million valid radial velocities, against more than 33 million in DR3. One study found 78.0 million with full 6D data and a positive corrected parallax ([arXiv:2612.25759](https://arxiv.org/abs/2612.25759)). Many of the extra stars are faint, with larger velocity errors, so the usable gain will be smaller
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

### Limits for DR4

For DR4, start with stars of 3,500 to 6,500 K brighter than G_RVS = 13, corrected for velocity errors. Repeat at 12 and 14 to check that the result does not move. Prefer red clump stars. For red clump stars in the volume of the first pass, the three limits select [almost the same stars](../results/errors-and-selection.md#gaia-dr4), so this is a weak check there. These limits are provisional. The reasons are under [Gaia DR4 velocity errors](false-signals.md#gaia-dr4-velocity-errors).

## Precision needed

The working target is about 0.9% in each population’s acceleration, for a $3\sigma$ detection at one location. It is uncertain in both directions, and applies only to breathing modes.

* **Where it comes from.** The phase spiral suggests a disturbance 300 to 900 Myr ago, averaging about 500 ([arXiv:2212.11987](https://arxiv.org/abs/2212.11987)). The matching row of the [toy model](../results/early-checks.md#uniform-kick-with-particles), 300 to 600 Myr, gives 0.9%. The 100 to 300 Myr row gives 3%
* **Self-gravity.** The 0.9% figure uses a uniform kick in a fixed potential. With self-gravity, that difference disappears. A breathing kick with self-gravity gives a difference of 0.046 km/s/Myr at 300 to 600 Myr, which needs about 0.8%
* **Age of the disturbance.** In an N-body simulation, the disc moved coherently for at least 300 Myr before a clear spiral formed ([arXiv:2510.11801](https://arxiv.org/abs/2510.11801)). That could keep the steady-state errors large for longer. The same work revises the age of the disturbance to about 0.6 to 1.2 Gyr, which gives the errors more time to decay
* **Weaker breathing.** These figures use a 5 km/s kick and the 12 and 25 km/s pair. With a 2 km/s kick and the chemical pair, the need at 300 to 600 Myr is about 0.1% at 400 pc and 0.4% at 800 pc. If breathing is this weak and old, a detection at one location is unlikely, and many locations must be combined

Stage 1 tests this in more realistic cases.

The Deep Potential authors report gradient variations of about 20% between training runs. Averaging many runs and combining locations will help, but only with the random part. This is a main technical risk.

### Statistical-power shortfall and deferral

Measured counts and mock tests show that red clump stars inside the first-pass volume cannot reach the 1% target:

* **Sample-size wall.** The [full-height fit results](../results/full-height-fit.md) show that even the Cramér–Rao-optimal single-scale isothermal fit needs 111,000 high-α stars for a 1% error on the population difference, against an estimated 25,600 to 30,000 outside the development slice. That gives an error of about 1.9 to 2.1% (about 6% at $3\sigma$) before dust, tilt or selection
* **No gain from DR4 in the same volume.** The [count audit](../results/count-audit.md#where-stars-are-lost) and [DR4 checks](../results/errors-and-selection.md#star-counts-in-gaia-dr4) show that DR3 already has radial velocities for nearly every giant in that volume, and extending to $G_\text{RVS} = 14$ adds almost no red clump stars there
* **Estimator limits.** The isothermal fit fails bias checks by 7.5 to 9.5% under rising dispersion and population mixing. Any unbiased non-isothermal full-height estimator (such as a multi-isothermal distribution function or smooth spline Jeans model) has a variance at least as large as the isothermal Cramér–Rao bound; Wide Jeans already needs 268,000 high-α stars for 1%, and windowed `jeans_central` needs 3.6 to 4.1 million

**Decision.** Do not prototype a non-isothermal full-height Jeans estimator or benchmark broader DR4 tracer classes now. Stages 0 and 1 are the [core of the project](../project/question.md#purpose), and Stages 3 to 5 are follow-ups gated on the [Stage 1 decision rules](stages.md#stage-1-decision). If Stage 1 passes and real-data stages go ahead, choose between:

* **Upper limits with red clump stars,** scoping Stages 3 and 5 to upper limits or strong (~6% or larger) differences
* **Broader DR4 tracers or a larger volume,** using denser classes such as all red giant branch stars, subgiants, or main-sequence and turnoff stars (as in [Sivertsson et al. (2018)](https://arxiv.org/abs/1708.07836), [Schutz et al. (2018)](https://arxiv.org/abs/1711.03103) and [Deep Potential on Gaia DR3](https://arxiv.org/abs/2507.03742)), or combining multiple patches, paired with a non-isothermal full-height estimator or 6D normalising flows ([Green, Ting and Kamdar (2023)](https://arxiv.org/abs/2205.02244))

This change was made after seeing the first-pass results, the count audit, the DR4 development-slice counts and the full-height fit results.

