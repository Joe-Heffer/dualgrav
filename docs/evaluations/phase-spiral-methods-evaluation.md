# Phase-spiral methods: evaluation of the Consensus search

26 December 2026. Evaluates a consensus.app report on methods that infer the Milky Way’s vertical potential from time-varying structure. References are in `claude/phase-spiral-references.bib`.

## Verdict

The report is a useful reading list and an unreliable summary. Its largest fault is an omission. It says that methods recover the potential well in test-particle simulations and that self-consistent N-body runs “do not”. It missed two papers that ran the N-body tests and found errors of a few percent to about 10%.

For this project, the main finding is that a phase-spiral fit gives an estimate of the vertical potential that does not assume a steady state. It could expose errors that all populations share, which a comparison of populations cannot see.

## What the report missed

Widmark and co-authors published a four-part series on weighing the disc with the spiral. The report includes only Paper II.

| Paper | Test | Result |
|---|---|---|
| [Paper I](https://arxiv.org/abs/2102.08955) (2021) | Two main self-gravitating 1D simulations | Potential at 400 to 500 pc within 5% in the main runs. Errors of 6 to 10% where the spiral was less visible |
| [Paper III](https://arxiv.org/abs/2111.13707) (2022) | Gaia EDR3 proper motions, 1.4 to 3.4 kpc away | Disc weighed in distant regions. Accuracy not checked here |
| [Paper IV](https://arxiv.org/abs/2201.04637) (2022) | 3D simulation with a billion particles and a merging satellite | Potential at 1 kpc accurate to about 7%, with no sign of overall bias. About 8% at 800 pc, with a 2% bias towards steep potentials |

Paper IV also applied artificial extinction to six samples. The error was −0.5 ± 4.2%, so the method tolerated incomplete data well.

Limits on the Paper IV result:

* The 44 samples were chosen by eye, and unclean or multi-armed spirals were left out. The 7% applies to good spirals only
* The authors added a constant force to the true potential to allow for the satellite’s pull
* The figures are for the potential. The error in acceleration or density could be larger, and was not reported
* Neither Paper I nor Paper IV compares the method with a steady-state method on the same simulation

## Problems in the report

| Claim in the report | What the source says |
|---|---|
| N-body runs do not recover the input potential | The papers cited (Asano, Tavangar) measure the **age** of the spiral. They do not test recovery of the potential |
| Methods recover the potential “to high precision” in test-particle runs | True for both Guo methods. Each used one 500 Myr test-particle run with no self-gravity |
| ClearPotential is listed among phase-spiral methods | It assumes equilibrium and does not model the spiral. It does not answer the search question |
| ClearPotential agrees with pulsars at 21 of 24 systems, “supporting the equilibrium assumption” | It is within 2σ of both pulsar studies for 17 systems, one study only for 4, and neither for 3. The authors report mild evidence **for disequilibrium** |
| Guo (2026) finds 0.0097 M⊙/pc³ | This adds a rotation curve. The spiral alone gives 0.0076 (+0.0019, −0.0021) |
| `Widmark2021Weighing` is cited for several claims | Two papers share this key. The EDR3 density comes from Paper II. The breathing-mode bias comes from the steady-state DR2 paper |

The report also gives several densities without uncertainties, which hides how weak the comparison is.

## Local dark matter density

| Source | Density (M⊙/pc³) | Assumes a steady state? |
|---|---|---|
| Widmark Paper II (2021), spiral | 0.0085 ± 0.0039 | No |
| Guo (2022), density asymmetry and spiral | 0.0151 (+0.0050, −0.0051) | Partly. The value comes from the equilibrium background |
| Guo (2024), spiral crossings | 0.0150 ± 0.0031 | No |
| Guo (2026), spiral only | 0.0076 (+0.0019, −0.0021) | No |
| Guo (2026), spiral and rotation curve | 0.0097 (+0.0002, −0.0009) | For the rotation curve |
| ClearPotential (2025) | 0.0084 ± 0.0008 | Yes |

* **The two Guo spiral results differ by about 2σ** if treated as independent. They come from overlapping authors and both use Gaia DR3, so method choices probably matter more than the quoted errors suggest.
* **These are poor tests of the methods.** Each density also depends on a model of ordinary matter. In Paper II and ClearPotential, that model dominates the uncertainty.
* The range of 0.008 to 0.015 is a spread between analyses. It should not be read as an uncertainty.

## Sources of bias

* **Self-gravity.** It delays winding. Asano and Antoja find a coherent oscillation lasting at least 300 Myr before a clear spiral forms, and a lag of about 0.3 Gyr near the Sun. This revises the age to about 0.6 to 1.2 Gyr. The lag comes from one N-body run and varies from 0.2 to 0.4 Gyr within it. Their analytic model gives about 0.2 Gyr. The paper gives no damping rate. Tavangar et al. conclude that winding times are lower limits. Paper IV suggests that the effect on the potential is much smaller than the effect on the age, because age and potential shape are strongly degenerate in the fit.
* **Survey selection.** The spiral fit is fairly robust when the selection function is smooth. Metallicity spirals are more robust still, provided that selection does not depend on abundance (Frankel et al. 2025).
* **Dust.** Its effect on a fitted potential has been tested only with the simple extinction functions in Paper IV.
* **Distance errors.** I found no numerical test of their effect on the potential. Paper IV’s shifts in mid-plane height of ±50 pc gave errors of −0.4 ± 1.7%.
* **Binning.** Grouping stars by guiding radius traces a shallower potential. Ignoring this gives an underestimate of up to about 5% (Guo 2024).

## What this means for the project

### A check on shared error

The project’s main weakness is that agreement between populations hides any error they share. A phase-spiral fit has different failure modes, so it can act as a third estimate at the same place. Three estimates can then be compared: cold steady-state, hot steady-state and spiral.

It is not fully independent. It uses the same stars and assumes a static potential, so an error common to all three is still possible.

### Whether 7% is good enough

The toy model gives these steady-state errors at 400 pc after a uniform 5 km/s kick, as a share of the true acceleration of 1.54 km/s/Myr:

| Time after kick | Cold | Hot |
|---|---|---|
| 100 to 300 Myr | 12% | 4.5% |
| 300 to 600 Myr | 5% | 1.3% |

The dark matter in the model supplies 12%. A single spiral fit at 7% would therefore catch a large cold error and miss the hot error. Paper IV measured the potential at a greater height, so this is a rough comparison. Averaging many regions may help if the errors are independent, which is untested.

### The precision target is less certain

The original toy model has no self-gravity and starts mixing at once. In the N-body run, the disc first moves coherently for about 300 Myr. A 1D check with approximate self-gravity (`claude/self-gravity-decay-check.py`) suggests that the older age gives **no extra decay**. Errors stay large during the lag, then fall at close to the usual rate. The published ages of 300 to 900 Myr are winding times, so they remain the right index for the table of errors.

Uniform 5 km/s kick, 400 pc, errors as a share of the true acceleration (1.38 km/s/Myr in this self-consistent disc). The last column is the precision needed per population for 3σ:

| Model | Lag (Myr) | Window of 300 to 600 Myr | Cold | Hot | Precision needed |
|---|---|---|---|---|---|
| Frozen gravity | 0 | Either | 6.5% | 1.5% | 1.2% |
| Self-gravity, three settings | 240 to 430 | Winding time | 5.3 to 7.7% | 1.6 to 2.1% | 0.9 to 1.4% |
| Self-gravity, three settings | 240 to 430 | True time since the kick | 17 to 18% | 9 to 13% | 3.1 to 3.3% |

* **The wide range of winding times matters more than self-gravity.** At 600 to 900 Myr of winding, the need tightens to 0.3 to 0.4% with self-gravity, and 0.4% without.
* **Shared error is large during the lag.** At 100 to 300 Myr of true time, both populations are wrong by 13 to 17% and differ by 3 to 7%. Averaging estimates above and below the plane cuts each error to about 1%, because the plane moves almost as a unit.
* **A breathing kick shows no useful delay.** Its errors match the frozen-gravity case at equal true time, so the lag should not be added for breathing motion.
* **Limits.** One dimension, one kick strength, one height, and a crude treatment of horizontal motion that sets the lag. There is no gas, live halo or second satellite passage. The 3D simulation must confirm the result.

Asano and Antoja expect the lag to be shorter in hotter discs, though they did not test this. Whether hot and cold populations in the same disc lag differently is a question Stage 1 can answer.

### Public simulations

* **Asano et al. (2025).** 200 million disc particles, with data listed at galaxies.astron.s.u-tokyo.ac.jp/data/mwsgr
* **Hunt et al. (2021), model M1.** Used by Tavangar et al. and linked through SciServer. Paper IV used a billion-particle simulation by Hunt et al., which may be from the same set

I have not opened either data set. Neither is known to have separate stellar populations. Hot and cold samples could be made by weighting particles by their vertical action before the disturbance, then keeping the weights fixed.

### Novelty

I found no paper that compares a spiral-based potential with steady-state results from separate populations. This rests on a few searches, so it is provisional. The closest paper found, Tian et al. (2026), infers no potential and does not overlap with the idea. It is evaluated below.

## Tian et al. (2026): the spiral in stars of different ages

[arXiv:2612.28792](https://arxiv.org/abs/2612.28792), version 1, 17 December 2026. Read in full from the PDF.

**What it does.** It splits 4.4 million stars within 1 kpc of the Sun’s Galactic radius into six age groups. It maps the spiral in each and measures its strength with a Fourier ratio, m1/m0. It does not infer a potential, an acceleration or a vertical frequency.

**What it claims.** The spiral is weak or absent in stars younger than 1.3 Gyr, clear from 1.3 to 3 Gyr, and still visible at 8 to 13 Gyr. The authors take this as a sign that the disturbance happened within the past 1.3 Gyr.

### Problems with the dating argument

* **The Fourier ratio does not show an absence.** For number density in Figure 4, the youngest group scores about 0.15. The 5 to 8 Gyr group scores about 0.14 and the oldest about 0.12, yet a spiral is claimed in both. There are no error bars or zero-signal baseline.
* **The youngest group is barely resolved.** All groups are scaled by the spread of the full sample, so the youngest stars fill only the centre of the map. The smoothing width is 0.6 of that spread, similar to the size of the group itself.
* **The mock test is easier than the real case.** The mock stars are scaled by their own spread, so they fill the map. The mock also imposes a spiral of 1.8 turns.
* **Cold stars should wind less.** In this project’s toy potential, the typical spread in frequency (16th to 84th percentile) gives 0.45 turns after 500 Myr at 8.6 km/s, the dispersion used in the mock. It gives 1.5 turns at 18 km/s. A weak spiral in young stars could therefore reflect their small orbits, whatever their birth date. The estimate ignores self-gravity. Script: `claude/phase-winding-check.py`.
* **The mock is not in balance.** It combines 8.6 km/s with a scale height of 280 pc, a spread in height of about 400 pc. In the toy potential, 8.6 km/s gives about 120 pc.
* **The timing limit is loose.** The authors accept that the event could be as recent as about 0.8 Gyr ago, and that they cannot reliably constrain its date within the past 1.3 Gyr. Typical age errors are 25%.

The survival of the spiral in old stars is the stronger result. The large sample shows it directly.

### What it means for this project

* **Very young stars are a risk.** Stars born after the disturbance did not feel it directly. Mixing them into the cold population breaks the assumption that both populations respond to the same event.
* **Spiral fits need many stars.** At 3 to 5 Gyr, about 20,000 stars were marginal. At 8 to 13 Gyr, the spiral was hard to see with 79,000 stars and visible with 1.16 million. These figures concern visibility. A fitted potential may need more.
* **The hot population is the hard case.** H5 needs the spiral check most for the error left in the hot population, where the spiral is faintest. Fitting the spiral in stars of intermediate dispersion, at the same place, may work better.
* **The age catalogue is not yet published.** The main sample is cited as “in prep”.

## What was checked

* **Read in full:** Tian et al. (2026). Values from its Figure 4 were read by eye
* **Read by automated extraction from the full text:** Widmark I and IV, Guo (2024), Asano, Tavangar, Haines, Frankel (2025), ClearPotential, and the first third of the web page for Guo (2026). Check figures against the PDFs before quoting them in a paper
* **Checked from abstracts or search extracts:** Widmark II, III and 2026, Guo (2022), Antoja (2023)
* **Not checked:** Frankel (2023), Price-Whelan (2025), Gilman (2025), Grand (2023) and the claims in Frankel (2026)
