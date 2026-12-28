# Early checks

These results come from scripts written before the package. **This package reproduces only some of them**, and [most of the scripts are not in the repository](#scripts-and-notes-behind-these-results). Treat them as a guide to the design of [Stage 1](../study/stages.md), not as measurements of the Milky Way.

* The cold population has a velocity dispersion of 12 km/s and the hot one 25 km/s, unless stated
* Error means the estimate minus the true acceleration, in km/s/Myr
* The noise-free check and the two-sided averaging use a least-squares fit. The estimator behind the realistic breathing table was not recorded, but least squares [reproduces it](toy-models.md#weak-breathing-and-close-populations)
* The potential is fixed, except under [averaging the two sides of the plane](toy-models.md#averaging-the-two-sides-of-the-plane) and [Realistic breathing strengths and dispersions](#realistic-breathing-strengths-and-dispersions), which include self-gravity

## Summary

* **The error can matter.** For the first 300 Myr after a 5 km/s kick, the cold error is about as large as the whole dark matter contribution at 400 pc
* **A uniform kick is invisible to the test.** With self-gravity, both populations have the same error. Averaging the two sides of the plane removes almost all of it
* **A breathing kick is visible.** Averaging does nothing, and the population difference responds. It barely corrects the error
* **Realistic populations give a weaker signal.** Splits by age or chemistry reduce it by a factor of 1.5 to 3.4
* **Slow forcing is mostly missed.** It gives small errors that both populations share

## Uniform kick with particles

This simulation has 4 million test particles per population, moving vertically in a fixed disc and halo potential. Both populations received a uniform 5 km/s kick.

At 400 pc above the plane, the true acceleration is 1.54 km/s/Myr, of which the dark matter in the model supplies 0.19.

| Time after kick | RMS error, cold | RMS error, hot | RMS difference | Correlation of difference with cold error | Correlation expected if the errors were unrelated |
|---|---|---|---|---|---|
| 0 to 100 Myr | 0.24 | 0.18 | 0.12 | 0.70 | 0.80 |
| 100 to 300 Myr | 0.18 | 0.07 | 0.19 | 0.94 | 0.94 |
| 300 to 600 Myr | 0.06 | 0.01 | 0.06 | 0.97 | 0.97 |

* **The error can matter.** For the first 300 Myr, the cold population’s error is about as large as the whole dark matter contribution at this height.
* **The correlations are not evidence that the test works.** The difference contains the cold error, so the two correlate automatically. Unrelated errors of the same sizes give nearly the same values.
* **Early on, the errors are shared.** The correlation between the cold and hot errors is 0.87 in the first 100 Myr. The difference then misses much of the error.
* **Two populations do not give a useful correction by themselves.** The best linear correction leaves about the same residual as using the hot population alone (0.06 against 0.07 at 100 to 300 Myr).

The simulation has sampling noise. With no kick, it gives a scatter of about 0.01 for the hot population at 400 pc, as large as its late-time error, and 0.08 for the cold population at 800 pc.

## Noise-free check

An exact calculation, with no particle noise, extends these results to a breathing kick and to a combined sample with equal total numbers of both populations. It uses a weighted least-squares fit, so its figures differ slightly from the table above. Values are for 400 pc.

| Kick (5 km/s) | Time (Myr) | RMS error, cold | RMS error, hot | RMS error, combined | RMS difference | Correlation of difference with hot error | Correlation of difference with combined error |
|---|---|---|---|---|---|---|---|
| Uniform | 0 to 100 | 0.24 | 0.18 | 0.20 | 0.11 | 0.36 | 0.54 |
| Uniform | 100 to 300 | 0.18 | 0.07 | 0.12 | 0.16 | −0.08 | 0.67 |
| Uniform | 300 to 600 | 0.08 | 0.02 | 0.06 | 0.06 | 0.97 | 0.97 |
| Breathing | 0 to 100 | 0.26 | 0.15 | 0.19 | 0.17 | 0.33 | 0.69 |
| Breathing | 100 to 300 | 0.14 | 0.03 | 0.09 | 0.12 | 0.45 | 0.96 |
| Breathing | 300 to 600 | 0.06 | 0.01 | 0.04 | 0.04 | 0.86 | 0.99 |

* **The difference can say nothing about the hot error.** This happens at 100 to 300 Myr after a uniform kick. Across heights in a single snapshot, the typical correlation between their sizes is then also about zero.
* **It does better later and for breathing modes.** The hot error is small by then. These correlations are descriptive, and Stage 1 must test prediction on held-out runs.
* **The combined result depends on the mix and the height.** At 800 pc, 100 to 300 Myr after a uniform kick, the correlation with the combined error falls to 0.06.
* **The hot population’s advantage depends on the loss.** With an absolute-value loss, its error at 100 to 300 Myr after a uniform kick rises from 0.07 to 0.17. This is a simple stand-in for Deep Potential’s loss, fitted one point at a time.

The 5 km/s breathing kick starts at 10 km/s/kpc near the plane. This is above the 4 to 8 km/s/kpc quoted by Banik et al. A 3 km/s kick, or 6 km/s/kpc, gives a difference of 0.08 at 100 to 300 Myr.

## Pointwise and abundance check

A further noise-free check confirms the argument under [What a second population adds](../project/theory.md#what-a-second-population-adds). Cold, hot and abundance-based estimates agree at each point to better than 0.001, while the typical pointwise error is 0.2 to 0.5.

An abundance-based estimate does not remove the error. At 400 pc, 100 to 300 Myr after a uniform kick, its RMS error is 0.20, against 0.18 for the cold population and 0.07 for the hot one. This is a local fit weighted by star counts. OTI fits a smooth model to a whole region, so its error could differ.

The package [reproduces the figure of 0.20](estimator-checks.md#the-early-figures).

## Which population is best

The noise-free model was run for eight dispersions from 8 to 45 km/s.

* **With disequilibrium alone, hotter is usually better.** This holds for most heights and times with every estimator tested. The 1D model leaves out tilt, so it favours hot stars by construction.
* **Selection and tilt errors grow as $\sigma^2$.** With a 10% per kpc selection gradient, 30% of the tilt left uncorrected and 1 million stars per population, 25 km/s is best in 13 of 24 cases, a cooler population in 8 and a hotter one in 3. The 45 km/s population is never best.
* **Cooler populations win late and near the plane.** At 400 pc, 600 to 1,000 Myr after a uniform kick, the best is 16 km/s, with a total error of 0.035 against 0.073 at 25 km/s.

The assumed errors are illustrative, so the best dispersion for real data is not yet known. The package has [its own version](errors-and-selection.md#which-population-is-best).

## Continuing disturbance check

A slow, repeating vertical force was added to the toy model to imitate stars drifting through spiral arms. Its strength is 10% of the disc’s own force, or 0.135 km/s/Myr at 400 pc. Both populations feel the same force. The error is measured against the total acceleration at that moment, including the spiral’s part.

| Forcing period (Myr) | Height (pc) | RMS error, cold | RMS error, hot | RMS difference | Correlation of cold and hot errors |
|---|---|---|---|---|---|
| 100 | 400 | 0.074 | 0.084 | 0.089 | 0.61 |
| 100 | 800 | 0.101 | 0.232 | 0.238 | 0.29 |
| 150 | 400 | 0.015 | 0.016 | 0.005 | 0.94 |
| 150 | 800 | 0.034 | 0.037 | 0.018 | 0.87 |
| 300 | 400 | 0.003 | 0.003 | under 0.001 | 1.00 |
| 300 | 800 | 0.007 | 0.006 | under 0.001 | 1.00 |

* **Slow forcing gives small, shared errors.** The population difference misses most of them.
* **The hot population is not always safer.** At a 100 Myr period and 800 pc, its error is more than twice the cold one.
* **The 1D model does not reproduce the weaker breathing of old stars.** From 150 Myr upwards, both populations breathe almost equally. The observed trend probably needs horizontal motion.
* **Unequal forcing helps the test.** Halving the force on the hot population raises the correlation between the difference and the hot error to between 0.80 and 0.99. The halving is arbitrary.

This force reverses sign across the plane, so averaging the two sides would not reduce these errors.

The package now has [its own version of this check](toy-models.md#continuing-force). It reproduces the figures at 150 and 300 Myr if the force starts gradually. It does not reproduce the hot errors at 100 Myr, so the second point above is not confirmed at that period.

This check has no self-gravity, horizontal motion or noise. Numerical convergence was checked only at 300 Myr.

## Realistic breathing strengths and dispersions

The self-gravitating 1D model was run with weaker breathing kicks and more dispersions. Values are for a 2 km/s kick. At 100 to 300 Myr, this gives gradients of 0.5 to 2.0 km/s/kpc for dispersions of 12 to 25 km/s. Differences are RMS values, as a share of the true acceleration.

| Height (pc) | Time (Myr) | 12 and 25 km/s | 16 and 21 km/s (age) | 19 and 37 km/s (chemistry) |
|---|---|---|---|---|
| 400 | 100 to 300 | 4.8% | 1.9% | 2.6% |
| 400 | 300 to 600 | 1.7% | 0.5% | 0.5% |
| 800 | 100 to 300 | 7.0% | 2.8% | 4.6% |
| 800 | 300 to 600 | 4.5% | 1.5% | 1.5% |

* **The usual splits give a smaller signal.** Compared with 12 and 25 km/s, it is 1.5 to 3.4 times smaller. The chemical dispersions are published values for red clump stars. The age values were read from a figure and are approximate.
* **Error follows breathing strength.** Each 1 km/s/kpc of breathing gradient goes with a typical error of about 3 to 5%. A 10% error therefore needs roughly 2 to 3 km/s/kpc or more. This holds for free oscillation after a kick, and not for slow forcing.
* **Greater height helps.** The signal at 800 pc is 1.5 to 3 times that at 400 pc.

The package now [reproduces this table and the range of gradients](toy-models.md#weak-breathing-and-close-populations).

This check has no tilt, selection or star-count noise. With no kick, the numerical noise in the differences is 0.1 to 0.5%.

## Conditional method check

A 1D test compared a normal fit, where the density is known, with a conditional fit, where it is free. The potential is fixed and there is no noise.

* **It increases the disequilibrium error.** At 400 pc, 100 to 300 Myr after a breathing kick, the hot error rises from 0.034 to 0.230 and the cold error from 0.144 to 0.451. The penalty is small by 600 to 1,000 Myr.
* **A successful fit is not evidence that it works.** A single-dispersion population gives no unique answer in a steady state. After a kick it does, because the disturbance supplies the non-Gaussian shape.

The package [reproduces the first point](estimator-checks.md#the-early-figures) at 100 to 300 Myr, with a time between snapshots that was found afterwards.

## Li and Widrow (2021) cold and hot fits

`scripts/li_widrow_force_check.py` reproduces the vertical force curves from Tables 2 and 3 of Li and Widrow (2021), [arXiv:2101.07080](https://arxiv.org/abs/2101.07080), using `KuijkenGilmorePotential.from_frequencies`. The full-sample Table 2 fit gives $F_z = 1307.5$, $1930.3$ and $2454.8$ (km/s)²/kpc at 0.5, 1.0 and 1.5 kpc (published: $1294 \pm 16$, $1914 \pm 35$ and $2438^{+102}_{-114}$) and a midplane density of 0.0666 $M_\odot$/pc³ (published: $0.067^{+0.004}_{-0.003}$).

Parameter covariances are not published, so the table reports both an uncorrelated linear 1σ error on cold minus hot and a worst-case correlation envelope over $|\rho_{ij}| \le 1$.

| Height (pc) | Full ((km/s)²/kpc) | Cold | Hot | (Cold − hot) / hot | Cold − hot (km/s/Myr) | Uncorr. 1σ ((km/s)²/kpc) | Envelope 1σ |
|---|---|---|---|---|---|---|---|
| 200 | 684.6 | 749.4 | 604.8 | +23.9% | +0.148 | 123.7 | 270.9 |
| 400 | 1140.4 | 1108.3 | 1103.6 | +0.4% | +0.005 | 215.9 | 490.0 |
| 500 | 1307.5 | 1253.5 | 1302.1 | −3.7% | −0.050 | 253.6 | 582.0 |
| 800 | 1704.0 | 1658.3 | 1730.5 | −4.2% | −0.074 | 360.3 | 822.4 |
| 1000 | 1930.3 | 1919.7 | 1921.6 | −0.1% | −0.002 | 427.8 | 958.8 |
| 1500 | 2454.8 | 2565.5 | 2240.7 | +14.5% | +0.332 | 586.7 | 1246.4 |

The central values match the +24% difference at 200 pc and agreement within 5% at 800 pc quoted in [Prior work](../project/prior-work.md). The parameter uncertainties are large without the published covariance matrix, so this check confirms the published curve shapes rather than their significance.

## Scripts and notes behind these results

The project draws on scripts and notes from an earlier folder. Only two of the scripts are in this repository so far. Results that rest on the others cannot yet be reproduced from their original code.

### Scripts

| Script | What it does | In the repository |
|---|---|---|
| `dual-species-toy-simulation.py` | The original particle simulation | [Yes](https://github.com/Joe-Heffer/dualgrav/blob/main/archive/dual-species-toy-simulation.py) |
| `dual-species-diagnostic-checks.py` | The noise-free check, false-signal estimates and $\sigma^2$ fit | [Yes](https://github.com/Joe-Heffer/dualgrav/blob/main/archive/dual-species-diagnostic-checks.py) |
| `phase-winding-check.py` | How far the spiral should wind at each velocity dispersion | No, but its figures are [reproduced](toy-models.md#how-far-the-spiral-winds) |
| `abundance-contour-check.py` | Pointwise errors for each population, and an abundance-based estimate | No, but the abundance figure is [reproduced](estimator-checks.md#the-early-figures) |
| `baseline-population-check.py` | Error against velocity dispersion, with selection, tilt and noise added | No, but its errors are [reproduced](errors-and-selection.md#which-population-is-best). Its count of best cases is not |
| `driven-disturbance-check.py` | Errors under a continuing spiral-like force | No, but its table is [partly reproduced](toy-models.md#continuing-force) |
| `north-south-averaging-checks.py` | Averaging the two sides of the plane, with and without self-gravity | No, but its figures are reproduced [except one](toy-models.md#the-mixed-kick-figure) |
| `conditional-method-check.py` | Fits with the density left free, and two populations with shared selection | No, but the breathing figures for a free density are [reproduced](estimator-checks.md#the-early-figures) with a different time between snapshots |
| `li-widrow-force-check.py` | Accelerations from the published cold and hot fits | No, but reproduced from Table 3 of Li and Widrow (2021), [arXiv:2101.07080](https://arxiv.org/abs/2101.07080), in `scripts/li_widrow_force_check.py` |
| `observed-breathing-check.py` | Errors and population differences for weak breathing and realistic dispersions | No, but its table is [reproduced](toy-models.md#weak-breathing-and-close-populations) |
| `dr4-velocity-error-check.py` | False population differences from Gaia DR4 velocity errors | No. It is replaced by [measured errors](errors-and-selection.md#gaia-dr4) |

### Notes

The report on population disagreement is in the repository:

* [`report.md`](../evaluations/population-disagreement/report.md) and [`citing-papers.md`](../evaluations/population-disagreement/citing-papers.md) support [Comparing populations](../project/prior-work.md#comparing-populations) and [Limits of the searches](../project/prior-work.md#limits-of-the-searches)

None of these is in the repository:

| File | Supports |
|---|---|
| `baseline-population-evaluation.md` | [Which population is best](#which-population-is-best) |
| `novelty-report-evaluation.md` | [Limits of the searches](../project/prior-work.md#limits-of-the-searches) |
| `orbital-torus-imaging-evaluation.md` | [Orbital Torus Imaging](../project/prior-work.md#orbital-torus-imaging) |
| `phase-spiral-methods-evaluation.md` | [Methods that use the phase spiral](../project/prior-work.md#methods-that-use-the-phase-spiral) |
| `population-vertical-motion-evaluation.md` | [Vertical motion by population](../project/prior-work.md#vertical-motion-by-population) |
| `selection-free-methods-evaluation.md` | [Methods that avoid the spatial selection function](../project/prior-work.md#methods-that-avoid-the-spatial-selection-function) |
| `uniqueness-evaluation.md` | [When one snapshot fixes the acceleration](../project/theory.md#when-one-snapshot-fixes-the-acceleration) |
| `phase-spiral-references.bib` | [Phase-spiral papers](../project/prior-work.md#phase-spiral-methods) |

When a file is found, put scripts in `archive/`, notes in `docs/evaluations/` and `.bib` files in `docs/literature/`.
