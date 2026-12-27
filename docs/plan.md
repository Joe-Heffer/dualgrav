# Project plan: dual-species gravimetry of the Milky Way

Version 2.14, 27 December 2026.

## Changes since version 2.13

* Added a working approach: build a rough end-to-end version first, then improve it in layers in one repository.
* Moved a first use of real data ahead of Stage 1, on a development slice only.
* Added code and derived data as required outputs. New observations are a later goal.
* Kept the stages and decision thresholds unchanged.

## Changes since version 2.12

* Added an evaluation of the novelty search, and narrowed the seven claims. None was found fully done.
* Recorded the Stage 0 literature condition as provisionally met. NASA ADS has not been searched.
* Corrected the Sivertsson et al. (2018) entry. Their two populations disagree only when tilt is included.
* Marked the Li and Widrow agreement above 400 pc as unreliable, because the authors later reported a 10 to 30% force difference.
* Added results by local density and the Banik et al. dispersions to Stage 1, and a budget of causes to Stage 2.
* Kept the decision thresholds unchanged.

## Changes since version 2.11

* Added a theory section on when one snapshot fixes the acceleration. Extra populations do not remove the need for assumptions about how the stars are changing.
* Removed “one common disturbance” as a sufficient constraint for model 5, and added a test that any constraint must pass.
* Restated H3 for a named class of disturbances.
* Added a report of model 4’s population weights, and a version with weights chosen on training runs.
* Added a range of allowed accelerations to H4 and Stage 5.
* Kept the decision thresholds unchanged.

## Changes since version 2.10

* Added Gaia DR4 velocity errors by magnitude, and the false population difference they cause.
* Added provisional brightness and temperature limits for the DR4 sample.
* Kept the decision thresholds unchanged.

## Changes since version 2.9

* Added an evaluation of the search on vertical motion by population. No study found measures breathing by population across the disc.
* Widened the range of breathing strengths in Stage 1, because most reported values are weaker than assumed.
* Added pairs of populations with realistic dispersions, and a second height of 800 pc.
* Added a count of cases with errors above 10%, which the second Stage 1 threshold depends on.
* Kept the decision thresholds unchanged.

## Changes since version 2.8

* Corrected the use of Li and Widrow (2021). Their cold and hot samples differ in midplane density, but their central accelerations nearly agree from 400 to 1,000 pc.
* Added a rule to compare accelerations at several heights, and not only density at the plane.
* Added evidence that single-abundance populations are close to Gaussian, which weakens the case for the conditional method.
* Added the number of stars with velocities in Gaia DR4.
* Kept the decision thresholds unchanged.

## Changes since version 2.7

* Added an evaluation of methods that avoid the spatial selection function. The plan keeps modelling selection.
* Added toy results for the conditional method, and for two populations that share one selection function.
* Added a requirement for three populations when separating selection from disequilibrium.
* Split null test 2 into steps, and added velocity errors as a source of false differences.
* Added Li and Widrow (2021) to the prior work and to Stage 2.
* Kept the decision thresholds unchanged.

## Changes since version 2.6

* Added toy results on averaging the two sides of the Galactic plane, with and without self-gravity.
* Added a two-sided average of the best single population (model 9). It is now the baseline to beat for acceleration, reported beside model 3.
* Narrowed the main role of the two-population test to detecting breathing modes. Correction is still tested, but looks unlikely to pass.
* Kept the 20% thresholds, which now refer to model 9.

## Changes since version 2.5

* Added a toy result for a continuing, spiral-like force.
* Added a continuing disturbance to Stage 1, in 1D and in 3D.
* Added Ghosh et al. (2022) to the related work.

## Changes since version 2.4

* Replaced the hottest population with the best single population as the baseline (model 3). It is chosen on training simulations for each method and height.
* Kept the 25 km/s population as a fixed reference.
* Added toy results on how the best dispersion depends on tilt, selection and noise.
* Added a sweep over velocity dispersion to Stage 1.
* Changed how model 8 is scored, because a strong signal does not mean a large error.
* Kept the 20% thresholds, which now refer to the new baseline.

## Changes since version 2.3

* Added Orbital Torus Imaging (OTI) to the prior work and the Stage 0 novelty check.
* Added a toy result: in one dimension, populations differ only in how they weight velocity.
* Added a single-population velocity test (model 8) as a required baseline in Stage 1.
* Added a 3D test of whether populations have different contour shapes. The case for using two populations now depends on it.
* Added an abundance-based selection check, and a note on the slope of the rotation curve.
* Kept the numerical Stage 1 thresholds, and added a condition for using two populations.

## Changes since version 2.2

* Read Tian et al. (2026) on the spiral in stars of different ages. It infers no potential, so it does not affect the project’s novelty.
* Added a check on very young stars, which may have formed after the disturbance.
* Added sample size and dispersion limits for phase-spiral fits.

## Changes since version 2.1

* Added phase-spiral fits as a check on the error that populations share (H5, model 7).
* Extended the Stage 1 simulations to 1.5 Gyr, because self-gravity delays the winding of the spiral.
* Named two candidate public 3D simulations.
* Marked the 0.9% precision target as less certain.
* Kept the Stage 1 decision thresholds unchanged.

## Changes since version 2

* Added noise-free toy results for the hot and combined errors, and for a breathing kick.
* Added estimates of false signals from selection and smoothing.
* Added three null tests, because random splits miss effects that depend on velocity dispersion.
* Added a σ² test for selection effects, with its limits.
* Added a 2D flow test at the start of Stage 3.

## Changes since version 1

* The central idea was published by Banik et al. (2017). The research question now asks how well the test works and what it misses.
* H1 uses a new measure. The correlation used in version 1 is high even for unrelated errors.
* A test for shared error comes first, before any flows are trained.
* The precision target is now about 0.9% per population, down from 3%.
* H4 no longer relies on the May 2026 MOND result.

## Research question

When stellar populations disagree about the Milky Way’s gravity, how much of the disagreement is caused by disequilibrium, and how much of the true error does it miss?

The follow-on question is how much the missed error affects measurements of local dark matter.

## Working approach

The project lives in one repository and grows in layers. Papers are written from it when a layer answers a question. Start with a thin version of the whole chain, review the draft output, and then improve the weakest step.

### First pass

1. **Data:** a small Gaia DR3 sample of red clump stars near the Sun, split into two populations by chemistry
2. **Method:** a simple Jeans estimate of vertical acceleration for each population
3. **Check:** the same code run on a toy mock with a known answer
4. **Output:** one figure and a data table showing the difference between populations, with rough error bars
5. **Draft:** a short write-up with a list of what is not yet trusted

The first pass does not model selection properly and supports no claim about gravity. The Stage 1 decision rules still govern any move to flows.

**Development slice.** Define it before downloading data. Use only this slice until the analysis choices are fixed, and leave it out of the final result, so that early looks cannot tune the answer.

### Layers

1. Forward model: 1D discs, fixed and self-gravitating, with kicks and forcing
2. Estimators: Jeans and pointwise methods
3. Errors and selection: noise, tilt and incompleteness
4. Experiments: the Stage 1 comparisons
5. Extensions: 3D simulations, flows and the full Gaia data

A data layer runs alongside these from the start. Each layer has tests, and later work depends only on tested parts.

### Outputs

* Code and a simulation suite, from the first pass
* A documented star sample with population labels and selection functions
* Maps of where populations disagree, once the method has passed its tests
* New observations, such as spectra to check velocities or abundances. Choose targets after Stage 2 shows which error matters most. Check existing survey archives first

## The idea

Stars reveal the Galaxy’s gravitational field through their positions and velocities. Most methods assume that the stars are in a steady state. The Galaxy is disturbed, so the answer contains an error.

Atom interferometers compare two species in the same field to separate gravity from other effects. Here, two stellar populations play the part of the two species. At the same place they feel the same acceleration, so the difference between their inferred accelerations contains no gravity. It contains only disequilibrium, selection effects and method error.

This holds in any theory of gravity where stars of different types fall at the same rate.

The weakness is that any error shared by both populations also cancels. Agreement between populations is therefore not proof that the answer is right.

The main use of the test is now to detect breathing modes, where the two sides of the plane move in opposite directions. When the whole disc moves together, averaging the two sides removes most of the error with one population, and the population difference can miss it completely.

## What is already known

* **Banik, Widrow and Dodelson (2017)** proposed the test. They simulated a self-gravitating disc in one dimension with a breathing mode, and fitted each tracer population separately.
    * At one snapshot, three populations gave forces that agreed to about 5%, while all three were about 20% from the truth.
    * Across eight populations, the inferred force typically varied by about 5%, and by more than 10% in one snapshot.
    * They re-examined 43 abundance-selected populations from Bovy and Rix (2013). The results were consistent with no trend, with uncertainties of 10 to 20%.
    * They suggest that agreement between tracers would show the answer is robust. Their own 5% and 20% figures suggest this needs testing.
* **Sivertsson et al. (2018)** found inconsistent dark matter densities from α-young and α-old stars when tilt of the velocity ellipsoid was included: 0.46 and 0.73 GeV/cm³. Without tilt, the values were 0.48 and 0.46. They estimate that the rotation curve term is small near the plane. They discuss disequilibrium, distance errors and contamination without testing them.
* **Sivertsson et al. (2022)** tested steady-state methods on two simulated galaxies. They mention comparing tracer populations as a way to estimate the time-dependent term, but do not try it.
* **Cheng et al. (2024)** found different surface densities from chemically selected thin and thick disc stars. Changing the density law, the dispersion fit and the tilt did not explain it, and including tilt reversed the direction of the dark matter discrepancy. They found no significant change with Galactic longitude. They discuss disequilibrium only qualitatively.
* **Haines et al. (2019)** compared the two sides of the plane in a simulated disturbed disc. At average density the sides disagree, but their average is close to the truth. In underdense regions both sides agree and are too high, by up to a factor of 1.5. They give no table of the remaining error, and do not compare populations.
* **Donlon, Widrow and Chakrabarti (2026)** call disequilibrium an “entirely plausible” explanation for the Cheng result.
* **Donlon, Chakrabarti and D’Onghia (2026)** found that steady-state modelling overestimates dark matter in a simulated disturbed disc, by a median of about 51% in underdense regions. They do not compare tracer populations.

### Methods that use the phase spiral

These methods infer the vertical potential from the shape of the spiral, without assuming a steady state. Details and checks are in `claude/phase-spiral-methods-evaluation.md`.

* **Widmark et al. (2021, Paper I)** recovered the potential at 400 to 500 pc within 5% in the main runs of self-gravitating 1D simulations, and within 6 to 10% where the spiral was less visible.
* **Widmark et al. (2022, Paper IV)** recovered the potential at 1 kpc to about 7% in a 3D N-body simulation, with no sign of overall bias. The 44 samples were chosen by eye for clean spirals.
* **Asano and Antoja (2026)** and **Tavangar et al. (2026)** found that self-gravity delays winding. They tested the age of the spiral. They did not test the potential.

### Orbital Torus Imaging

OTI infers acceleration from the pattern of mean abundance in position and velocity. It assumes a steady state. Details are in `claude/orbital-torus-imaging-evaluation.md`.

* **Horta et al. (2024)** applied it to vertical motion and found a local dark matter density of 0.011 ± 0.002 M⊙/pc³. They computed profiles for six abundance ratios, but gave no numerical comparison between them. They saw a spiral in some residuals and set it aside as small.
* **Price-Whelan et al. (2025)** set out the general vertical model.
* **Oeur et al. (2025)** tested it on one simulated galaxy with no current satellite interaction. The acceleration was within 1σ in 12 of 16 volumes, with a median difference of about 14 to 15%. Volumes with older stars and larger scale heights did worse. The authors blame coupling between radial and vertical motion. They compared volumes, and did not split the stars within a volume.
* **Horta et al. (2026)** applied the method to the rotation curve.

### Methods that avoid the spatial selection function

Details are in `claude/selection-free-methods-evaluation.md`.

* **Kalda and Green (2512.02115)** learn velocities at each position, p(v|x), so a purely spatial selection function drops out. The true density becomes an extra unknown. The method was tested on one steady, isotropic mock.
* **It needs velocity distributions that are not Gaussian.** For a Gaussian population with constant dispersion, any acceleration can be matched by some density.
* **Das et al. (2026)** found that the velocity shape carries about 1% of the constraint on dark matter density in 1D mocks, and star counts more than 96%.
* **Bovy et al. (2012)** found that the dispersion of single-abundance groups changes by only 0.3 ± 0.2 km/s/kpc with height. In a simple steady model, that implies distributions very close to Gaussian, so the conditional method looks unsuitable for them.
* No paper found applies p(v|x) to separate populations.

### A cold and hot comparison in density

**Li and Widrow (2021)** split Gaia giants by the size of their radial motion. The two halves gave midplane densities of 0.094 (σ_z = 12.0 km/s) and 0.058 M⊙/pc³ (15.1 km/s). They blame coupling between radial and vertical motion, so a cold and hot disagreement need not mean disequilibrium.

The accelerations are much closer. Calculated from their central values, the two halves agree within about 5% from 400 to 1,000 pc, but differ by 24% at 200 pc. The uncertainty on this comparison is not known, because the paper does not give the correlations between its fitted values. The check is in `claude/li-widrow-force-check.py`.

**Do not rely on this agreement yet.** Li and Widrow (2022) say that the vertical forces from the two halves differed by 10 to 30%, and blame the one-dimensional approximation. The passage read does not give the heights. The fitted parameter samples are needed to settle this.

### Tests on one population

* **An et al. (2021)** proposed that residuals which vary with velocity at one place would reveal disequilibrium. They tested their method only on steady mocks.
* **ClearPotential (2025)** measures the spread of the steady-state residual over velocity, and applies it to Gaia DR3. The authors say larger values may come from dust. They do not calibrate it against a known acceleration error, or compare populations.

### Vertical motion by population

Details are in `claude/population-vertical-motion-evaluation.md`.

* **Ghosh et al. (2022)** give the only breathing gradients by age found so far: about 1.6, 2.3 and 1.0 km/s/kpc for young, intermediate and old stars. They come from one small region, chosen for its strong signal.
* **Ding et al. (2021)** report breathing of about 5 km/s at 1 kpc height, for 8 to 10 kpc from the Galactic centre. They see little dependence on metallicity except near the Sun.
* **Zhou et al. (2026)** find that stars of 2 to 6 Gyr move upwards about 1.5 ± 0.5 km/s faster than younger stars at 9 to 12 kpc. This averages both sides of the plane, so it is not a measure of breathing.
* No study found uses these differences to test or correct vertical acceleration. The search screened mostly on titles.

### Limits of the searches

The Elicit report missed the Banik, Sivertsson and Cheng papers. Its three sources compare sky regions, simulated halo tracers, and streams with pulsars. None compares accelerations from separate stellar populations in the Milky Way.

A later novelty search traced the papers citing Banik et al., Sivertsson et al. (2018), Cheng et al., Horta et al. (2024) and Price-Whelan et al. (2025), 216 in all. It did not use NASA ADS, about 100 papers were checked by title and keyword only, and none was read in full. Details and corrections are in `claude/novelty-report-evaluation.md`.

## What this project would add

No paper found so far completes any of these. Several are partly done, so the claims are limited to what remains. This is provisional until the citation lists are checked in NASA ADS.

1. **Error captured.** Measure how much of the true error the population difference captures in 3D simulations, over many snapshots, with false-alarm rates, selection and measurement errors. Banik et al. measured one 1D case, so the existence of shared error is not a new finding
2. **Flow maps.** Apply the test to 3D acceleration maps made with normalising flows. Buckley et al. (2022), from the ClearPotential group, suggested comparing tracer subpopulations but did not do it
3. **Budget of causes.** Assign a share of each published disagreement to disequilibrium, tilt, selection, the rotation curve and method error, and test the method on mocks. Showing that tilt or the density law does not explain a disagreement is already done
4. **Shared potential.** Fit one shared potential with a constrained disequilibrium term for each population
5. **Phase spiral.** Test whether the difference between a phase-spiral fit and a steady-state fit at the same place measures the error that all populations share
6. **One population against two.** Calibrate a one-population velocity test against known acceleration error, and measure what a second population adds. The one-population test itself is not new
7. **Two-sided averaging.** Measure the error that remains after averaging the two sides, by type of disturbance and local density. Haines et al. showed the effect without measuring the remainder

Item 1 is the strongest claim. Item 2 is the most exposed to another group publishing first.

## Theory

For a population with mean velocity *u*, the steady-state estimate at a fixed point is

    a_estimated = a_true − ∂u/∂t

This holds for a roughly Gaussian velocity distribution. An estimate from the vertical Jeans equation has one more term, where ν is the number density:

    a_estimated = a_true − ∂u/∂t − u ∂(ln ν)/∂t

The error therefore depends on the method as well as the population. Compare populations using the same method.

The first formula also assumes a least-squares fit. Deep Potential penalises the arcsinh of the absolute rate of change, which can give a different error.

### What a second population adds

At a single point in height and velocity, the steady-state estimate is

    a_estimated = −v (∂f/∂z) / (∂f/∂v)

Suppose each population starts as a function of the same vertical energy. All stars feel the same field, so each population remains a function of the same distorted quantity after the disturbance. The pointwise estimates are then identical, with or without self-gravity. The same applies to mean abundance.

In this case, the difference between populations comes only from how each one weights velocity. Two consequences follow:

* **One population could supply the same test.** In a steady state, the pointwise estimate does not depend on velocity at fixed height. Any dependence is a sign of disequilibrium, selection or method error.
* **A second population adds coverage and precision.** It adds no new contour shape.

The argument fails if the populations do not start as functions of the same energy. In 3D, coupling between radial and vertical motion, different birth radii and stars born after the disturbance could all cause this. The size of these effects is unknown, and Stage 1 tests it.

### When one snapshot fixes the acceleration

Details and checks are in `claude/uniqueness-evaluation.md`. An et al. (2021) show that a known, steady distribution fixes the acceleration. If the rate of change is unknown, they find that the problem cannot be solved without further assumptions. They treat one population.

The same holds for several populations. Let g_k = ∂f_k/∂t for population k. If the g_k are free, any acceleration fits the snapshot.

**The joint test.** Suppose the allowed sets (g_1, …, g_K) form a linear class G. The acceleration is unique if and only if no non-zero b(x) has

    (b·∂f_1/∂v, …, b·∂f_K/∂v) in G

Testing each population separately is not enough when the constraint links them.

* **One common disturbance does not pass** when every population is a function of the same distorted quantity Q. Changing ∂Q/∂t absorbs any change in acceleration, for any number of populations.
* **Agreement does not limit the shared error.** Isothermal populations that all start to accelerate together look the same as a steady state in a different potential. The uniform kick with self-gravity is an example.
* **A limit on the size of g_k gives a range.** It does not give a single answer, and the limit must come from outside the snapshot.

No paper found treats several populations with unknown rates of change. The search was targeted, and two likely sources have not been read.

## Preliminary result

The toy simulation has 4 million test particles per population, moving vertically in a fixed disc and halo potential. The populations had velocity dispersions of 12 km/s (cold) and 25 km/s (hot). Both received a uniform 5 km/s kick.

At 400 pc above the plane, the true acceleration is 1.54 km/s/Myr, of which the dark matter in the model supplies 0.19. Errors are in km/s/Myr.

| Time after kick | RMS error, cold | RMS error, hot | RMS difference | Correlation of difference with cold error | Correlation expected if the errors were unrelated |
|---|---|---|---|---|---|
| 0 to 100 Myr | 0.24 | 0.18 | 0.12 | 0.70 | 0.80 |
| 100 to 300 Myr | 0.18 | 0.07 | 0.19 | 0.94 | 0.94 |
| 300 to 600 Myr | 0.06 | 0.01 | 0.06 | 0.97 | 0.97 |

A rerun on 26 December 2026 reproduced version 1, apart from the last hot error (0.01 against 0.02). The final column is new.

* **The error can matter.** For the first 300 Myr, the cold population’s error is about as large as the whole dark matter contribution at this height.
* **The correlations are not evidence that the test works.** The difference contains the cold error, so the two correlate automatically. Unrelated errors of the same sizes give nearly the same values.
* **Early on, the errors are shared.** The correlation between the cold and hot errors is 0.87 in the first 100 Myr. The difference then misses much of the error.
* **Two populations do not give a useful correction by themselves.** The best linear correction leaves about the same residual as using the hot population alone (0.06 against 0.07 at 100 to 300 Myr).

### Noise-free check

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

### Pointwise and abundance check

A further noise-free check confirms the argument under “What a second population adds”. Cold, hot and abundance-based estimates agree at each point to better than 0.001, while the typical pointwise error is 0.2 to 0.5.

An abundance-based estimate does not remove the error. At 400 pc, 100 to 300 Myr after a uniform kick, its RMS error is 0.20, against 0.18 for the cold population and 0.07 for the hot one. This is a local fit weighted by star counts. OTI fits a smooth model to a whole region, so its error could differ.

### Averaging the two sides of the plane

True vertical gravity reverses sign across the plane. If the whole disc is kicked in one direction, the error is mostly the same on both sides, so averaging cancels most of it. A breathing error reverses sign like gravity, so averaging does nothing.

This was tested with the noise-free method, in the fixed potential and in a self-gravitating 1D disc. That disc has equal surface densities of 12 and 25 km/s stars in a halo of uniform density. Its true acceleration at 400 pc starts at 1.31 km/s/Myr. Values are RMS errors at 400 pc, 100 to 300 Myr after a 5 km/s kick. “Mixed” is half uniform and half breathing.

| Potential | Kick | Hot error, one side | Hot error, averaged | Cold–hot difference, one side |
|---|---|---|---|---|
| Fixed | Uniform | 0.075 | 0.032 | 0.157 |
| Fixed | Breathing | 0.034 | 0.034 | 0.121 |
| Self-gravitating | Uniform | 0.071 | 0.001 | 0.002 |
| Self-gravitating | Breathing | 0.048 | 0.048 | 0.137 |
| Self-gravitating | Mixed | 0.035 (north), 0.051 (south) | 0.025 | 0.074 |

With no kick, the numerical error is about 0.002.

* **With self-gravity, the population difference misses a uniform kick completely.** The disc bobs through the halo as a rigid body, so both populations have the same error. The large differences after uniform kicks in the earlier tables come from leaving out self-gravity.
* **This error does not affect density.** It is the same at every height, so it drops out of the gradient of the acceleration.
* **In the fixed potential, the error left after averaging grows roughly as the square of the kick.** Halving the kick cuts it from 0.032 to 0.009.
* **The difference detects a breathing mode but barely corrects it.** The best single scaling reduces the hot error by 4% with self-gravity and 21% without. This was fitted to the same data, so it is optimistic.
* **The loss still matters.** With an absolute-value loss, the averaged hot error is 0.068 for the fixed uniform kick and 0.162 for the self-gravitating breathing kick.

Limits:

* Exact cancellation needs a uniform halo and one dimension. Real bends vary across the disc, so some population difference could return
* Averaging discards any true north–south difference in gravity. Donlon, Widrow and Chakrabarti (2026) report a possible one, with large uncertainties
* Selection errors that are the same on both sides do not cancel. Incompleteness with distance is an example

### Which population is best

The noise-free model was run for eight dispersions from 8 to 45 km/s. Details are in `claude/baseline-population-evaluation.md`.

* **With disequilibrium alone, hotter is usually better.** This holds for most heights and times with every estimator tested. The 1D model leaves out tilt, so it favours hot stars by construction.
* **Selection and tilt errors grow as σ².** With a 10% per kpc selection gradient, 30% of the tilt left uncorrected and 1 million stars per population, 25 km/s is best in 13 of 24 cases, a cooler population in 8 and a hotter one in 3. The 45 km/s population is never best.
* **Cooler populations win late and near the plane.** At 400 pc, 600 to 1,000 Myr after a uniform kick, the best is 16 km/s, with a total error of 0.035 against 0.073 at 25 km/s.

The assumed errors are illustrative, so the best dispersion for real data is not yet known.

### Continuing disturbance check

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

This check has no self-gravity, horizontal motion or noise. Numerical convergence was checked only at 300 Myr.

### Realistic breathing strengths and dispersions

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

This check has no tilt, selection or star-count noise. With no kick, the numerical noise in the differences is 0.1 to 0.5%.

### Conditional method check

A 1D test compared a normal fit, where the density is known, with a conditional fit, where it is free. The potential is fixed and there is no noise.

* **It increases the disequilibrium error.** At 400 pc, 100 to 300 Myr after a breathing kick, the hot error rises from 0.034 to 0.230 and the cold error from 0.144 to 0.451. The penalty is small by 600 to 1,000 Myr.
* **A successful fit is not evidence that it works.** A single-dispersion population gives no unique answer in a steady state. After a kick it does, because the disturbance supplies the non-Gaussian shape.

### False signals

* **Velocity errors.** An uncorrected error of 6.4 km/s, the median for Gaia radial velocities at G_RVS = 14, raises σ² by 28% for the cold population and 7% for the hot one. At G_RVS = 12 the error is 1.3 km/s, giving 1.2% and 0.3%. The effect on vertical velocity depends on direction. These are DR3 figures. The DR4 figures are in the next table.
* **Selection.** An unmodelled selection gradient adds a false acceleration of about σ² ∇ln(S_true/S_model). A gradient of 10% per kpc adds 0.064 to the hot population and 0.015 to the cold one. The same mistake affects the hot baseline more. It would take about 30% per kpc to imitate the whole difference at 100 to 300 Myr after a uniform kick.
* **Smoothing.** Smoothing a steady-state distribution by 100 pc and 4 km/s shifts the cold and hot results by 3.6% and 2.2% at 400 pc, and by 7.0% and 1.6% at 800 pc. The amount of smoothing in a trained flow is unknown.

### Gaia DR4 velocity errors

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

This assumes that both populations have the same errors at each height. Proper motion and distance errors are not included, and they matter most near the plane. The script is `claude/dr4-velocity-error-check.py`.

The toy model has one dimension and no observational errors. Only the two-sided averaging check and the check on realistic breathing include self-gravity. The original particle script also has sampling noise. With no kick, it gives a scatter of about 0.01 for the hot population at 400 pc, as large as its late-time error, and 0.08 for the cold population at 800 pc.

## Hypotheses

* **H1.** In held-out simulations, the population difference predicts the error in the two-sided average of the best single population better than assuming no error. The effect is expected mainly for breathing modes.
* **H2.** Gaia data show population differences larger than the method’s own scatter, after allowing for tilt, selection and the rotation curve.
* **H3.** For a class of disturbances named in advance, a joint model with several populations and a shared potential gives smaller errors than the best single population averaged over both sides of the plane. The result applies only to that class.
* **H4.** Allowing for the error that the test misses changes the uncertainty on local dark matter density. This is reported as a range of allowed values as well as a best value.
* **H5.** In held-out simulations with a visible spiral, a phase-spiral fit detects error that the populations share and their difference misses.
* **H6.** In 3D simulations, two populations predict the error better than a velocity test on one population with the same total number of stars.

H1 could make a paper alone, whichever way the answer falls. H3 is the most ambitious.

## Data

* **Gaia DR3** for development, because published maps exist to compare with
* **Gaia DR4**, released on 2 December 2026, for the main result. It has 84.7 million valid radial velocities, against more than 33 million in DR3. One study found 78.0 million with full 6D data and a positive corrected parallax ([arXiv:2612.25759](https://arxiv.org/abs/2612.25759)). Many of the extra stars are faint, with larger velocity errors, so the usable gain will be smaller
* **Spectroscopic surveys** such as APOGEE and GALAH for chemical abundances, and to check Gaia’s own. APOGEE observes separate fields, which would create false spatial gradients if used directly in a flow. Gaia’s abundance samples have selection effects too
* **Pulsar accelerations**, as a check that does not assume a steady state. The latest sample has 26 binary pulsar measurements, and 50 in total once spin data are added and outliers removed. The binary measurements are the more direct
* **Simulated galaxies** with known accelerations, such as Auriga and FIRE-2, including disturbed examples

## Method

### Populations

Start with two, then use four or more. Split by chemical abundance where possible, because it stays nearly fixed over a star’s life. Avoid splitting by velocity or orbit, which would build in a difference. Compare populations only where both are well sampled, and model the selection function for each.

Measure the dispersion of each real population before fixing the pair. The 12 and 25 km/s pair is a reference for simulations. Thin and thick discs split by chemistry have about 19 and 37 km/s, and very cold samples are likely to be young.

Check the effect of leaving out stars younger than about 1.3 Gyr. Some may have formed after the disturbance, so they would not share the response of older stars. The cold population is the most exposed to this. The limit is provisional, because the date of the disturbance is uncertain.

Compare stars of similar type, such as red clump stars, within the same brightness, colour and distance limits. This reduces differences in selection. It does not remove the σ² effect, because the same selection error still has a larger effect on the hotter population.

Use an absolute magnitude range that is complete over the whole volume. Otherwise the mix of ages and types changes with distance, which changes the velocity distribution. Correct each population’s dispersion for velocity errors.

For DR4, start with stars of 3,500 to 6,500 K brighter than G_RVS = 13, corrected for velocity errors. Repeat at 12 and 14 to check that the result does not move. Prefer red clump stars. These limits are provisional.

Use at least three populations wherever selection and disequilibrium must be separated.

### Models to compare

1. All stars together, steady state (the published approach)
2. Each population separately, steady state
3. The best single population, chosen on training simulations for each method and height
4. A shared potential with a separate flow for each population, steady state
5. A shared potential with a disequilibrium term for each population
6. An oracle that uses the true time derivative, for simulations only
7. A phase-spiral fit, used as a check on models 1 to 5
8. A velocity test on one population, which measures how the steady-state estimate changes with velocity at fixed height
9. The best single population, averaged over the two sides of the plane

Model 9 is the baseline to beat for the acceleration itself. Report model 3 beside it. Choose the population for each on training runs that include tilt and selection, using total error, and fix it before looking at the held-out runs. The best population may differ between the two. Report results against the 25 km/s population too, as a fixed reference.

For a fair comparison with model 9, average the other models over the two sides as well, and use the same total number of stars. Score all of them against the true acceleration averaged in the same way. Report the true north–south difference separately, because averaging hides it.

Model 8 is the baseline to beat for detecting and predicting error. Score it on how well it predicts the error. In the toy model at 400 pc, 600 to 1,000 Myr after a uniform kick, the 25 km/s signal is still 0.15 when the error is only 0.006, so signal size alone would give false alarms. Run model 8 on the cold population, the hot population and the combined sample. It needs gradients of the distribution at each velocity, which will be noisier than Jeans estimates, so match the total number of stars in every comparison. 
Model 4 may not beat the better of its populations. In 1D, with a squared loss, its answer at each point is a weighted average of the single-population answers. It can beat the better one only if their errors have opposite signs. For Gaussian populations of 12 and 25 km/s with equal local density, the cold one gets 90% of the weight if the loss is (∂f/∂t)², and 81% if it is (∂f/∂t)²/f. The cold population usually has the larger disequilibrium error. Report the weights, and also run model 4 with weights chosen on training runs. Deep Potential’s loss differs, and its weights have not been calculated.

The disequilibrium term in model 5 must be constrained, or it could absorb any acceleration. A shared disturbance is not a sufficient constraint by itself. Options are:

* A disturbance with a fixed form and few parameters, such as a winding spiral in a static potential
* Plausible responses learned from simulations. The answer then depends on the simulations, so repeat it with different training sets and report the change

Every option must pass the joint test under “When one snapshot fixes the acceleration”. Name the class of disturbances before looking at held-out runs.

Model 7 assumes a static potential and uses the same stars, so it is only partly independent. Its published accuracy of about 7% is for the potential at 1 kpc in a simulation. In the toy model at 100 to 300 Myr after a uniform kick, the steady-state error at 400 pc is about 12% for the cold population and 4.5% for the hot one. A single spiral fit might therefore catch the cold error and miss the hot one. Its accuracy for acceleration must be measured first.

The spiral is not equally useful in every population. In Tian et al. (2026), about 20,000 stars were marginal for seeing it at ages of 3 to 5 Gyr, and 79,000 were too few at 8 to 13 Gyr. Very cold stars also wind slowly: in the toy potential, about 0.8 turns after 500 Myr at 12 km/s, against 1.5 at 18 km/s and 2.0 at 25 km/s. Test model 7 on stars of intermediate dispersion as well as on the cold and hot populations.

Use Jeans estimates first. Move to the public [Deep Potential](https://arxiv.org/abs/2507.03742) code only after Stage 1.

### Null tests

Random splits of the same stars measure training scatter. They cannot reveal selection or smoothing effects that depend on velocity dispersion, because both halves have the same dispersion. Use three further tests on simulations:

| Test | Galaxy | Selection | What it measures |
|---|---|---|---|
| 1 | Steady, two dispersions | None | Method bias and scatter |
| 2 | Steady, two dispersions | Realistic dust and Gaia selection, added in steps | Added selection effect |
| 3 | Disturbed | Realistic dust and Gaia selection | Detection power |

Set the false-alarm threshold for real data from tests 1 and 2.

In test 2, add one effect at a time: spatial selection, velocity errors, distance errors and zero point, unresolved binaries, a mix of stars that changes with distance, and abundance errors that move stars between populations. Then run them all together. No paper found measures how these bias a comparison between populations.

### Testing for selection effects with σ²

Selection error grows as σ², while the disequilibrium error usually falls with σ. With four or more populations, a term proportional to σ² can be fitted. Estimates that settle down as σ increases are not proof of accuracy, because selection error grows in the same direction.

**This fit cannot serve as a correction by itself.** In the toy model, with four populations and no selection error, it gave an error of 0.17 at 100 to 300 Myr after a uniform kick, against 0.07 for the 25 km/s population alone. Disequilibrium also imitated selection gradients that varied by about 14% per kpc. Use the fit only with an independent limit on the selection gradient, or together with a constrained disequilibrium term.

**With two populations, the fit becomes an exact solution.** If both share the same selection at each position, then a = 1.30 a_cold − 0.30 a_hot for 12 and 25 km/s. In the toy model this removes shared selection completely. It increases the disequilibrium error, to 0.180 against 0.034 for the hot population alone at 400 pc, 100 to 300 Myr after a breathing kick. It beats the hot population only when selection is strong or the disturbance is old, and it leaves nothing to test for disequilibrium.

### Testing for selection effects with abundances

Spatial selection biases star counts. It cancels in mean abundance if it does not depend on abundance. Comparing the two estimates for the same stars could therefore expose a selection error.

They also weight stars differently, so disequilibrium can make them disagree too. Calibrate the comparison on null tests 1 to 3 before using it on real data.

### Measures of success

* **Error recovered.** The fractional reduction in RMS error, on held-out simulations, when the population difference is used to correct model 9. Zero means that the difference adds nothing. Report uniform, breathing and mixed disturbances separately
* **Gain over one population.** The error recovered by the population difference, minus the error recovered by model 8 with the same number of stars
* **Error missed.** The size of the true error when the populations agree within their uncertainties
* **False-alarm rate** in simulated galaxies that are in a steady state
* **Coverage** of the stated uncertainties
* **Agreement with pulsar accelerations**

Do not use the correlation between the difference and the cold population’s error, because it is high by construction. If any correlation is reported, show the value expected from unrelated errors beside it.

Test prediction across space within single snapshots, since the real Galaxy provides only one.

## Precision needed

The phase spiral suggests a disturbance 300 to 900 Myr ago, averaging about 500 ([arXiv:2212.11987](https://arxiv.org/abs/2212.11987)). In the matching row of the toy model, a 3σ detection at one location needs each population’s acceleration to about 0.9%. Version 1 used the 100 to 300 Myr row, which gives 3%.

This target is uncertain in both directions. In an N-body simulation, the disc moved coherently for at least 300 Myr before a clear spiral formed ([arXiv:2510.11801](https://arxiv.org/abs/2510.11801)). That could keep the steady-state errors large for longer. The same work revises the age of the disturbance to about 0.6 to 1.2 Gyr, which gives the errors more time to decay. 
The 0.9% figure comes from a uniform kick in a fixed potential. With self-gravity, that difference disappears. A breathing kick with self-gravity gives a difference of 0.046 at 300 to 600 Myr, which needs about 0.8%. The target is therefore similar, but applies only to breathing modes. Stage 1 tests this in more realistic cases.

That figure uses a 5 km/s kick and the 12 and 25 km/s pair. With a 2 km/s kick and the chemical pair, the need at 300 to 600 Myr is about 0.1% at 400 pc and 0.4% at 800 pc. If breathing is this weak and old, a detection at one location is unlikely, and many locations must be combined.

The Deep Potential authors report gradient variations of about 20% between training runs. Averaging many runs and combining locations will help, but only with the random part. This is a main technical risk.

## Stages and decision points

### Stage 0: novelty

* Read Banik et al. closely (done)
* Trace the papers that cite Banik et al., Sivertsson et al. (2018) and Cheng et al. (done, except in NASA ADS)
* Trace the papers that cite Horta et al. (2024) and Price-Whelan et al. (2025) (done, except in NASA ADS)
* Check the Banik and Cheng citation lists in NASA ADS
* Read [arXiv:2612.28792](https://arxiv.org/abs/2612.28792) on the spiral in stars of different ages (done). It infers no potential

**Continue if** items 1 and 3 under “What this project would add” are still open.

**Status on 26 December 2026: provisionally met.** Both are open in the narrower form given there. Stage 1 can start on the 1D work. Finish the ADS check before starting the 3D runs.

### Stage 1: shared error

* Reproduce the Banik et al. result with a self-gravitating 1D disc, using their dispersions of 20, 35 and 50 km/s. In their example a breathing mode gives a 20% error and only a 5% difference, so check how often the test misses breathing modes
* Follow the populations for 1.5 Gyr, covering the likely age of the Milky Way’s disturbance after allowing for self-gravity
* Run each case with and without self-gravity, and measure whether the hot and cold populations start mixing at different times
* Include uniform, breathing and mixed kicks. Concentrate the two-population test on breathing and mixed cases
* Compare the average of the two sides (model 9) with one side (model 3) in every run. In 3D, measure how much error survives when a bend varies across the disc
* In 3D, report every result separately for underdense, average and overdense regions. Haines et al. found that the two sides can agree and still be wrong in underdense regions, so model 9 may fail there
* Include a continuing spiral-like force as well as single kicks. Vary its period from about 100 to 600 Myr, and match its strength to observed breathing motions
* Include a 3D run with spiral arms, and a bar if possible. Check that old stars breathe less at fixed height, then test whether pointwise estimates still agree between populations
* For these runs, report error against both the total acceleration and its average around the disc. A steady-state model may treat the spiral’s own force as part of the smooth field
* Vary the type, strength and age of the disturbance. Cover breathing gradients of 1 to 8 km/s/kpc, measured at the time of observation and not at the kick. Ghosh et al. find 1.0 to 2.3, Ding et al. about 5, and Banik et al. quote 4 to 8
* Give all populations the same disturbance in runs that start before it. Let any difference in motion develop
* Run pairs of 12 and 25, 16 and 21, and 19 and 37 km/s, at heights of 400 and 800 pc
* In 3D runs, average mean vertical velocity over the same heights as Zhou et al., and check whether a difference of about 1.5 km/s between populations appears in the outer disc
* Repeat in at least one public 3D simulation of a disturbed disc. Candidates are Asano et al. (2025) and model M1 of Hunt et al. (2021). If they lack separate populations, weight particles by their vertical action before the disturbance and keep the weights fixed
* Use Jeans estimates throughout for the population comparison
* Measure total error against velocity dispersion for each method and height, with tilt and selection included in the 3D runs. Use training runs to choose the populations for models 3 and 9
* Run the single-population velocity test (model 8) on the same snapshots, with the same total number of stars (H6). Include the ClearPotential measure as one version of it
* In the 3D simulation, compare the contour shapes of the populations in height and vertical velocity, before and after the disturbance. Compare pointwise estimates, so that differences in weighting do not count. Weighting particles by vertical action alone may build in identical shapes, so also define populations by birth radius, age or radial action
* Fit the phase spiral in the same snapshots, and report how much shared error it detects (H5). This does not affect the decision below

**Continue to flows if**, for disturbances consistent with the Milky Way, either of these holds on held-out runs:

* The difference reduces the RMS error of model 9 by at least 20%
* The test detects at least 80% of cases where the error in model 9 exceeds 10%, with no more than 5% false alarms

These thresholds are provisional. Fix them before running. The toy results suggest that the first will probably fail, so the second is the main route.

Report how many held-out cases have an error above 10%, for each breathing strength. If breathing is near 1 km/s/kpc, there may be too few to judge the second threshold. Set a minimum number before running. If it is not reached, treat the test as inconclusive at that strength, and report the largest error that breathing of that size allows.

**Keep two populations only if** they also beat model 8 on held-out 3D runs. Set the required margin before running. If model 8 does as well and meets either threshold, continue with the single-population test and rewrite the research question around it.

**Otherwise stop**, and write up how much error a tracer comparison can miss.

### Stage 2: published disagreements

* Reproduce the Cheng et al. thin and thick disc result
* Reproduce the Sivertsson et al. (2018) result with and without tilt. The disagreement appears only with tilt, so test whether the tilt model causes it
* Reproduce the Li and Widrow cold and hot result, and compare accelerations with full uncertainties at 200, 400, 800 and 1,200 pc. Then repeat it with stars split by abundance. This tests whether splitting by orbit creates the disagreement near the plane
* Report acceleration at several heights as well as density in every comparison. A small acceleration difference near the plane can become a large density difference
* Estimate the share of each disagreement caused by tilt, selection, the density law, the rotation curve, the one-dimensional approximation, mixed populations and disc scale lengths. Give uncertainties, and allow for causes that overlap
* Test this budget first on mocks where the size of each cause is known
* Compare what remains with the range of differences seen in Stage 1

### Stage 3: flows on Gaia DR3

Begin with a 2D flow test, before any 3D work:

* Train flows on snapshots of the toy model in height and vertical velocity
* Solve for the acceleration with Deep Potential’s own loss
* Measure the bias at 12 and 25 km/s in the steady-state run (null test 1)
* Repeat for uniform and breathing kicks at 50, 150, 300 and 500 Myr, and compare with the exact results
* As an optional extra, train a conditional flow on the same snapshots. Repeat with several levels of smoothing, because the answer may depend on it. Use it on real data only if it has a smaller total error than a flow with modelled selection

**Continue to 3D if** the difference in bias between the populations is smaller than the disequilibrium signal, or can be measured and removed.

Then use the real data:

* Reproduce a published acceleration map
* Measure how scatter falls with more training runs and more stars
* Split the sample and measure the difference
* Repeat with random splits of the same stars, which should show no difference
* Run null test 2 with the selection expected for the DR3 sample

**Continue if** the population difference exceeds both the random-split scatter and the thresholds from null tests 1 and 2. If it does not, publish an upper limit if it is tight enough to be useful.

### Stage 4: realistic simulated galaxies

* First, check each proposed constraint for model 5. Add a known false acceleration by changing ∂f_k/∂t by −b·∂f_k/∂v in every population, and measure how much of it the fit absorbs. Set the largest acceptable share before running, and reject constraints that exceed it
* Test model 5 on disturbances outside its named class, and report how the error changes
* Add dust, crowding, distance errors and selection to disturbed simulated galaxies
* Run null test 3
* Test models 1 to 6 and model 9 on galaxies held back from development

**Continue to a corrected field if** model 5 beats model 9 by at least 20%. Otherwise, use the difference as a diagnostic only.

### Stage 5: Gaia DR4

* Fix the analysis choices, then run on DR4
* Compare with the pulsar accelerations
* Calculate the range of accelerations allowed by a limit on ∂f_k/∂t. Take the limit from simulations matched to observed breathing, and fix it before using the real data
* Recalculate local dark matter density with the added uncertainty, as a range and a best value. Let the slope of the rotation curve vary: a change from −1.7 to −4.6 km/s/kpc shifts the density by about 0.003 M⊙/pc³

### Publication

* A paper after Stage 1 or 2, and a second after Stage 5. Include the uniqueness argument in the first as a short theory section
* Release the code, simulated data and trained models
* Preprint, then a journal such as MNRAS or Physical Review D

## Main risks

| Risk | Response |
|---|---|
| Populations share most of the error | Tested first, in Stage 1, with a phase-spiral fit as a further check. A negative result is publishable |
| Phase-spiral fits work only where the spiral is clean | Set the selection rule before fitting, and report the fraction of regions rejected |
| Training scatter hides the effect | Jeans estimates first. Scatter measured in Stage 3 before the main result |
| Flow bias differs between populations | 2D flow test at the start of Stage 3 |
| Tilt or selection looks like disequilibrium | Stage 2, null test 2, matched samples and limits on the selection gradient |
| Velocity errors or a changing mix of stars look like a population difference | Correct for errors, use a complete absolute magnitude range, and measure each effect in null test 2 |
| No gain over the best single population | Models 3 and 9 are required baselines |
| The disequilibrium term absorbs a false acceleration | Joint test and false-acceleration check before Stage 4. If no constraint passes, report a range only |
| Averaging the two sides hides a true asymmetry in gravity | Report each side as well as the average, and compare with pulsar accelerations |
| The best population in simulations is not the best in the Galaxy | Fix the choice before using real data. Report the 25 km/s reference and the spread between dispersions |
| A second population adds nothing to a velocity test on one | Model 8 is a required baseline, and Stage 1 compares contour shapes in 3D. If there is no gain, switch to the single-population test |
| Real breathing is too weak, or real populations too alike, to give a detectable difference | Test 1 to 8 km/s/kpc and realistic dispersions in Stage 1, use greater heights, and combine locations |
| Another group publishes first. The ClearPotential group has already suggested comparing subpopulations | Release a preprint after Stage 1 or 2 |
| The novelty search missed a paper | Check the citation lists in NASA ADS, and repeat the search before submitting |

## What the project can and cannot show

It can show whether comparing populations is a reliable check on maps of the Galaxy’s gravity, and how much error the check misses. It cannot settle whether dark matter exists.

A preprint from May 2026 ([arXiv:2605.10857](https://arxiv.org/abs/2605.10857)) reports that Milky Way data disfavour MOND at more than 13σ. Its vertical analysis uses the phase spiral and does not assume a steady state. Its rotation curve does assume one. This project’s results on vertical forces would not test that claim directly.

## Related work

### Comparing populations

* [arXiv:1608.03338](https://arxiv.org/abs/1608.03338): Banik, Widrow and Dodelson (2017). Proposes the test. PDF in this project
* [arXiv:1708.07836](https://arxiv.org/abs/1708.07836): Sivertsson et al. (2018). Inconsistent results from α-young and α-old stars when tilt is included
* [arXiv:1407.4808](https://arxiv.org/abs/1407.4808): Büdenbender et al. (2015). Reported to find inconsistent densities from α-young and α-old stars without tilt. Not checked
* [arXiv:2207.03516](https://arxiv.org/abs/2207.03516): Li and Widrow (2022). Reports a 10 to 30% force difference between the hot and cold halves of their 2021 sample
* [arXiv:2401.04571](https://arxiv.org/abs/2401.04571): Widmark and Naik (2024). Four samples split by magnitude agree well overall. The authors expect the hotter sample to suffer more from disequilibrium
* [arXiv:2205.01129](https://arxiv.org/abs/2205.01129): Buckley et al. (2022). Suggests comparing tracer subpopulations to measure disequilibrium
* [arXiv:2309.17405](https://arxiv.org/abs/2309.17405): Cheng et al. (2024). Different results from the thin and thick discs
* [arXiv:1808.05603](https://arxiv.org/abs/1808.05603): Buch et al. (2019). Compares A, F and G stars
* Bovy and Rix (2013), ApJ 779, 115: uses 43 abundance-selected populations as separate tracers
* [arXiv:2101.07080](https://arxiv.org/abs/2101.07080): Li and Widrow (2021). Different midplane densities, but similar accelerations from 400 to 1,000 pc, from stars with small and large radial motion
* [arXiv:1209.0256](https://arxiv.org/abs/1209.0256): Zhang et al. (2013). Three abundance groups fitted with one shared potential. A precedent for model 4, without flows

### Vertical motion by population: papers

* [arXiv:2106.04158](https://arxiv.org/abs/2106.04158): Ding et al. (2021). Bending and breathing by metallicity in LAMOST giants
* [arXiv:2610.38235](https://arxiv.org/abs/2610.38235): Zhou et al. (2026). Mean vertical velocity by age in the warp
* [arXiv:1804.09380](https://arxiv.org/abs/1804.09380): Katz et al. (2018). Breathing of giants mostly below 1 km/s within 800 pc of the plane
* [arXiv:2504.18014](https://arxiv.org/abs/2504.18014): Sun et al. (2025). Thin and thick disc dispersions of 19.2 and 37.0 km/s
* [arXiv:2010.04165](https://arxiv.org/abs/2010.04165): Bennett and Bovy (2021). In a model without self-gravity, the mean velocity signal weakens as dispersion rises

### Avoiding the selection function

* [arXiv:2512.02115](https://arxiv.org/abs/2512.02115): Kalda and Green (2026), ApJL 1002, L47. Conditional Deep Potential
* [arXiv:1202.2819](https://arxiv.org/abs/1202.2819): Bovy et al. (2012). Vertical dispersion of single-abundance groups hardly changes with height
* [arXiv:2608.27373](https://arxiv.org/abs/2608.27373): Djurić and Schönrich (2026). Theory predicting that heated populations are not isothermal
* [arXiv:2612.05093](https://arxiv.org/abs/2612.05093): Gaia DR4 radial velocities, with their limits and quality flags
* [arXiv:2609.09011](https://arxiv.org/abs/2609.09011): Das et al. (2026). How much velocity shape and star counts each contribute
* [arXiv:2206.05902](https://arxiv.org/abs/2206.05902): Katz et al. (2023). Gaia DR3 radial velocities, with their errors and limits

### Disequilibrium and bias

* [arXiv:1903.00607](https://arxiv.org/abs/1903.00607): Haines et al. (2019). Bias in a simulated disc after a dwarf galaxy passes, on each side of the plane
* [arXiv:2201.01822](https://arxiv.org/abs/2201.01822): Sivertsson et al. (2022). Steady-state methods tested on a wobbling disc
* [arXiv:2606.31042](https://arxiv.org/abs/2606.31042): Donlon, Chakrabarti and D’Onghia (2026). Direct accelerations compared with steady-state modelling
* [arXiv:2009.02343](https://arxiv.org/abs/2009.02343): Ghosh et al. (2022). Breathing motions by age in one simulation and Gaia DR2. The oldest stars breathe least, and the authors favour spiral arms as the driver
* [arXiv:2112.07657](https://arxiv.org/abs/2112.07657): Naik et al. (2022). Learning accelerations in the solar neighbourhood with flows. In a mock with 10% of stars kicked, errors fell from about 10% to 5% at 200 Myr and were gone by 500 Myr. The potential was fixed
* [arXiv:2011.02490](https://arxiv.org/abs/2011.02490): Widmark et al. (2021). Regions near the Sun disagree. The authors favour a time-varying structure such as a breathing mode
* [arXiv:2009.04495](https://arxiv.org/abs/2009.04495): Salomon et al. (2020). Dark matter density of about 0.013 M⊙/pc³ north of the plane and 0.010 south. They report the sides separately and treat the north as less reliable
* [arXiv:2212.11987](https://arxiv.org/abs/2212.11987): the phase spiral in Gaia DR3, with estimates of its age

### Uniqueness

* [arXiv:2106.05981](https://arxiv.org/abs/2106.05981): An et al. (2021). When a distribution fixes the potential, and the bias from disequilibrium
* [arXiv:2205.02244](https://arxiv.org/abs/2205.02244): Green, Ting and Kamdar (2023). A rank argument for one population, and metallicity suggested as an extra dimension

### Phase-spiral methods

Full list in `claude/phase-spiral-references.bib`.

* [arXiv:2102.08955](https://arxiv.org/abs/2102.08955): Widmark et al. (2021), Paper I. Tests on 1D simulations
* [arXiv:2105.14030](https://arxiv.org/abs/2105.14030): Widmark et al. (2021), Paper II. Gaia EDR3, with a dark matter density of 0.0085 ± 0.0039 M⊙/pc³
* [arXiv:2201.04637](https://arxiv.org/abs/2201.04637): Widmark et al. (2022), Paper IV. Test on a 3D N-body simulation
* [arXiv:2310.10225](https://arxiv.org/abs/2310.10225): Guo et al. (2024). Uses where the spiral crosses the axes. Ignores self-gravity
* [doi:10.1051/0004-6361/202660089](https://doi.org/10.1051/0004-6361/202660089): Guo et al. (2026). Uses the shape of the spiral
* [arXiv:2510.11801](https://arxiv.org/abs/2510.11801): Asano and Antoja (2026). Delay caused by self-gravity
* [arXiv:2603.23588](https://arxiv.org/abs/2603.23588): Tavangar et al. (2026). Winding times are lower limits
* [arXiv:2407.07149](https://arxiv.org/abs/2407.07149): Frankel et al. (2025). Spirals in metallicity, which are less affected by selection
* [arXiv:2612.28792](https://arxiv.org/abs/2612.28792): Tian et al. (2026). The spiral in six age groups. Its dating of the disturbance is weak

### Orbital Torus Imaging papers

* [arXiv:2312.07664](https://arxiv.org/abs/2312.07664): Horta et al. (2024). Vertical acceleration and dark matter density from abundances
* Price-Whelan et al. (2025), ApJ, “Data-driven Dynamics with Orbital Torus Imaging”. The general vertical model. Abstract only checked
* [arXiv:2505.05590](https://arxiv.org/abs/2505.05590): Oeur et al. (2025). Test on a FIRE-2 galaxy
* [arXiv:2601.18876](https://arxiv.org/abs/2601.18876): Horta et al. (2026). Rotation curve from abundances

### Acceleration maps and measurements

* [arXiv:2507.03742](https://arxiv.org/abs/2507.03742): Deep Potential on Gaia DR3, using upper-main-sequence stars, with public code. Suggests multiple populations as a way to map a larger volume
* [arXiv:2512.09989](https://arxiv.org/abs/2512.09989): ClearPotential, using red clump stars. Finds mild evidence of disequilibrium against pulsars
* [arXiv:2401.15808](https://arxiv.org/abs/2401.15808): accelerations from binary pulsars
* Donlon, Widrow and Chakrabarti (2026), Phys. Rev. D 113, 063033, published 19 March 2026, [doi:10.1103/3g5b-cq14](https://doi.org/10.1103/3g5b-cq14). Mean density from pulsar accelerations. This project holds the open arXiv version, [arXiv:2511.15865v2](https://arxiv.org/abs/2511.15865) (3 February 2026). The published text has not been checked against it
* [arXiv:2612.26826](https://arxiv.org/abs/2612.26826): an early Galactic model fitted to Gaia DR4

## Scripts

* `dual-species-toy-simulation.py`: the original particle simulation
* `claude/dual-species-diagnostic-checks.py`: the noise-free check, false-signal estimates and σ² fit
* `claude/phase-winding-check.py`: how far the spiral should wind at each velocity dispersion
* `claude/abundance-contour-check.py`: pointwise errors for each population, and an abundance-based estimate
* `claude/baseline-population-check.py`: error against velocity dispersion, with selection, tilt and noise added
* `claude/driven-disturbance-check.py`: errors under a continuing spiral-like force
* `claude/north-south-averaging-checks.py`: averaging the two sides of the plane, with and without self-gravity
* `claude/conditional-method-check.py`: fits with the density left free, and two populations with shared selection
* `claude/li-widrow-force-check.py`: accelerations from the published cold and hot fits
* `claude/observed-breathing-check.py`: errors and population differences for weak breathing and realistic dispersions
* `claude/dr4-velocity-error-check.py`: false population differences from Gaia DR4 velocity errors

## Next actions

First pass:

* [ ] Set up the repository and move the toy model into a tested package
* [ ] Define the development slice
* [ ] Query the Gaia DR3 red clump sample and split it by chemistry
* [ ] Run the Jeans estimate on the sample and on a toy mock
* [ ] Produce the figure, data table and draft write-up, then review them

Other actions:

* [x] Review the toy simulation script
* [x] Read Banik et al.
* [x] Trace citations of Banik et al., Sivertsson et al. (2018) and Cheng et al., except in NASA ADS
* [ ] Check the Banik and Cheng citation lists in NASA ADS
* [ ] Read Büdenbender et al. (2015) and Sivertsson et al. (2018) on tilt, against the PDFs
* [x] Test averaging of the two sides in a self-gravitating 1D disc
* [ ] Extend the self-gravitating 1D code to reproduce Banik et al., Figures 9 and 11
* [x] Search for earlier work that averages the two sides of the plane to reduce disequilibrium error
* [x] Trace citations of Horta et al. (2024) and Price-Whelan et al. (2025), except in NASA ADS
* [ ] Add the single-population velocity test to the toy model, with realistic star numbers
* [ ] Find a public 3D simulation with spiral arms and stellar ages
* [ ] Fix the Stage 1 thresholds, including the margin over model 8
* [ ] Fix the rule for choosing the model 3 and model 9 populations, including the tilt and selection levels to assume
* [x] Read arXiv:2612.28792 on the spiral in stars of different ages
* [ ] Open the Asano et al. and Hunt et al. M1 data, and choose one
* [ ] Review the noise-free diagnostic checks
* [ ] Estimate the smallest shared error that the pulsar data could detect
* [ ] Estimate the size of velocity errors in the vertical direction for the planned DR3 and DR4 samples. The radial velocity part is done for DR4. Proper motion and distance errors remain
* [ ] Choose a third population, and check how many stars it has
* [ ] Measure the vertical dispersions of the planned abundance groups, and replace the assumed pairs
* [ ] Check the Ghosh et al. gradients and the Ding et al. breathing amplitudes against the PDFs
* [x] Check Appendix C of Kalda and Green against the paper
* [x] Read the DR4 velocity errors by magnitude from Figure 6 of arXiv:2612.05093
* [ ] Name the class of disturbances for H3, and apply the joint test to it
* [ ] Read Amirov (2001) and Neshchadim (2008) before claiming that the uniqueness argument is new
* [ ] Calculate the population weights for Deep Potential’s loss
* [ ] Count DR4 stars of 3,500 to 6,500 K brighter than G_RVS = 12, 13 and 14, and the red clump stars among them
