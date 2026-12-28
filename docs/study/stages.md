# Stages and decisions

The [purpose](../project/question.md#purpose) is to calibrate the population comparison in simulations and apply it to real Gaia data. Stages 0, 1, 2, 3 (Jeans) and 5 are the core of the project. Normalising flows (the flow branch of Stage 3) and Stage 4 (the joint fit) are conditional follow-ups.

## The stages

Each stage ends with a rule for continuing. Thresholds are fixed before the runs they judge, and are not changed after seeing a result. The models are defined under [Models to compare](comparisons.md#models-to-compare).

| Stage | Role | Question | If the rule is not met |
|---|---|---|---|
| 0 | Core | Is the work still new? | Not set |
| 1 | Core | How much error does the population difference capture? | Do not move to normalising flows or Stage 4; still complete the Jeans-based real Gaia analyses (Stages 2, 3 and 5) and report how much error the test can miss alongside the Gaia results or upper limits |
| 2 | Core | What causes the published disagreements? | No separate rule |
| 3 | Core (Jeans); flow branch conditional on Stage 1 | Does Gaia DR3 show a population difference above the null tests? | Report an upper limit, whatever its size |
| 4 | Follow-up | Can a joint fit beat the best single population? | Use the difference as a diagnostic only |
| 5 | Core | What does Gaia DR4 say about population differences and local dark matter? | Final stage |

Real Gaia preparation (selection and dust modelling, Null Tests 1 and 2, non-isothermal estimator testing, radial matching and DR4 tracer choice) runs in parallel with Stage 1, strictly inside the [development slice](../methods/sample.md#the-development-slice) (l = 60° to 120°). The remaining 300° of longitude stays untouched until the analysis choices and null-test thresholds are committed. The Stage 1 decision rule gates only normalising flows and Stage 4.

## Stage 0: novelty

* Read Banik et al. closely (done)
* Trace the papers that cite Banik et al. and Cheng et al., including NASA ADS (done; see #160)
* Trace the papers that cite Sivertsson et al. (2018), Horta et al. (2024) and Price-Whelan et al. (2025) (done, except in NASA ADS)
* Trace the papers that cite Kipper et al. (2021) (OpenAlex done; NASA ADS and Semantic Scholar not done)
* Read [arXiv:2612.28792](https://arxiv.org/abs/2612.28792) on the spiral in stars of different ages (done). It infers no potential
* Check the prior uniqueness proofs listed in #160 before claiming novelty for the uniqueness proof

**Continue if** items 1 and 3 under [What this project would add](../project/question.md#what-this-project-would-add) are still open.

**Status on 28 December 2026: met for items 1 and 3.** Both remain open in the narrower form given there after the Banik and Cheng ADS checks and a [third search](../project/prior-work.md#limits-of-the-searches). Stage 1 is under way. Finish the prior-work check in #160 before claiming novelty for the uniqueness proof.

## Stage 1: shared error

Use Jeans estimates throughout for the population comparison. Judge every threshold on the form that subtracts the mean velocity, and report the $\langle v^2\rangle$ form beside it.

### Set up the 1D runs

* Reproduce the Banik et al. result with a self-gravitating 1D disc, using their dispersions of 20, 35 and 50 km/s. In their example at 1.1 kpc, a breathing mode gives an error of about 10% and a difference of only about 5%, so check how often the test misses breathing modes
* Follow the populations for 1.5 Gyr, covering the likely age of the Milky Way’s disturbance. With self-gravity, this applies to steady and single-kick runs, under the [conditions on the design page](../methods/stage1-design.md#running-self-gravity-to-1500-myr). Results from 1,200 to 1,500 Myr are reported separately, because they miss the limit on numerical error. Self-gravity runs with a spiral force stop at 600 Myr
* Run each case with and without self-gravity, and measure whether the hot and cold populations start mixing at different times
* Run pairs of 12 and 25, 16 and 21, and 19 and 37 km/s, at heights of 400 and 800 pc. The last two are close to the [measured pairs](data.md#velocity-dispersion) at 400 pc. At 800 pc the measured low-α dispersion is 22 km/s, which no pair covers

### Vary the disturbance

* Include uniform, breathing and mixed kicks. Concentrate the two-population test on breathing and mixed cases
* Vary the type, strength and age of the disturbance. Cover breathing gradients of 1 to 8 km/s/kpc, measured at the time of observation and not at the kick. Ghosh et al. find 1.0 to 2.3, Ding et al. about 5, and Banik et al. quote 4 to 8
* Give all populations the same disturbance in runs that start before it. Let any difference in motion develop
* Include a continuing spiral-like force as well as single kicks. Vary its period from about 100 to 600 Myr, and match its strength to observed breathing motions
* For runs with a spiral force or spiral arms, report error against both the total acceleration and its average around the disc. A steady-state model may treat the spiral’s own force as part of the smooth field

### Move to 3D

* Repeat in at least one public 3D simulation of a disturbed disc. Candidates are Asano et al. (2025), model M1 of Hunt et al. (2021) and Chequers et al. (2018). The Chequers runs have separate thin and thick discs of 2.5 million particles each. They were built to study bending, so check how much breathing they contain. The paper gives no link to the data, so the authors would have to be asked. If the runs used lack separate populations, weight particles by their vertical action before the disturbance and keep the weights fixed
* Include a 3D run with spiral arms, and a bar if possible. Check that old stars breathe less at fixed height, then test whether pointwise estimates still agree between populations
* In the 3D simulation, compare the contour shapes of the populations in height and vertical velocity, before and after the disturbance. Compare pointwise estimates, so that differences in weighting do not count. Weighting particles by vertical action alone may build in identical shapes, so also define populations by birth radius, age or radial action
* In 3D, report every result separately for underdense, average and overdense regions. Haines et al. found that the two sides can agree and still be wrong in underdense regions, so model 9 may fail there
* In 3D runs, average mean vertical velocity over the same heights as Zhou et al., and check whether a difference of about 1.5 km/s between populations appears in the outer disc

### Compare with the baselines

* Measure total error against velocity dispersion for each method and height, with tilt and selection included in the 3D runs. Use training runs to choose the populations for models 3 and 9
* Compare the average of the two sides (model 9) with one side (model 3) in every run. In 3D, measure how much error survives when a bend varies across the disc
* Run the single-population velocity test (model 8) on the same snapshots, with the same total number of stars (H6). Include the ClearPotential measure as one version of it
* Fit the phase spiral in the same snapshots, and report how much shared error it detects (H5). This does not affect the decision below

### Stage 1 decision

The primary pair is **16 and 21 km/s**. The [design page](../methods/stage1-design.md#why-16-and-21-kms) gives the reasons, and what had been seen when these rules were fixed.

**Continue to flows if**, on held-out 1D runs, either of these holds for the primary pair:

* Subtracting the population difference, scaled by one factor fitted on training runs, cuts the RMS error of model 9 by at least 20%. Both are measured in a window of ±200 pc, as for real stars
* The difference, flagged above $\max(5\%, 3\sigma_\text{noise})$, detects at least 80% of cases where the error in model 9 exceeds 10%, both at a single height. False alarms are capped separately: at most 5% in steady discs with 35,000 stars, and at most 10% among disturbed cases where the error is 10% or less

Here $\sigma_\text{noise}$ is the fractional standard error of the difference from sampling 35,000 stars at each height, counting both populations and both sides of the plane. The differences and errors that are scored have no noise. Report beside them the error reduction with that noise included, and at a single height. The [design page](../methods/stage1-design.md#noise-in-the-difference) gives its size.

Models 3 and 9 are the 19 km/s population at 400 pc and the 21 km/s one at 800 pc, which stand for low-α red clump stars. Disturbed cases are those at 100 Myr or later with a breathing gradient of at most 8 km/s/kpc. Beside the primary result, report the other pairs, every breathing bin, and the [error missed](comparisons.md#measures-of-success) when populations agree.

The detection test is inconclusive with fewer than 30 cases above 10%, or if they come from fewer than 5 separate disturbances. Apply this overall and at each breathing strength. Where it is inconclusive, report the largest error that breathing of that size allows.

**Keep two populations only if** they also beat model 8 on held-out 3D runs, by at least 0.05 in ROC AUC, or 10 percentage points in detection rate at a false-alarm rate of 5%, with the same total number of stars (H6). The [design page](../methods/stage1-design.md#comparison-with-model-8) defines the cases, the noise and the versions of model 8. Report the same comparison on held-out 1D runs as a benchmark that decides nothing, because 1D leaves out tilt and the other 3D effects that could make the populations respond differently. If model 8 does as well in 3D and meets either threshold, continue with the single-population test and rewrite the research question around it. Stages 3 and 5 then use model 8 as the main test, with its own thresholds from null tests 1 and 2, and report the population difference beside it. If the 3D runs are not finished when the real-data choices are locked, lock both tests and report both.

**Otherwise do not move to normalising flows or Stage 4.** Still complete the Jeans-based real Gaia analyses in Stages 2, 3 and 5 using the Stage 1 calibration, and report how much error a tracer comparison can miss alongside the Gaia results or upper limits.

## Stage 2: published disagreements

The development-slice rule applies here too. Work on mocks and from published tables and fits can start now. Anything that needs survey stars outside l = 60° to 120°, such as reproducing Cheng et al. from the stars, waits until the choices for [Stage 3](#stage-3-gaia-dr3) and [Stage 5](#stage-5-gaia-dr4) are locked.

* Reproduce the Cheng et al. thin and thick disc result, with both the differential and the integral forms. Vary the tilt term separately within each form
* Reproduce the Sivertsson et al. (2018) result with and without tilt. The disagreement appears only with tilt, so test whether the tilt model causes it
* Reproduce the Li and Widrow cold and hot result, and compare accelerations with full uncertainties at 200, 400, 800 and 1,200 pc. Then repeat it with stars split by abundance. This tests whether splitting by orbit creates the disagreement near the plane
* Report acceleration at several heights as well as density in every comparison. A small acceleration difference near the plane can become a large density difference
* Estimate the share of each disagreement caused by tilt, selection, the density law, the rotation curve, the one-dimensional approximation, mixed populations and disc scale lengths. Give uncertainties, and allow for causes that overlap
* Test this budget first on mocks where the size of each cause is known
* Compare what remains with the range of differences seen in Stage 1

## Stage 3: Gaia DR3

### Gaia DR3 Jeans analysis and null tests

This is core work. Preparation runs in parallel with Stage 1, strictly inside the [development slice](../methods/sample.md#the-development-slice) (l = 60° to 120°). Do not query or download Gaia data outside the slice until all analysis choices and the thresholds from null tests 1 and 2 are committed.

* Model dust, catalogue selection, missing XP spectra, parallax-inversion bias (including the 10% parallax-error cut), tilt and mean-radius matching inside the development slice
* Use red clump stars as the primary sample (planning for an upper limit; see [What Gaia can reach](data.md#what-gaia-can-reach)), and check the high-α share, abundances and completeness of all giants out to 3 kpc as a candidate second sample
* Run null tests 1 and 2 (see [Null tests](false-signals.md#null-tests)), adding each systematic separately and then together, to fix the false-alarm thresholds for real data
* Lock the sample cuts, tracer class, selection model, estimator and thresholds before leaving the slice. Lock them for DR4 at the same time, because DR4 covers the same sky and many of the same stars
* Run the locked Jeans comparison on the remaining 300° of Gaia DR3 (excluding l = 60° to 120°), with random splits of the same stars to measure scatter
* Compare the population difference against the random-split scatter and the thresholds from null tests 1 and 2, or report an upper limit if no difference exceeds them
* Report the limit whatever its size, beside the [working target](data.md#precision-needed) and the smallest difference that the sample could have detected. The [precision estimate](../results/full-height-fit.md) suggests that red clump stars alone will miss the target

### Normalising flows on Gaia DR3 (conditional on Stage 1)

Run this branch only if the [Stage 1 decision](#stage-1-decision) allows moving to normalising flows.

#### 2D flow test

Do this before any 3D work.

* Train flows on snapshots of the toy model in height and vertical velocity
* Solve for the acceleration with Deep Potential’s own loss
* Measure the bias at 12 and 25 km/s in the steady-state run (null test 1)
* Repeat for uniform and breathing kicks at 50, 150, 300 and 500 Myr, and compare with the exact results
* As an optional extra, train a conditional flow on the same snapshots. Repeat with several levels of smoothing, because the answer may depend on it. Use it on real data only if it has a smaller total error than a flow with modelled selection

**Continue to 3D if** the difference in bias between the populations is smaller than the disequilibrium signal, or can be measured and removed.

#### 3D flow maps on Gaia DR3

* Reproduce a published acceleration map
* Measure how scatter falls with more training runs and more stars
* Split the sample and measure the difference
* Repeat with random splits of the same stars, which should show no difference
* Run null test 2 with the selection expected for the DR3 sample

**Continue if** the population difference exceeds both the random-split scatter and the thresholds from null tests 1 and 2. If it does not, publish an upper limit if it is tight enough to be useful.

## Stage 4: realistic simulated galaxies

* First, screen the adopted **C3b** basis for model 5 ([H3 disturbance classes](../methods/h3-disturbance-class.md#stage-4-protocol)). Add known false accelerations (halo density, disc surface density and scale height) by changing $\partial f_k/\partial t$ by $-b\,\partial f_k/\partial v$ in every population, and measure the absorption fraction $A(b; G)$ under the exact inference weighting. Reject any basis size or training bank that absorbs more than 50% of any linear combination of them, with all populations combined
* Test model 5 on disturbances outside its named class, and report how the error changes
* Add dust, crowding, distance errors and selection to disturbed simulated galaxies
* Run null test 3
* Test models 1 to 6 and model 9 on galaxies held back from development

**Continue to a corrected field if** model 5 beats model 9 by at least 20%. Otherwise, use the difference as a diagnostic only.

## Stage 5: Gaia DR4

This is core work. It runs outside the [development slice](../methods/sample.md#the-development-slice) (excluding l = 60° to 120°) using the estimator validated in Stage 3: Jeans by default, plus normalising flows if Stage 1 and the 2D flow test passed.

* Run on DR4 with the choices locked before the Stage 3 run. If one has to change after the DR3 result has been seen, say so, and report the DR4 result as exploratory
* Do not treat DR4 as an independent confirmation of DR3, because the two share many stars
* Compare with the pulsar accelerations
* Calculate the range of accelerations allowed by a limit on $\partial f_k/\partial t$. Take the limit from simulations matched to observed breathing, and fix it before using the real data
* Recalculate local dark matter density with the added uncertainty, as a range and a best value. Let the slope of the rotation curve vary: a change from −1.7 to −4.6 km/s/kpc shifts the density by about 0.003 M⊙/pc³

See [Publication](#publication) for the paper plan.

## First pass

Start with a thin version of the whole chain, review the draft output, and then improve the weakest step. The first pass [has been run](../results/first-pass.md).

The first pass does not model selection properly and supports no claim about gravity. The [Stage 1 decision rules](#stage-1-decision) still govern any move to normalising flows.

## Layers

1. Forward model: 1D discs, fixed and self-gravitating, with kicks and forcing
2. Estimators: Jeans and pointwise methods
3. Errors and selection: noise, tilt and incompleteness
4. Experiments: the Stage 1 comparisons
5. Extensions: 3D simulations, normalising flows and the Stage 4 joint fit

A core real-data track runs in parallel with these from the start: the Gaia DR3 and DR4 sample, selection and dust modelling, null tests, Stage 2 attribution, and full-sky runs outside the development slice once choices are locked. Each layer has tests, and later work depends only on tested parts.

## Outputs

The [question page](../project/question.md#outputs) lists the core outputs that complete the project, including the documented Gaia sample, selection functions and real-data population-difference estimates (or upper limits). Conditional follow-ups could add:

* Normalising-flow maps of where populations disagree, if Stage 1 and the 2D flow test pass
* A joint fit that allows for disequilibrium (Stage 4), if it passes the false-acceleration check
* New observations, such as spectra to check velocities or abundances. Choose targets after Stage 2 and Gaia DR4 show which error matters most. Check existing survey archives first

## Publication

* One combined main paper covers both the simulation calibration (Stage 1, with the uniqueness argument as a short theory section) and the real Gaia DR3 and DR4 analysis (Stages 2, 3 and 5)
* Working drafts in `paper/paper.md` track progress toward that paper
* Stage 4, if it passes its false-acceleration check, can join the main paper or appear as a follow-up
* Release the code, simulated data and real-data analysis pipeline with the main paper, plus any trained flow models if flows are included
* Release an early version as a preprint after Stage 1, without waiting for the Gaia results. Then submit the combined paper to a journal such as MNRAS or Physical Review D

## Risks

The numbered models are defined under [Models to compare](comparisons.md#models-to-compare), and the null tests under [Null tests](false-signals.md#null-tests).

| Risk | Response |
|---|---|
| Populations share most of the error | Tested first, in Stage 1, with a phase-spiral fit as a further check. A negative result is publishable |
| Phase-spiral fits work only where the spiral is clean | Set the selection rule before fitting, and report the fraction of regions rejected |
| Training scatter hides the effect (Stage 3 flow branch) | Jeans estimates are the primary real-data method. Measure flow scatter before any flow result |
| Flow bias differs between populations (Stage 3 flow branch) | 2D flow test at the start of the Stage 3 flow branch |
| Tilt or selection looks like disequilibrium | Stage 2, null test 2, matched samples and limits on the selection gradient |
| Velocity errors or a changing mix of stars look like a population difference | Correct for errors, use a complete absolute magnitude range, and measure each effect in null test 2 |
| No gain over the best single population | Models 3 and 9 are required baselines |
| The disequilibrium term absorbs a false acceleration | Joint test and false-acceleration check before Stage 4. If no constraint passes, report a range only |
| Averaging the two sides hides a true asymmetry in gravity | Report each side as well as the average, and compare with pulsar accelerations |
| The best population in simulations is not the best in the Galaxy | Fix the choice before using real data. Report the 25 km/s reference and the spread between dispersions |
| A second population adds nothing to a velocity test on one | Model 8 is a required baseline, and Stage 1 compares contour shapes in 3D. If there is no gain, switch to the single-population test |
| Real breathing is too weak, or real populations too alike, to give a detectable difference | Test 1 to 8 km/s/kpc and realistic dispersions in Stage 1, use greater heights, and combine locations |
| Another group publishes first. The ClearPotential group has already suggested comparing subpopulations | Release the Stage 1 calibration as a preprint when it is done, as an early version of the combined paper |
| The novelty search missed a paper | Check the citation lists in NASA ADS, and repeat the search before submitting |
