# The question

> When stellar populations disagree about the Milky Way’s gravity, how much of the disagreement is caused by disequilibrium, and how much of the true error does it miss?

This page, the [theory](theory.md) and the [study design](../study/stages.md) define the research. Version 3.2, 28 December 2026. This revision makes real Gaia DR3 and DR4 analysis (Stages 2, 3 and 5) a primary goal alongside simulation calibration (Stages 0 and 1), decouples Jeans-based real-data work from the Stage 1 flow gate while keeping the 60° to 120° development-slice rule intact, and combines simulation calibration and real Gaia results into one main paper. Earlier versions are in the git history.

**What had been seen before version 3.2.** No held-out simulation run had been viewed, and no survey data outside the development slice beyond the [streaming exception](../methods/sample.md#data-sources). These had been seen:

* The [toy-model results](../results/toy-models.md)
* The training-only 1D runs. On them, the primary pair passed the error-reduction rule, then scored at a single height, and failed the detection rule. The error-reduction rule has [since moved to a height window](../methods/stage1-design.md#disclosure-of-what-has-been-seen), and the pair now [passes neither rule](../methods/stage1-design.md#against-model-9)
* The [first-pass accelerations](../results/first-pass.md#result) of real stars in the slice, where the two populations disagree in one of four height windows
* The [count audit](../results/count-audit.md), the [error and purity checks](../results/errors-and-selection.md), and the [precision estimate](../results/full-height-fit.md), which finds too few high-α red clump stars for the target

**What changed.** Failing the Stage 1 decision used to stop the project. It now stops only the flows and Stage 4. The hypotheses, the sample cuts and the numerical thresholds are the same as before this revision. The Stage 1 decision rules did change after version 3.1, and the [design page](../methods/stage1-design.md#disclosure-of-what-has-been-seen) records what had been seen then.

## Purpose

**The purpose is to measure how far agreement between stellar populations can be trusted as a check on the Milky Way’s gravity, and to apply that calibrated test to real Gaia data.**

The comparison is already used as a check on real data, for example by [Schutz et al. (2018)](https://arxiv.org/abs/1711.03103). No study found so far has measured what that agreement is worth. This project measures it in simulations, where the true gravity is known, and applies it to real Gaia observations.

The research question has two core parts:

* **Calibration in simulations (core).** How much of the true error does the comparison catch, and how much does it miss? Simulations where the true gravity is known answer this
* **Application to real Gaia data (core).** How much of published disagreements is caused by disequilibrium, what do Gaia DR3 and DR4 show once dust, selection, tilt and radial offsets are controlled, and what range of local dark matter densities remains allowed?

### Outputs

The project is complete when it has produced these four things:

1. **One combined main paper** covering both the simulation calibration (how much error the comparison catches and misses, and whether a second population does better than simpler checks on one) and the real Gaia DR3 and DR4 analysis (attribution of published disagreements, population comparison or upper limits, pulsar cross-check and local dark matter uncertainty range)
2. **Calibration tables:** detection rates, false-alarm rates and the size of missed errors, by type and strength of disturbance
3. **A documented Gaia sample and selection model** with population labels, null tests and real-data population-difference estimates (or upper limits)
4. **A citable release** of the code, simulated data and reproducible analysis scripts

The aim is a statement that other researchers can use: “If two populations agree to within X%, the acceleration could still be wrong by up to Y%, for disturbances of this kind.” X and Y are not known yet. One rule may not hold for every disturbance, and that would also be a result.

A negative simulation calibration or a real-data upper limit still completes the project, however weak the limit is. The paper must then say what size of difference the data could have detected. The core outputs do not depend on a correction method (joint fit) that works, or on a positive detection of disequilibrium in Gaia.

### Possible follow-ups

These go ahead only if the [decision rules](../study/stages.md) allow it:

* A joint fit that allows for disequilibrium (Stage 4 / H3), conditional on passing the false-acceleration check
* Normalising-flow 3D maps on Gaia data, conditional on passing the Stage 1 decision rules and the 2D flow test
* New targeted observations (such as spectra) if Stage 2 and Gaia DR4 show an error that existing archives cannot settle

## Weighing the disc with stars

Stars near the Sun move up and down through the Galactic plane while they orbit the Galaxy. Gravity pulls them back each time. The faster they move and the more tightly they are packed around the plane, the stronger the pull must be. [Oort (1932)](https://scixplorer.org/abs/1932BAN.....6..249O) used this to measure the pull near the Sun, and the [summary of the paper](../literature/oort-1932.md) explains how. He also compared groups of stars with different luminosities, and took their agreement as support for his result.

The strength of the pull at different heights shows how much matter is present. Taking away the stars and gas leaves an estimate of the local dark matter. [Read (2014)](https://arxiv.org/abs/1404.1938) and [de Salas and Widmark (2021)](https://arxiv.org/abs/2012.11477) review these measurements.

## The steady-state assumption

A survey such as Gaia ([Gaia Collaboration (2023)](https://arxiv.org/abs/2208.00211)) gives one snapshot. It shows where stars are and how fast they move, but not how the pattern is changing. Most methods fill the gap by assuming that the pattern is steady ([de Salas and Widmark (2021)](https://arxiv.org/abs/2012.11477)).

The Milky Way’s disc is not steady. Its stars form a spiral when plotted by height and vertical velocity, which is a sign that something disturbed them ([Antoja et al. (2018)](https://arxiv.org/abs/1804.10196)). This is called disequilibrium. A steady-state method reads the leftover motion as gravity, so its answer is wrong by an unknown amount.

Simulations give different answers about the size of the error:

* [Haines et al. (2019)](https://arxiv.org/abs/1903.00607) found that a steady-state method overestimates the surface density in underdense parts of a disturbed disc
* [Sivertsson et al. (2022)](https://arxiv.org/abs/2201.01822) recovered the dark matter density of two simulated galaxies within their uncertainties, once they allowed for tilt and the rotation curve. They put the time-dependent terms at less than 10% of the dark matter density

Two simple kinds of disturbance matter here ([Widrow et al. (2014)](https://arxiv.org/abs/1404.4069)):

* **Bending:** the whole disc moves the same way
* **Breathing:** the two sides move in opposite directions, away from the plane and back

<div data-player="kicks" markdown>
![Velocity and height distributions of the cold and hot toy populations](../figures/explain_populations.png)
</div>

*Simulated cold stars (12 km/s) in the fixed potential, after a 5 km/s kick. A uniform kick is a bending disturbance, and moves the disc from side to side. A breathing kick makes it thicker and thinner. [Parameters and commit](../figures/animation.json).*

## Comparing two populations

A population is a group of stars with something in common, such as age or chemistry. A cold population has small random velocities and stays near the plane. A hot population has larger ones and reaches greater heights.

All stars at one place feel the same acceleration. [Banik, Widrow and Dodelson (2017)](https://doi.org/10.1093/mnras/stw2603) proposed using this to reveal disequilibrium.

The difference between two populations’ estimates contains no gravity. It can only come from:

* disequilibrium
* selection effects, where a survey misses some stars more than others
* the method itself

This is similar to comparing two atomic species in the same field to separate gravity from other effects.

Published comparisons show that the cause can be hard to identify. [Büdenbender et al. (2015)](https://arxiv.org/abs/1407.4808) found that groups of stars agreed only when tilt, the coupling between radial and vertical motion, was included. [Sivertsson et al. (2018)](https://arxiv.org/abs/1708.07836) used the same data with tilt included and found inconsistent results. They list tilt, the data, the rotation curve and disequilibrium as possible causes.

## What the comparison can miss

An error that both populations share cancels in the difference. Agreement is therefore not proof that the answer is right. In one simulated case from Banik et al., three populations agreed with each other far better than with the truth. The [summary of the paper](../literature/banik-widrow-dodelson-2017.md) has the details.

## What the test is for

The main expected use of the test is to detect breathing modes, where the two sides of the plane move in opposite directions. When the whole disc moves together, averaging the two sides removes most of the error with one population, and the population difference can miss it completely. The [toy model results](../results/toy-models.md#averaging-the-two-sides-of-the-plane) show both cases.

Using the difference to correct the acceleration is still tested, but looks unlikely to pass.

## Hypotheses

The numbered models are defined under [Models to compare](../study/comparisons.md#models-to-compare).

* **H1.** In held-out simulations, the population difference predicts the error in the two-sided average of the best single population better than assuming no error. The effect is expected mainly for breathing modes.
* **H2.** Gaia data show population differences larger than the method’s own scatter, after allowing for tilt, selection and the rotation curve.
* **H3.** For a class of disturbances named in advance, a joint model with several populations and a shared potential gives smaller errors than the best single population averaged over both sides of the plane. The result applies only to that class.
* **H4.** Allowing for the error that the test misses changes the uncertainty on local dark matter density. This is reported as a range of allowed values as well as a best value.
* **H5.** In held-out simulations with a visible spiral, a phase-spiral fit detects error that the populations share and their difference misses.
* **H6.** In 3D simulations, two populations predict the error better than a velocity test on one population with the same total number of stars.

H1, H2, H4 and H6 are the core, and H5 supports them. H3 is a possible follow-up, and the most ambitious. A negative result on H1 or an upper limit on H2 still completes the core project.

## What the project can and cannot show

It can show whether comparing populations is a reliable check on maps of the Galaxy’s gravity, and how much error the check misses. It cannot settle whether dark matter exists.

A preprint from May 2026 ([arXiv:2605.10857](https://arxiv.org/abs/2605.10857)) reports that Milky Way data disfavour MOND at more than $13\sigma$. Its vertical analysis uses the phase spiral and does not assume a steady state. Its rotation curve does assume one. This project’s results on vertical forces would not test that claim directly.

## What this project would add

No paper found so far completes any of these. Several are partly done, so the claims are limited to what remains. The Banik et al. and Cheng et al. citation lists have been checked in NASA ADS; the remaining checks are tracked in [Stage 0](../study/stages.md#stage-0-novelty). [Prior work](prior-work.md) gives the evidence.

1. **Error captured.** Measure how much of the true error the population difference captures in 3D simulations, over many snapshots, with false-alarm rates, selection and measurement errors. Banik et al. measured one 1D case, so the existence of shared error is not a new finding
2. **Flow maps.** Apply the test to 3D acceleration maps made with normalising flows. Buckley et al. (2022), from the ClearPotential group, suggested comparing tracer subpopulations but did not do it
3. **Budget of causes.** Assign a share of each published disagreement to disequilibrium, tilt, selection, the rotation curve and method error, and test the method on mocks. Showing that tilt or the density law does not explain a disagreement is already done
4. **Shared potential.** Fit one shared potential with a constrained disequilibrium term for each population, and test it on vertical acceleration. Kipper et al. fitted a static potential with one non-stationary term to a single sample, so a joint fit with such a term is not new
5. **Phase spiral.** Test whether the difference between a phase-spiral fit and a steady-state fit at the same place measures the error that all populations share
6. **One population against two.** Calibrate a one-population velocity test against known acceleration error, and measure what a second population adds. The one-population test itself is not new
7. **Two-sided averaging.** Measure the error that remains after averaging the two sides, by type of disturbance and local density. Haines et al. showed the effect without measuring the remainder

Items 1, 3, 6 and 7 are the core, together with the calibrated Gaia DR3 and DR4 comparison and local dark matter uncertainty range; item 5 supports them. Item 2 (flow maps) proceeds if Stage 1 and the 2D flow test pass, and item 4 (shared potential with a disequilibrium term) is a possible follow-up.

Item 1 is the strongest claim. Item 2 is the most exposed to another group publishing first.
