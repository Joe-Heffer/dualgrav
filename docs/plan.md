# Project plan

Version 2.15, 27 December 2026. This page and the pages listed below are the source of truth for the project. Earlier versions are in the git history.

## Research question

When stellar populations disagree about the Milky Way’s gravity, how much of the disagreement is caused by disequilibrium, and how much of the true error does it miss?

The follow-on question is how much the missed error affects measurements of local dark matter.

## The idea

Stars reveal the Galaxy’s gravitational field through their positions and velocities. Most methods assume that the stars are in a steady state. The Galaxy is disturbed, so the answer contains an error.

Atom interferometers compare two species in the same field to separate gravity from other effects. Here, two stellar populations play the part of the two species. At the same place they feel the same acceleration, so the difference between their inferred accelerations contains no gravity. It contains only disequilibrium, selection effects and method error. This holds in any theory of gravity where stars of different types fall at the same rate.

The weakness is that any error shared by both populations also cancels. Agreement between populations is therefore not proof that the answer is right.

## What the test is for

The main use of the test is to detect breathing modes, where the two sides of the plane move in opposite directions. When the whole disc moves together, averaging the two sides removes most of the error with one population, and the population difference can miss it completely. The [toy model results](plan/toy-results.md#averaging-the-two-sides-of-the-plane) show both cases.

Using the difference to correct the acceleration is still tested, but looks unlikely to pass.

## Hypotheses

The numbered models are defined under [Models to compare](plan/models.md#models-to-compare).

* **H1.** In held-out simulations, the population difference predicts the error in the two-sided average of the best single population better than assuming no error. The effect is expected mainly for breathing modes.
* **H2.** Gaia data show population differences larger than the method’s own scatter, after allowing for tilt, selection and the rotation curve.
* **H3.** For a class of disturbances named in advance, a joint model with several populations and a shared potential gives smaller errors than the best single population averaged over both sides of the plane. The result applies only to that class.
* **H4.** Allowing for the error that the test misses changes the uncertainty on local dark matter density. This is reported as a range of allowed values as well as a best value.
* **H5.** In held-out simulations with a visible spiral, a phase-spiral fit detects error that the populations share and their difference misses.
* **H6.** In 3D simulations, two populations predict the error better than a velocity test on one population with the same total number of stars.

H1 could make a paper alone, whichever way the answer falls. H3 is the most ambitious.

## Status

* **First pass:** in progress. The development slice is defined, and its stars have been selected and split by chemistry. There are [too few high-α stars](decisions/0003-first-pass-sample.md#star-counts) in every height window
* **Stage 0, novelty:** provisionally met. NASA ADS has not been searched
* **Stage 1, shared error:** the 1D work can start. The decision thresholds are provisional, and must be fixed before the runs

Tasks are tracked in [GitHub issues](https://github.com/Joe-Heffer/dualgrav/issues).

## What the project can and cannot show

It can show whether comparing populations is a reliable check on maps of the Galaxy’s gravity, and how much error the check misses. It cannot settle whether dark matter exists.

A preprint from May 2026 ([arXiv:2605.10857](https://arxiv.org/abs/2605.10857)) reports that Milky Way data disfavour MOND at more than 13σ. Its vertical analysis uses the phase spiral and does not assume a steady state. Its rotation curve does assume one. This project’s results on vertical forces would not test that claim directly.

## Pages in this plan

| Page | Contents |
|---|---|
| [Working approach](plan/approach.md) | The first pass, layers, outputs and papers |
| [Prior work](plan/prior-work.md) | What is already known, and what this project would add |
| [Theory](plan/theory.md) | Where the error comes from, and when one snapshot is enough |
| [Toy model results](plan/toy-results.md) | What the 1D simulations show so far |
| [False signals](plan/false-signals.md) | Velocity errors, selection and smoothing that imitate disequilibrium |
| [Data and populations](plan/data.md) | Surveys, how to choose populations, and the precision needed |
| [Models and measures](plan/models.md) | The nine models, and how they are scored |
| [Null and selection tests](plan/tests.md) | Checks for effects that look like disequilibrium |
| [Stages and decisions](plan/stages.md) | The order of work, and the rules for continuing or stopping |
| [Risks](plan/risks.md) | What could go wrong, and the response |
| [Related work](plan/related-work.md) | Papers, with links |
| [Supporting files](plan/supporting-files.md) | Scripts and notes behind the plan |
