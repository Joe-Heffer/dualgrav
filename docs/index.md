# Stellar populations and the Milky Way’s gravity

**Can two groups of stars tell us when we have measured the Milky Way’s gravity wrongly?**

We can’t see dark matter, but we can see how stars move. Stars near the Sun bob up and down through the disc of the Milky Way, and their motion shows how strongly gravity pulls them back. From that, astronomers can estimate how much matter is there, including dark matter.

Most of these estimates assume that the Galaxy has settled into a steady state ([de Salas and Widmark (2021)](https://arxiv.org/abs/2012.11477)). It hasn’t. Something has disturbed the disc, and its stars are still moving in response ([Antoja et al. (2018)](https://arxiv.org/abs/1804.10196)). That can throw the estimates off ([Haines et al. (2019)](https://arxiv.org/abs/1903.00607)), and it is hard to tell by how much.

## The idea

Take two groups of stars in the same place: a “cold” group with slow vertical motions, and a “hot” group with faster ones. Both feel the same gravity, so both should give the same answer. If they disagree, something has gone wrong. The disturbance could be to blame, or the way the stars were selected, or the method itself.

There is a catch. Both groups can be wrong by the same amount, and then they agree on the wrong answer.

This project asks how much of the disagreement comes from the disturbance, and how much of the error the comparison misses. [Banik, Widrow and Dodelson (2017)](https://doi.org/10.1093/mnras/stw2603) proposed using disagreement between populations to reveal disequilibrium, building on the multiple-population method of [Bovy and Rix (2013)](https://doi.org/10.1088/0004-637X/779/2/115). Their one-dimensional example also showed that populations can agree closely while all being wrong.

## The aim

**The aim is to find out how far this test can be trusted.** We run it on simulated discs, where the true gravity is known, and measure the errors that it catches and misses.

The main output is a paper with tables that show how wrong an estimate can be when two populations agree, together with the code and simulated data. Mapping gravity with Gaia data, and revising estimates of dark matter, are possible later steps. The [question page](project/question.md#purpose) says more.

Read the [working draft paper](https://joe-heffer.github.io/dualgrav/paper/) ([PDF](https://joe-heffer.github.io/dualgrav/paper/dualgrav-paper.pdf), [EPUB](https://joe-heffer.github.io/dualgrav/paper/dualgrav-paper.epub)), rebuilt automatically from `main`.

<div data-player="spiral" markdown>
![Simulated cold stars winding up in height and velocity after a kick, above the error in the gravity estimate over time for the cold and hot groups](figures/explain_toy.png)
</div>

*Simulated. After a kick, a plot of the stars’ height against vertical velocity winds into a spiral. This is a [phase spiral](glossary.md), not a spiral arm. The chart shows the error in the gravity estimate from each group. The [toy model results](results/toy-models.md) have the details.*

## Where the project stands

* **Theory and proofs.** Exact error formulae, rigid-body motion of a uniformly kicked disc, uniqueness tests and shared-potential fits are checked with SymPy and formalised in Lean 4 ([claims and checks](methods/claims.md)). Independent specialist review is still open.
* **One-dimensional simulations.** Fixed-potential and self-gravitating models test kicks, continuing spiral forcing, late-time phase mixing, the single-population velocity test and alternative losses ([toy model results](results/toy-models.md), [estimator checks](results/estimator-checks.md)).
* **Stage 1 preparation.** Calibration metrics, a baseline population selection rule and a locked 102-run 1D train/held-out catalog are ready ([Stage 1 design](methods/stage1-design.md)), alongside an H3 disturbance-class proposal ([H3 disturbance classes](methods/h3-disturbance-class.md)) and independent [pulsar detectability](methods/pulsar-detectability.md) bounds. **Held-out runs have not been executed.**
* **Real-star pipeline checks.** An exploratory first pass on Gaia DR3 red clump stars in the 60°–120° development slice — plus audits of dust, missing XP spectra, Gaia DR4 velocity errors and APOGEE purity — shows that selection effects and small high-α star counts dominate ([first pass](results/first-pass.md), [count audit](results/count-audit.md), [errors and selection](results/errors-and-selection.md)). **Nothing on this site measures the Milky Way’s gravity.**

## Where to look

| To find | Read |
|---|---|
| What is being asked, and why | [The question](project/question.md), [theory](project/theory.md) and [prior work](project/prior-work.md) |
| What will be done | [Stages and decisions](study/stages.md), [models and measures](study/comparisons.md), [false signals](study/false-signals.md) and [data](study/data.md) |
| Models, estimators and convergence | [Toy models](methods/toy-models.md), [estimators](methods/estimators.md), [velocity test](methods/velocity-test.md), [full-height fit](methods/full-height-fit.md) and [convergence](methods/convergence.md) |
| Proofs and verification | [Error formulae](methods/error-formulae.md), [rigid motion](methods/rigid-motion.md), [uniqueness](methods/uniqueness.md), [H3 classes](methods/h3-disturbance-class.md), [formal verification](methods/formal-verification.md) and [claims](methods/claims.md) |
| Stage 1 and pulsar bounds | [Stage 1 design](methods/stage1-design.md) and [pulsar detectability](methods/pulsar-detectability.md) |
| Simulation results | [Toy models](results/toy-models.md), [estimator checks](results/estimator-checks.md), [full-height fit](results/full-height-fit.md) and [early checks](results/early-checks.md) |
| Real-star checks | [First pass](results/first-pass.md), [count audit](results/count-audit.md), [errors and selection](results/errors-and-selection.md) and [limitations](results/limitations.md) |
| How to run the code | [Getting started](code/getting-started.md), [code reference](code/reference.md), [conventions](code/contributing.md) and [use of AI](code/ai-use.md) |
| Terms and literature | [Glossary](glossary.md) and [literature](literature/README.md) |

Planned work is in [GitHub issues](https://github.com/Joe-Heffer/dualgrav/issues).
