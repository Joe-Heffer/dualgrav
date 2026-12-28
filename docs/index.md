# Stellar populations and the Milky Way’s gravity

**Can two groups of stars tell us when we have measured the Milky Way’s gravity wrongly?**

We can’t see dark matter, but we can see how stars move. Stars near the Sun bob up and down through the disc of the Milky Way, and their motion shows how strongly gravity pulls them back. From that, astronomers can estimate how much matter is there, including dark matter.

Most of these estimates assume that the Galaxy has settled into a steady state ([de Salas and Widmark (2021)](https://arxiv.org/abs/2012.11477)). It hasn’t. Something has disturbed the disc, and its stars are still moving in response ([Antoja et al. (2018)](https://arxiv.org/abs/1804.10196)). That can throw the estimates off ([Haines et al. (2019)](https://arxiv.org/abs/1903.00607)), and it is hard to tell by how much.

The puzzle is part of a larger one. Dark matter and dark energy seem to make up about 95% of the Universe, and neither has been identified. This project bears on dark matter only. [Why it matters](project/why-it-matters.md) introduces both.

## The idea

Take two groups of stars in the same place: a ‘cold’ group with slow vertical motions and a ‘hot’ group with faster ones. Both feel the same gravity, so both should give the same answer. If they disagree, something has gone wrong. The disturbance could be to blame, or the way the stars were selected, or the method itself.

There is a catch. Both groups can be wrong by the same amount, and then they agree on the wrong answer.

This project asks how much of the disagreement comes from the disturbance and how much of the error the comparison misses. [Banik, Widrow and Dodelson (2017)](https://doi.org/10.1093/mnras/stw2603) proposed using disagreement between populations to reveal disequilibrium, building on the multiple-population method of [Bovy and Rix (2013)](https://doi.org/10.1088/0004-637X/779/2/115). Their one-dimensional example also showed that populations can agree closely while all being wrong.

## The aim

**The aim is to find out how far this test can be trusted, and to apply it to real Gaia data.** We run it on simulated discs, where the true gravity is known, to measure the errors that it catches and misses. In parallel, we apply the same Jeans-based comparison to Gaia DR3 and DR4, after controlling for dust, selection, tilt and radial offsets.

The main output will be one combined paper covering both the simulation calibration (with tables showing how wrong an estimate can be when two populations agree) and the real Gaia analysis (or upper limits), pulsar cross-check and local dark matter uncertainty range. The code, simulated data and analysis pipeline will be released with it. Normalising-flow maps and a joint disequilibrium fit are conditional follow-ups. The [question page](project/question.md#purpose) says more. There is a [working draft](https://joe-heffer.github.io/dualgrav/paper/) of the paper.

<div data-player="spiral" markdown>
![Simulated cold stars winding up in height and velocity after a kick, above the error in the gravity estimate over time for the cold and hot groups](figures/explain_toy.png)
</div>

*Simulated. After a kick, a plot of the stars’ height against vertical velocity winds into a spiral. This is a [phase spiral](glossary.md), not a spiral arm. The chart shows the error in the gravity estimate from each group. The [results page](results/toy-models.md) has the details.*

## Where the project stands

* **Theory.** The error formulae and uniqueness results are checked by computer algebra, and some are proved in Lean 4 ([claims and checks](methods/claims.md)). A specialist has not yet reviewed them
* **Simulations.** One-dimensional discs have been run with kicks and a continuing force ([toy models](results/toy-models.md)). Three-dimensional runs have not started
* **Stage 1.** The training runs are done. The held-out runs, which decide the result, have not been made. The [design page](methods/stage1-design.md#what-is-settled-and-what-is-left) says what is left
* **Real stars.** A [first pass](results/first-pass.md) has been made in a small part of the sky. It supports no claim about gravity

## Where to look

| To find | Read |
|---|---|
| The working draft of the paper | [Read it online](https://joe-heffer.github.io/dualgrav/paper/), or as a [PDF](https://joe-heffer.github.io/dualgrav/paper/dualgrav-paper.pdf) or [EPUB](https://joe-heffer.github.io/dualgrav/paper/dualgrav-paper.epub) |
| What is being asked, and why | [Why it matters](project/why-it-matters.md), [the question](project/question.md), [theory](project/theory.md) and [prior work](project/prior-work.md) |
| What will be done | [Stages and decisions](study/stages.md), [models and measures](study/comparisons.md), [false signals](study/false-signals.md) and [data](study/data.md) |
| How the work is done now | [Toy models](methods/toy-models.md), [estimators](methods/estimators.md) and the [sample of real stars](methods/sample.md) |
| What has been found | [Toy model results](results/toy-models.md), a [first pass on real stars](results/first-pass.md) and the [limitations](results/limitations.md) |
| How to run it | [Getting started](code/getting-started.md) and the [code reference](code/reference.md) |
| Terms and papers | [Glossary](glossary.md) and [literature](literature/README.md) |

Planned work is in [GitHub issues](https://github.com/Joe-Heffer/dualgrav/issues).
