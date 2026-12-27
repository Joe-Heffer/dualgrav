# Stellar populations and the Milky Way’s gravity

**Can two groups of stars tell us when we have measured the Milky Way’s gravity wrongly?**

We can’t see dark matter, but we can see how stars move. Stars near the Sun bob up and down through the disc of the Milky Way, and their motion shows how strongly gravity pulls them back. From that, astronomers can estimate how much matter is there, including dark matter.

Most of these estimates assume that the Galaxy has settled into a steady state. It hasn’t. Something has disturbed the disc, and its stars are still moving in response. That can throw the estimates off, and it is hard to tell by how much.

## The idea

Take two groups of stars in the same place: a “cold” group with slow vertical motions, and a “hot” group with faster ones. Both feel the same gravity, so both should give the same answer. If they disagree, something has gone wrong. The disturbance could be to blame, or the way the stars were selected, or the method itself.

There is a catch. Both groups can be wrong by the same amount, and then they agree on the wrong answer.

This project asks how much of the disagreement comes from the disturbance, and how much of the error the comparison misses. The idea of comparing groups of stars [was published in 2017](https://arxiv.org/abs/1608.03338) by Banik, Widrow and Dodelson. The aim here is to find out how far it can be trusted.

![Simulated cold stars winding up in height and velocity after a kick, above the error in the gravity estimate over time for the cold and hot groups](figures/explain_toy.png)

*Top: simulated stars wind into a spiral after a kick. Bottom: the error in the gravity estimate from each group as time passes. The [results page](results.md) has the details.*

## Where it’s up to

It’s early days. So far there are two simple computer models of a disc of stars. Each one gives the disc a kick, then compares the gravity estimated from each group with the true value, which is known because it’s a simulation.

The models already show the catch at work. When the whole disc is pushed the same way and moves in its own gravity, one of the two estimation methods gives both groups the same wrong answer.

Scripts now fetch a sample of real stars and count them, but no gravity has been estimated from them, so the project can’t say anything about the Milky Way itself. The [limitations page](limitations.md) explains what the models leave out.

## Where to look

* **Background:** [the problem](background.md), the [theory](theory.md), a [glossary](glossary.md) and the [literature](literature/README.md)
* **Methods:** the [toy models](models.md), and the [estimators and error measures](estimators.md)
* **Data:** the [sample of real stars](sample.md)
* **Results:** the [toy model results](results.md) and their [limitations](limitations.md)
* **Code:** [getting started](getting-started.md) and the [code reference](reference/index.md)
* **Project records:** the [plan](plan.md), which is the source of truth, and the [specifications](specs/index.md)
* **Planned work:** [GitHub issues](https://github.com/Joe-Heffer/dualgrav/issues)
