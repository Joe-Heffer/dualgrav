# Stellar populations and the Milky Way’s gravity

When stellar populations disagree about the Milky Way’s gravity, how much of the disagreement is caused by disequilibrium, and how much of the true error does it miss?

Most methods for measuring the Galaxy’s gravity assume that its stars are in a steady state. The Galaxy has been disturbed, so the answers contain an error. Two populations of stars at the same place feel the same gravity, so they should give the same answer. If they disagree, something is wrong with at least one of the estimates. If they agree, they may still share an error.

This project measures how far that comparison can be trusted, first in simulations where the true gravity is known. [Banik, Widrow and Dodelson (2017)](https://arxiv.org/abs/1608.03338) proposed the comparison.

## Status

!!! warning "Nothing here yet supports a claim about gravity"

    There are two tested 1D toy models, and a selected sample of real stars. No gravity has been estimated from the real stars.

| Part | State |
|---|---|
| Toy model with fixed gravity | Working and tested |
| Toy model where the disc moves in its own gravity | Working and tested. One figure in the plan is [not reproduced](limitations.md) |
| Mock star samples | Working and tested |
| Sample of real stars | Selected and split by chemistry. There are [too few high-α stars](sample.md#there-are-too-few-high-stars) |
| Gravity from real stars | Not started |

## Main results so far

These come from the toy models, and are not predictions for the Milky Way.

* After a kick, both populations give a wrong acceleration. The cold population usually has the larger error, and the errors fade over hundreds of millions of years.
* When the whole disc is pushed one way and moves in its own gravity, a least-squares fit gives both populations the same error. Comparing them reveals nothing.
* When the two sides of the disc are pushed apart, the populations disagree.

The [results page](results.md) has the numbers.

## Where to look

* **Background:** [the problem](background.md), the [theory](theory.md), a [glossary](glossary.md) and the [literature](literature/README.md)
* **Methods:** the [toy models](models.md), and the [estimators and error measures](estimators.md)
* **Data:** the [sample of real stars](sample.md)
* **Results:** the [toy model results](results.md) and their [limitations](limitations.md)
* **Code:** [getting started](getting-started.md) and the [code reference](reference/index.md)
* **Project records:** the [plan](plan.md), which is the source of truth, and the decisions
* **Planned work:** [GitHub issues](https://github.com/Joe-Heffer/dualgrav/issues)
