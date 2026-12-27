# dualgrav

When stellar populations disagree about the Milky Way’s gravity, how much of the disagreement is caused by disequilibrium, and how much of the true error does it miss?

Most methods for measuring the Galaxy’s gravity assume that its stars are in a steady state. The Galaxy has been disturbed, so the answers contain an error. Two populations at the same place feel the same gravity. A difference between their estimates must therefore come from disequilibrium, selection effects or the method. Any error they share stays hidden.

## Status

!!! warning "Nothing here yet supports a claim about gravity"

    The repository contains two tested 1D toy models, and scripts that fetch and select a small sample of real stars. No gravity has been estimated from them.

The model follows a cold (12 km/s) and a hot (25 km/s) population in a fixed potential after a sudden kick. It measures the error in two steady-state estimates of vertical acceleration: a least-squares fit and the Jeans equation.

## What the results do not show

* **The model leaves out self-gravity.** The plan reports that with self-gravity, both populations have the same error after a uniform kick, so their difference disappears.
* **It has one dimension.** It leaves out coupling between vertical and horizontal motion.
* **It has no selection effects or measurement errors.** Only the mock samples have sampling noise.
* **The kicks are idealised.** Their size and shape are not fitted to the Milky Way.
* **A small difference between populations does not mean a small error.** They can agree and both be wrong.

## Find out more

* [Getting started](getting-started.md): install and run the toy model
* [Figures](figures.md): the development slice and the toy model
* [The two populations](populations.md): how they are chosen
* [Project plan](plan.md): the source of truth
* [Code reference](reference/index.md): the `dualgrav` package
* [Planned work](https://github.com/Joe-Heffer/dualgrav/issues)
