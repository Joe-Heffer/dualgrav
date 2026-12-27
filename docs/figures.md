# Figures

`scripts/explain_figures.py` draws these figures each time the site is built. None reads survey data. The [parameters, git commit and package versions](figures/explain_figures.json) are recorded.

## The development slice

![The development slice seen from above, covering Galactic longitude 60° to 120°, and from the side, showing the sampled heights on each side of the plane](figures/explain_slice.png)

The analysis is built on this part of the sky only. The rest is kept for the final result. The limits come from the [development slice](specs/development-slice.md) and [first-pass sample](specs/first-pass-sample.md) specifications. No stars are plotted.

## The two populations

[The two populations](populations.md) has figures of how they are chosen.

## The toy model after a kick

![Simulated cold stars winding up in height and velocity after a breathing kick, above the error in the Jeans estimate over time for the cold and hot populations](figures/explain_toy.png)

This is a simulation in one dimension with a fixed potential and no self-gravity. It uses a 5 km/s breathing kick and the Jeans estimator at 400 pc. The sizes of the errors are not predictions for the Milky Way.
