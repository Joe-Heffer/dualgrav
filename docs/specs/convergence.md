# Numerical convergence

This page says how the project checks that the equations of both 1D models are solved accurately. It does not test whether the models describe the Galaxy.

## The limit

**The acceptable change is 0.002 km/s/Myr.** It was set before the first convergence run, and must not be loosened afterwards.

* It is the numerical error already allowed by the tests of the self-gravitating disc. The plan quotes errors to 0.001 km/s/Myr, so a larger change would alter quoted figures by more than their last digit or two
* It is absolute, because the errors are compared with each other and with the true acceleration, which is 1.3 to 1.5 km/s/Myr at 400 pc
* What had been seen when it was set: the published error tables at the default settings, and the error with no kick, which was below 0.001 at 400 pc up to 300 Myr. No kicked run of this package had been repeated at another resolution. The plan mentions one convergence check of a different model, at 300 Myr, without giving its result

## What is measured

The error is the estimate minus the true acceleration, as a function of time. A run at one resolution is subtracted from a run at another, time by time. The change is the RMS of that difference over a time window. It cannot be smaller than the change in the windowed RMS error, so errors that shift in time cannot cancel.

The change is measured for the cold error, the hot error and the cold–hot difference, in every combination of:

* least squares and both forms of the [Jeans estimator](jeans-estimator.md)
* uniform and breathing kicks of 5 km/s
* 400 and 800 pc, on both sides of the plane for the self-gravitating disc
* 0 to 100, 100 to 300 and 300 to 600 Myr

## What is varied

Each setting is changed alone, with the others at their defaults. The levels are 4 and 2 times coarser than the default, and 2 and 4 times finer. The time step also has a level 8 times coarser.

| Setting | Fixed potential | Self-gravity |
|---|---|---|
| Time step `dt` | 0.25 Myr | 0.5 Myr |
| Height step `dz` | 2 pc | 2 pc |
| Velocity step | 0.2 pc/Myr | 0.4 pc/Myr |
| Height table spacing | none | 5 pc |
| Height table reach `z_max` | none | 6,000 pc, against 3,000 and 12,000 pc only |
| Particles per population | none | 400,000 |

One more run makes every setting twice as fine together, except the table’s reach. It looks for errors that only show in combination.

## The rules

* **A default passes** if the change between it and the finest level is below the limit in every case. The combined run must pass too
* **If a default fails**, propose the coarsest tested level that passes against the finest. If no level passes, say that convergence was not shown
* **Leapfrog’s error should fall as the square of `dt`.** The observed order is the base-2 logarithm of the ratio between successive changes when `dt` is halved. An order of 1.8 to 2.2 counts as second order
