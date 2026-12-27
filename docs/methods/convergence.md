# Numerical convergence

This page says how the project checks that the equations of both 1D models are solved accurately. It does not test whether the models describe the Galaxy.

## The limit

**The acceptable change is 0.002 km/s/Myr.** It was set before the first convergence run, and must not be loosened afterwards.

* It is the numerical error already allowed by the tests of the self-gravitating disc. The project quotes errors to 0.001 km/s/Myr, so a larger change would alter quoted figures by more than their last digit or two
* It is absolute, because the errors are compared with each other and with the true acceleration, which is 1.3 to 1.5 km/s/Myr at 400 pc
* What had been seen when it was set: the published error tables at the default settings, and the error with no kick, which was below 0.001 at 400 pc up to 300 Myr. No kicked run of this package had been repeated at another resolution. The [early checks](../results/early-checks.md#continuing-disturbance-check) mention one convergence check of a different model, at 300 Myr, without giving its result

## What is measured

The error is the estimate minus the true acceleration, as a function of time. A run at one resolution is subtracted from a run at another, time by time. The change is the RMS of that difference over a time window. It cannot be smaller than the change in the windowed RMS error, so errors that shift in time cannot cancel.

The change is measured for the cold error, the hot error and the cold–hot difference, in every combination of:

* least squares and both forms of the [Jeans estimator](estimators.md)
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

## Results

Largest change between the default and the finest level, in km/s/Myr. For the last row it is the change from the default to the combined run.

| Setting | Fixed, 0 to 300 Myr | Fixed, 300 to 600 Myr | Self-gravity, 0 to 300 Myr | Self-gravity, 300 to 600 Myr |
|---|---|---|---|---|
| Time step | 0.0002 | 0.0002 | 0.0006 | 0.0005 |
| Height step | 0.0003 | 0.0007 | 0.0005 | 0.0007 |
| Velocity step | 0.0002 | 0.0018 | 0.0004 | **0.0027** |
| Table spacing | | | 0.0002 | 0.0006 |
| Table reach | | | under 0.0001 | under 0.0001 |
| Particles | | | 0.0001 | 0.0006 |
| All but reach | 0.0003 | 0.0011 | 0.0005 | 0.0018 |

Bold values are over the limit.

* **The fixed potential’s defaults pass** in every case up to 600 Myr
* **The self-gravitating disc’s defaults pass up to 300 Myr.** This covers the table in [toy model results](../results/toy-models.md#errors-with-self-gravity)
* **They fail between 300 and 600 Myr, because of the velocity step alone.** It is over the limit in 6 of 216 cases. The worst is the hot least-squares error at 400 pc after a breathing kick
* **The number of particles passes.** The default of 400,000 per population changes the errors by at most 0.0006 against 1,600,000
* **The combined run passes,** but by a small margin. By the rules, that does not make up for the velocity step
* **The cold–hot difference passes,** with changes of up to 0.0009 between 300 and 600 Myr

### Leapfrog

* **Fixed potential:** the observed order is 1.98 to 2.07 for every set of steps from 2 to 0.0625 Myr. No other error took over
* **Self-gravity:** it is second order for the longer steps. The median order is 2.0 for steps of 4 to 1 Myr and of 2 to 0.5 Myr, and 1.9 for 1 to 0.25 Myr, where some cases fall to 1.6. For steps of 0.5 to 0.125 Myr it is 1.3, with a range of 0.4 to 1.8. The changes there are only about 0.0002, so another small error takes over. Its source was not tested

### Proposed settings for 300 to 600 Myr

By the rules above, halve the velocity step to 0.2 pc/Myr (`n_v` = 2401) and keep the other defaults. The largest change from the velocity step is then 0.0005. This set was not tested against a run with every setting finer.

The defaults have not been changed. Do not quote self-gravity results after 300 Myr to better than about 0.003 km/s/Myr with them. That figure is the largest change seen from one setting. It is not an upper bound on the error.

### How the particles are placed

The first version of these runs spread particles evenly over a box in height and velocity, and weighted them by the density there. Most had almost no weight. The effective number, $(\sum w)^2/\sum w^2$, was 7 to 8% of the total. Now every particle has the same mass, and the steady state sets [where they are placed](toy-models.md#model-2-self-gravity).

* **What had been seen:** the first convergence results. The self-gravitating disc failed between 300 and 600 Myr for every setting but the table’s reach. The largest change was 0.0039 from the particles and 0.0050 in the combined run. No tested number of particles passed
* **How the new placement was chosen:** both were compared after a breathing kick, by the RMS error of the stored gravity within 1,000 pc of the plane at 300 to 600 Myr. The reference was 4,000,000 particles per population. With 400,000 particles, the error fell from 0.0005 to 0.00007 km/s/Myr. The two references agree to 0.00005. That comparison was a single run by hand, and is not in the scripts
* **What did not change:** the limit, the rules, the levels and the default settings

### Checks on the range of the grids

A range that is too short used to cut off stars without warning. It now raises an error if:

* the density at the end of the height table is over 10⁻⁴ of its peak for any population, or that share of the disc’s mass reaches the ends during a run. Losing this much of a 53 M⊙/pc² disc changes its pull by 0.00015 km/s/Myr
* the density at the end of the velocity grid is over 10⁻⁶ of its peak at any height and time. The grid must reach about 5.3σ, plus any mean velocity

The default ranges are too short for a population of 50 km/s. It needs a table to about 12,000 pc and velocities to about 320 pc/Myr. These limits were set after seeing the first convergence results, in which a table of half the default reach had passed.

### What this does not show

* Only the settings above were varied. The largest velocity was not, but it is now checked in every run
* The mixed kick was not tested
* The heights and kick strength were those listed above. Later times, stronger kicks or colder populations wind up more tightly and may need finer settings

*Run at commit `2a261f4` with `scripts/convergence_table.py`, and no random numbers.*

**What changed after the limit was set:** the second Jeans form was added to the package and so to the test, before any convergence result had been seen. The tests in `tests/test_convergence.py` repeat the fixed-potential check, and the self-gravity check up to 100 Myr.
