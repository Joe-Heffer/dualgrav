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
| Time step | 0.0002 | 0.0002 | 0.0013 | **0.0025** |
| Height step | 0.0003 | 0.0007 | 0.0007 | **0.0032** |
| Velocity step | 0.0002 | 0.0018 | 0.0006 | **0.0031** |
| Table spacing | | | 0.0018 | **0.0032** |
| Table reach | | | under 0.0001 | under 0.0001 |
| Particles | | | 0.0010 | **0.0039** |
| All but reach | 0.0003 | 0.0011 | 0.0014 | **0.0050** |

Bold values are over the limit.

* **The fixed potential’s defaults pass** in every case up to 600 Myr
* **The self-gravitating disc’s defaults fail.** Every failure is between 300 and 600 Myr. Up to 300 Myr they are below the limit in every case, which covers the table in [toy model results](../results/toy-models.md#errors-with-self-gravity)
* **The cold–hot difference also fails,** by up to 0.0039 between 300 and 600 Myr
* **The windowed RMS errors change less,** by up to 0.0019 from any one setting and 0.0010 in the combined run. The limit applies to the change at each time, so this does not alter the verdict

### Leapfrog

* **Fixed potential:** the observed order is 1.98 to 2.07 for every set of steps from 2 to 0.0625 Myr. No other error took over
* **Self-gravity:** it is second order only roughly, and only for the longest steps. The median order is 1.9 for steps of 4 to 1 Myr, with a range of 1.6 to 2.1. For shorter steps it is 1.3, 0.7 and then 1.5, so another error dominates near the default of 0.5 Myr. A likely source is particle noise in the stored gravity, which was not tested separately

### Proposed settings for 300 to 600 Myr

By the rules above, the coarsest levels that pass are twice as fine as the defaults: `dt` 0.25 Myr, `dz` 1 pc, a velocity step of 0.2 pc/Myr and a table spacing of 2.5 pc.

**Convergence with particle number was not shown.** Going from 800,000 to 1,600,000 particles still changes the errors by up to 0.0025. A longer run with more particles is needed before a number can be proposed.

The defaults have not been changed. They are adequate up to 300 Myr. Do not quote self-gravity results after 300 Myr to better than about 0.005 km/s/Myr with them. That figure is the change seen in the combined run. It is not an upper bound on the error, because that run is not converged either.

### What this does not show

* Only the settings above were varied. The largest velocity and the range of starting energies were not
* The mixed kick was not tested
* The heights and kick strength were those listed above. Later times, stronger kicks or colder populations wind up more tightly and may need finer settings

*Run at commit `175a73a` with `scripts/convergence_table.py`, and no random numbers.*

**What changed after the limit was set:** the second Jeans form was added to the package and so to the test, before any convergence result had been seen. The tests in `tests/test_convergence.py` repeat the fixed-potential check, and the self-gravity check up to 100 Myr.

## Late times, 600 to 1,500 Myr (fixed potential)

The same protocol and [unchanged limit](#the-limit) of **0.002 km/s/Myr** were run to 1,500 Myr in the fixed potential, using windows of 0 to 100, 100 to 300, 300 to 600, 600 to 900, 900 to 1,200 and 1,200 to 1,500 Myr. Self-gravity from 600 to 1,500 Myr remains blocked by [#59](https://github.com/Joe-Heffer/dualgrav/issues/59).

Two things differ from the protocol above. The height and velocity steps have an extra level, 8 times finer than the default. The Jeans estimators are also judged on their own, as well as with least squares. The record does not say whether these were chosen before any late result had been seen. The verdict for all estimators together follows the original rule.

Each setting was varied up to 4 times finer for `dt` (0.0625 Myr) and 8 times finer for `dz` (0.25 pc) and velocity step (0.025 pc/Myr, `n_v` = 19,201). Largest change against the finest level, in km/s/Myr:

| Setting | Refinement | All estimators | Jeans only | Worst case (all estimators) |
|---|---|---|---|---|
| `dt` (0.5 Myr) | 0.5× | 0.0010 | 0.0010 | uniform, `jeans_central`, cold, 800 pc, 300–600 Myr |
| `dt` (0.25 Myr, default) | 1× | 0.0002 | 0.0002 | uniform, `jeans_central`, cold, 800 pc, 300–600 Myr |
| `dz` (2.0 pc, default) | 1× | **0.0105** | 0.0015 | breathing, `least_squares`, cold, 400 pc, 1,200–1,500 Myr |
| `dz` (1.0 pc) | 2× | **0.0025** | 0.0004 | breathing, `least_squares`, cold, 400 pc, 1,200–1,500 Myr |
| `dz` (0.5 pc) | 4× | 0.0005 | 0.0001 | breathing, `least_squares`, cold, 400 pc, 1,200–1,500 Myr |
| Velocity step (0.4 pc/Myr) | 0.5× | **0.0894** | 0.0001 | breathing, `least_squares`, hot, 400 pc, 1,200–1,500 Myr |
| Velocity step (0.2 pc/Myr, default) | 1× | **0.0236** | under 0.0001 | breathing, `least_squares`, hot, 400 pc, 1,200–1,500 Myr |
| Velocity step (0.1 pc/Myr) | 2× | **0.0057** | under 0.0001 | breathing, `least_squares`, hot, 400 pc, 1,200–1,500 Myr |
| Velocity step (0.05 pc/Myr) | 4× | 0.0012 | under 0.0001 | breathing, `least_squares`, hot, 400 pc, 1,200–1,500 Myr |
| All default vs 2× finer | 1× | **0.0135** | 0.0012 | breathing, `least_squares`, hot, 400 pc, 1,200–1,500 Myr |

Bold values are over the limit.

* **The default fixed-potential grid fails for `least_squares` after 600 Myr,** because the winding phase spiral introduces sharp ripples in $\partial f/\partial v$. It passes for both Jeans estimators (0.0012 km/s/Myr), because velocity moments integrate over those ripples smoothly
* **Leapfrog stays second order out to 1,500 Myr.** Across all trios of `dt` from 2.0 to 0.0625 Myr, the observed order is 1.968 to 2.063 (median 1.997 to 2.000) over 0 to 1,500 Myr, and 1.848 to 2.049 (median 1.990 to 2.000) over 600 to 1,500 Myr

### Proposed settings for 600 to 1,500 Myr (fixed potential)

Both proposals were checked directly against a run twice as fine on every setting together. Run times and memory are for one kick and both populations to 1,500 Myr in a single process, with `t_output` = 2 Myr.

| Grid | `dt` (Myr) | `dz` (pc) | Velocity step (pc/Myr) | `n_v` | Largest change vs 2× finer | Wall time | Peak traced memory | Single snapshot array |
|---|---|---|---|---|---|---|---|---|
| Default | 0.25 | 2.0 | 0.2 | 2,401 | **0.0135** (all), 0.0012 (Jeans) | 11.5 s | 202 MB | 87 MB |
| All estimators | 0.5 | 0.5 | 0.05 | 9,601 | 0.0008 (all) | 23.5 s | 808 MB | 346 MB |
| Jeans only | 0.5 | 2.0 | 0.4 | 1,201 | 0.0012 (Jeans), **0.0612** (all) | 3.5 s | 101 MB | 43 MB |

* The defaults in `src/dualgrav/simulation.py` are unchanged
* The memory figures are for reducing the cold and hot populations one at a time, as `scripts/late_convergence.py` does. Holding both at once needs more
* Wall times include the cost of tracing memory and depend on the machine. A second run took about a third as long, with the same memory

### What this does not show

* **No self-gravity.** This covers the fixed potential only. Self-gravity to 1.5 Gyr depends on [#59](https://github.com/Joe-Heffer/dualgrav/issues/59)
* **Fixed kick and heights.** Stronger kicks, colder stars or different heights wind more tightly and may need finer steps than those above
* **`v_max` was not varied.** Only `dt`, `dz` and the velocity step were tested

*Run with `scripts/late_convergence.py --workers 2` from base commit `9c1e035` (script uncommitted at run time), with no random numbers. A second run, at commit `63d6acd`, gave the same changes and orders.*
