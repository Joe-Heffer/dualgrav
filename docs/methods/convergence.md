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
* **Self-gravity:** it is second order for the longer steps. The median order is 2.0 for steps of 4 to 1 Myr and of 2 to 0.5 Myr, and 1.9 for 1 to 0.25 Myr, where some cases fall to 1.6. For steps of 0.5 to 0.125 Myr it is 1.3, with a range of 0.4 to 1.8. The changes there are only about 0.0002, so another small error takes over. A follow-up diagnostic on the breathing kick to 300 Myr (`dz` = 2 pc, `n_v` = 2,401) shows that particle noise sampled by the height table is the cause: for `dt` of 0.5 to 0.125 Myr, the median order falls from 1.837 (range 1.775 to 1.866, median fine change 0.000052 km/s/Myr) at 5 pc and 400,000 particles to 1.681 (1.525 to 1.814, median fine change 0.000061) at 2.5 pc and 400,000 particles. Raising the count to 1,600,000 particles per population restores second order: median 1.988 (1.900 to 2.038, median fine change 0.000044) at 5 pc, and 1.970 (1.864 to 2.012, median fine change 0.000045) at 2.5 pc. For `dt` of 1 to 0.25 Myr, all four configurations stay between 1.912 and 2.021 (median 1.948 to 1.999)

### Proposed settings for 300 to 600 Myr

By the rules above, halve the velocity step to 0.2 pc/Myr (`n_v` = 2,401) and keep the other defaults.

* **Combined check against 2× finer settings:** compared with `dt` = 0.25 Myr, `dz` = 1 pc, `n_v` = 4,801, a 2.5 pc height table and 800,000 particles per population, the proposed settings pass the 0.002 km/s/Myr limit in every case (0 of 324 over the limit). The largest change is 0.000534 km/s/Myr over 0 to 300 Myr and 0.001020 km/s/Myr over 300 to 600 Myr (uniform 0.001020, breathing 0.000753, mixed 0.000795). The default settings also pass on the mixed kick (0.000387 over 0 to 300 Myr, 0.000953 over 300 to 600 Myr vs 2× finer; 0.000877 vs the proposed settings)
* **Particles at a 2.5 pc height table:** holding `dt` = 0.5 Myr, `dz` = 2 pc and `n_v` = 2,401 fixed with a height table twice as fine, 400,000 particles per population passes against 1,600,000 in every case (0 of 324 over the limit). The largest change is 0.000195 km/s/Myr over 0 to 300 Myr and 0.000770 over 300 to 600 Myr (uniform 0.000770, breathing 0.000684, mixed 0.000714). For 800,000 vs 1,600,000, the largest change is 0.000103 over 0 to 300 Myr and 0.000471 over 300 to 600 Myr (uniform 0.000465, breathing 0.000471, mixed 0.000414)
* **Run time and memory:** for one breathing kick from 0 to 600 Myr (`t_output` = 4 Myr) in a single process, the default settings take 70.1 s (32.7 s evolve, 37.4 s follow, 171.5 MB peak traced memory). The proposed settings take 95.9 s (31.1 s evolve, 64.8 s follow, 320.8 MB peak traced memory)

The defaults in `src/dualgrav/selfgravity.py` have not been changed. Do not quote self-gravity results after 300 Myr to better than about 0.003 km/s/Myr with them. That figure is the largest change seen from one setting. It is not an upper bound on the error.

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
* Particle counts above 1,600,000 per population were not run at the 2.5 pc height table, because 400,000 already passes well below the limit with equal-mass particles. The particle check also used `dt` = 0.5 Myr, `dz` = 2 pc and `n_v` = 2,401 rather than 2× finer values for those settings
* The leapfrog order diagnostic covered the breathing kick to 300 Myr only
* The heights and kick strength were those listed above. Later times, stronger kicks or colder populations wind up more tightly and may need finer settings. Self-gravity past 600 Myr is covered [below](#late-times-600-to-1500-myr-self-gravity)

*Initial table run at commit `2a261f4` with `scripts/convergence_table.py`. Follow-up checks for 300 to 600 Myr run with `scripts/self_gravity_convergence.py` from base commit `cadc42f` (script uncommitted at run time). Neither used random numbers.*

**What changed after the limit was set:** the second Jeans form was added to the package and so to the test, before any convergence result had been seen. The tests in `tests/test_convergence.py` repeat the fixed-potential check, the self-gravity default check up to 100 Myr for uniform and breathing kicks, and the proposed `n_v` = 2,401 self-gravity check up to 100 Myr for the mixed kick.

## Late times, 600 to 1,500 Myr (fixed potential)

The same protocol and [unchanged limit](#the-limit) of **0.002 km/s/Myr** were run to 1,500 Myr in the fixed potential, using windows of 0 to 100, 100 to 300, 300 to 600, 600 to 900, 900 to 1,200 and 1,200 to 1,500 Myr. Self-gravity convergence from 300 to 600 Myr is now verified above; self-gravity from 600 to 1,500 Myr is measured [below](#late-times-600-to-1500-myr-self-gravity).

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

* **No self-gravity.** This covers the fixed potential only. Self-gravity from 600 to 1,500 Myr is measured [below](#late-times-600-to-1500-myr-self-gravity)
* **Fixed kick and heights.** Stronger kicks, colder stars or different heights wind more tightly and may need finer steps than those above
* **`v_max` was not varied.** Only `dt`, `dz` and the velocity step were tested

*Run with `scripts/late_convergence.py --workers 2` from base commit `9c1e035` (script uncommitted at run time), with no random numbers. A second run, at commit `63d6acd`, gave the same changes and orders.*

## Late times, 600 to 1,500 Myr (self-gravity)

This section was written before any self-gravitating run past 600 Myr. The [limit](#the-limit), the cases and [the rules](#the-rules) are the same as above, with the mixed kick added. The time windows are those of the fixed potential.

**What is varied**, one setting at a time from the defaults:

| Setting | Levels, coarsest to finest |
|---|---|
| Time step (Myr) | 2, 1, **0.5**, 0.25, 0.125 |
| Height step (pc) | 8, 4, **2**, 1, 0.5, 0.25 |
| `n_v` | 601, **1,201**, 2,401, 4,801, 9,601, 19,201 |
| Height table spacing (pc) | 10, **5**, 2.5, 1.25 |
| Height table reach (pc) | **6,000**, 12,000 |
| Particles per population | 100,000, 200,000, **400,000**, 800,000, 1,600,000 |

Defaults are in bold. The largest `n_v` is a velocity step of 0.025 pc/Myr, as in the fixed potential.

* **Proposed settings:** the coarsest level of each setting that passes against the finest in every window. They are then checked together against a run twice as fine in everything but the table’s reach. If that check fails, the accuracy reached is stated
* **Two groups:** all estimators, and the two Jeans forms alone, because the fixed potential needed much finer velocities for least squares
* **Snapshots are 10 Myr apart,** against 4 Myr by default, to save time. Each window still holds at least 9

### Results of the sweep

**No proposal can be made from this sweep.** Largest change against the finest level from 600 to 1,500 Myr, in km/s/Myr:

| Setting | Default | Change at the default | Coarsest level that passes, all estimators | Jeans only |
|---|---|---|---|---|
| Time step | 0.5 Myr | **0.0021** | 0.25 Myr | 0.25 Myr |
| Height step | 2 pc | **0.0105** | None | None |
| `n_v` | 1,201 | **0.0420** | 9,601 | 2,401 |
| Table spacing | 5 pc | **0.0026** | 2.5 pc | 2.5 pc |
| Table reach | 6,000 pc | under 0.0001 | 6,000 pc | 6,000 pc |
| Particles | 400,000 | **0.0062** | None | None |

Bold values are over the limit. Even a height step of 0.5 pc changes by 0.0045 against 0.25 pc, and 800,000 particles by 0.0038 against 1,600,000.

*Run with `scripts/self_gravity_late.py --stage sweep` at commit `6a633e9`, with no random numbers.*

### Is it particle noise?

This check was added after seeing the sweep. The estimators divide a difference over the height step by that step, so a finer step follows small ripples more closely. If the ripples come from particle noise in the stored gravity, more particles should shrink the changes. The height step is therefore refined again with 400,000, 1,600,000 and 6,400,000 particles per population, and with 1,600,000 on a 1.25 pc table. It uses the breathing kick, which was the worst case, and `n_v` = 2,401. The limit is unchanged.

Largest change from 600 to 1,500 Myr when the height step goes from 1 or 0.5 to 0.25 pc, for all estimators, in km/s/Myr:

| Particles per population | Table spacing (pc) | From 1 pc | From 0.5 pc |
|---|---|---|---|
| 400,000 | 5 | **0.0043** | **0.0029** |
| 1,600,000 | 1.25 | **0.0052** | **0.0036** |
| 1,600,000 | 5 | **0.0025** | 0.00199 |
| 6,400,000 | 5 | 0.0019 | 0.00197 |

* **Noise explains much of it.** The changes fall with more particles, and rise on a finer table, which has fewer particles in each cell
* **It does not explain all of it.** Going from 1,600,000 to 6,400,000 particles barely changes the last column. The cause of the rest is not known
* **More particles help only up to a point.** At a height step of 1 pc, 1,600,000 particles pass against 6,400,000, with a change of 0.0018. At 0.5 pc they fail, with 0.0023

*Run with `scripts/self_gravity_late.py --stage noise` at commit `deca33d`, with no random numbers.*

### A candidate for 600 to 1,500 Myr

No rule set beforehand picks these settings, because the sweep had no passing height step. They were chosen after seeing the results above, and before being run together: `dt` = 0.25 Myr, `dz` = 1 pc, `n_v` = 9,601, a 2.5 pc table and 1,600,000 particles per population. They pass only if they agree with a run twice as fine in everything but the table’s reach, within the unchanged limit. If they fail, the largest change is reported as the accuracy reached, and no other candidate is tried here.

### Result for the candidate

**The candidate fails, narrowly. The accuracy reached is 0.0026 km/s/Myr, against a limit of 0.002.** Largest change against the run twice as fine, for all estimators, in km/s/Myr:

| Kick (5 km/s) | 0–600 Myr | 600–900 Myr | 900–1,200 Myr | 1,200–1,500 Myr |
|---|---|---|---|---|
| Uniform | 0.0003 | 0.0008 | 0.0009 | 0.0010 |
| Breathing | 0.0003 | 0.0008 | 0.0013 | **0.0026** |
| Mixed | 0.0002 | 0.0006 | 0.0009 | 0.0013 |

* **Only the breathing kick fails,** at 800 pc and from 1,200 to 1,500 Myr. That is 8 of the 324 cases after 600 Myr: both Jeans forms, on both sides, for the cold error and the cold–hot difference. Least squares passes everywhere
* **All three kicks pass up to 1,200 Myr.** This end point was noticed after the results, and was not a planned test
* **The miss is small beside the error itself.** The cold error is 0.055 km/s/Myr there, so the change is about 5% of it. The change in the cold–hot difference is about 4% of 0.050
* **No other candidate was tried,** as set out above. No settings for 600 to 1,500 Myr are proposed as meeting the limit
* **Cost.** One breathing kick took 23 minutes in one process: 10 minutes for the shared gravity and 13 to follow the populations. Peak memory was 1.5 GB. The computer was also running other jobs, so the time is an upper estimate

These runs cover one kick strength, the 12 and 25 km/s populations and the two heights. They do not cover a continuing force, or kicks above 5 km/s.

*Run with the functions of `scripts/self_gravity_late.py --stage proposed` at commit `f978a33`, with no random numbers. Each kick was run on its own and saved, and the results were then compared by the same code.*

*A second run, of the unmodified script with all three kicks together at commit `db78e1e`, gave the same largest changes: 0.0003 km/s/Myr up to 600 Myr and 0.0026 after it, over the limit in 8 of 324 cases.*

### When mixing starts

The limit above does not say when mixing starts, so this needs its own measure. It was also fixed before the self-gravitating runs. What had been seen was a test with frozen gravity, where the answer is known.

* **Winding age.** Stars are sorted by the energy and orbital phase that they would have in the steady disc. In a fixed potential the phase of the disturbance at each energy turns at the orbital frequency $\Omega$, so the slope of phase against $\Omega$ is the time since the kick. `winding_age` in `src/dualgrav/mixing.py` measures this slope over the central 68% of each population, ranked by energy
* **Start of mixing.** A straight line is fitted to the age from 300 to 1,500 Myr. The start is where the line crosses zero. An age counts if the phases lie within 0.5 radians (RMS) of a straight line. If the age grows at under 0.1 Myr per Myr, the disc is not winding and has no start
* **With and without self-gravity.** The second case uses the same disc and kick, with the gravity frozen at its steady state. This changes one thing only. The fixed potential of the [toy model](toy-models.md) has a different disc
* **Rule.** Two populations start at different times if their starts differ by over 10 Myr, and by more than either start moves with settings twice as fine
* **Settings.** Those [proposed for 300 to 600 Myr](#proposed-settings-for-300-to-600-myr), against a run twice as fine. The plan was to use settings from the sweep, but it gave none. This was changed before any winding age had been measured with self-gravity
* **Same energies.** Each age is also measured for one population at the energies of the other. Both start as functions of the same energy, so they [share contours](uniqueness.md#when-contours-are-shared), and theory says that they should then wind almost together
* **Test with frozen gravity.** Up to 1,500 Myr with the default time step, the age is within 0.5 Myr of the true time for each population at its own energies, and within 2.5 Myr at the energies of the other
