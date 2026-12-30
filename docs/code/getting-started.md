# Getting started

Install [uv](https://docs.astral.sh/uv/) and a C compiler. The slowest loops are in `src/dualgrav/_kernels.c`, which `uv sync` compiles. On Linux, GCC builds it with OpenMP. The kernels and the scripts’ process pools use the processors that the process may use, so they follow CPU pinning, as in a batch system, and the CPU limit of a container. Set `OMP_NUM_THREADS` to choose the number of kernel threads. Worker processes use one thread each. Memory is not checked, so give `--workers` a smaller number where it is short. Other systems build it without OpenMP.

Then run:

```sh
git clone https://github.com/Joe-Heffer/dualgrav.git
cd dualgrav
uv sync
```

Every script writes to `results/` unless given `--output-dir`. Each also writes a `.json` file with its parameters, random seed, git commit and package versions. [Reproducing the results](reproducing.md) runs them all with one command.

## Toy model with a fixed potential

```sh
uv run python scripts/toy_reference_table.py
```

This takes a few seconds. It writes:

* `toy_reference.csv`: RMS errors by kick, height, time window, estimator and population
* `toy_reference.png`: error against time for both populations

## Self-gravity

To run the model where the disc moves in its own gravity:

```sh
uv run python scripts/self_gravity_table.py
```

This takes about a minute and writes two files to `results/`:

* `self_gravity.csv`: RMS errors on each side of the plane and averaged, by kick, estimator and time window. The rows with no kick show the numerical error
* `self_gravity.json`: parameters, random seed, git commit and package versions

## Numerical convergence

```sh
uv run python scripts/convergence_table.py
```

This takes about 12 minutes on four cores. It repeats both models with coarser and finer settings, and writes:

* `convergence.csv`: the change in every error, by setting, kick, estimator, height and time window
* `convergence_summary.csv`: the largest change for each setting, and whether it is below the [limit](../methods/convergence.md)
* `convergence_order.csv`: how fast the error falls as the time step is halved
* `convergence.json`: parameters, random seed, git commit and package versions

To check self-gravity convergence between 300 and 600 Myr (including the mixed kick, particle counts at a 2.5 pc height table, leapfrog order diagnostics, and single-process timing):

```sh
uv run python scripts/self_gravity_convergence.py
```

Pass `--stage proposed`, `particles`, `order` or `timing` to run one check at a time. It writes `self_gravity_convergence_proposed.csv`, `self_gravity_convergence_particles.csv`, `self_gravity_convergence_order.csv`, `self_gravity_convergence_timing.csv` and `self_gravity_convergence.json` to `results/`.

To extend the fixed-potential check to 1.5 Gyr and measure phase mixing:

```sh
uv run python scripts/late_convergence.py
```

This takes about 4 minutes on two cores. It writes `late_convergence.csv`, `late_convergence_summary.csv`, `late_convergence_order.csv`, `late_errors.csv`, `late_mixing.csv` and `late_convergence.json` to `results/`.

To do the same with self-gravity, run four stages in this order:

```sh
uv run python scripts/self_gravity_late.py --stage sweep
uv run python scripts/self_gravity_late.py --stage noise
uv run python scripts/self_gravity_late.py --stage proposed
uv run python scripts/self_gravity_late.py --stage mixing
```

The files start with `self_gravity_late_`. Each stage also writes a JSON file with its parameters and commit.

## Continuing force

```sh
uv run python scripts/forcing_table.py --check
uv run python scripts/forcing_search.py
```

The first command takes about 16 minutes on four cores, or a few minutes without `--check`, which repeats every case with finer settings. The [method](../methods/toy-models.md#continuing-force) lists the choices. It writes:

* `forcing.csv`: errors by model, period, phase, estimator, height and time window
* `forcing_early_table.csv`: the planned comparison with the early table
* `forcing.json`: parameters, git commit and package versions

The second command takes under a minute. It writes `forcing_search.csv` and `forcing_search.json`, the search for the cause of the mismatch.

## Weak breathing

```sh
uv run python scripts/realistic_breathing.py
```

This takes about a minute and a half on two cores. It writes these files, whose names start with `realistic_breathing`:

* `_early_table.csv`: population differences beside the [early table](../results/toy-models.md#weak-breathing-and-close-populations)
* `_gradients.csv`: the smallest and largest breathing gradients beside the early ones
* `_differences.csv` and `_errors.csv`: every difference, error and gradient, with and without a kick
* `.json`: parameters, git commit and package versions

## Banik et al. (2017)

```sh
uv run python scripts/banik_figures.py
```

This takes about two minutes on two cores. It repeats the [paper’s simulation](../results/toy-models.md#repeating-banik-et-al). It writes these files, whose names start with `banik`:

* `_forces.csv` and `_swings.csv`: this model beside the values in Figures 9, 11 and 3
* `_fits.csv`: every fit, with its error and parameters
* `_finer.csv`: how far each value moves with finer settings
* `.json`: parameters, the fitted strength, git commit and package versions

## The velocity test

```sh
uv run python scripts/velocity_test_table.py
```

This takes about a minute on four cores. The [method](../methods/velocity-test.md) lists the choices. It writes these files, whose names start with `velocity_test`:

* `_steady.csv`: the signal with no kick, and standard errors for three star numbers
* `_mock.csv`: standard errors beside the scatter of random samples
* `_score.csv`: how well each predictor recovers the error
* `.json`: parameters, random seed, git commit and package versions

## Other fits

```sh
uv run python scripts/diagnostic_checks.py
```

This takes under a minute on four cores. It writes these files, whose names start with `diagnostic_checks`:

* `_early.csv`: the package’s values beside the [early figures](../results/estimator-checks.md#the-early-figures)
* `_free_density_spacing.csv`: the conditional fit with other times between snapshots
* `_correlations.csv`: the correlation of the population difference with the cold error, beside the value for unrelated errors
* `_loss_weights.csv` and `_gaussian_weights.csv`: joint fits with Deep Potential’s loss
* `.json`: parameters, git commit and package versions

## Mock star samples

```sh
uv run python scripts/make_mock.py
```

This takes about a minute. It draws a million stars for each population, in a steady state and 200 Myr after a uniform or breathing kick. It writes:

* `mock.npz`: height in pc and vertical velocity in km/s of every star
* `mock.csv`: both Jeans estimates from the stars, with standard errors, next to the noise-free and true values

## Sample of real stars


```sh
uv run python scripts/fetch_development_slice.py
uv run python scripts/select_first_pass_sample.py
```

The first command can take hours, as the red clump server is slow. If it fails, run it again. It keeps each part that has arrived and asks only for the rest.

The first script streams up to about 2.5 GB and keeps about 260 MB in `data/`. It took about ten minutes. It fetches no velocities unless asked. Each file in `data/` has a `.request.json` beside it. A later run reuses the file if the request is unchanged, and stops if it has changed. Files saved before this have none, and are reused with a warning. The second writes `first_pass_counts.csv` and `first_pass_counts.json` to `results/`, and the selected stars to `data/`. The choices and counts are in the [sample page](../methods/sample.md).

To estimate the acceleration from these stars:

```sh
uv run python scripts/fetch_development_slice.py --velocities
uv run python scripts/first_pass_jeans.py --real
```

The first command fetches the velocities. The second writes `first_pass_jeans.csv` and `first_pass_jeans.json` to `results/`. The [first pass page](../results/first-pass.md) explains the result.

To see the size of tilt and of the difference in mean radius, which these estimates leave out:

```sh
uv run python scripts/tilt_table.py
```

This takes a few seconds and writes `tilt.csv` and `tilt.json`. The [method](../methods/first-pass-jeans.md#effects-left-out) lists the choices.

To look for lost stars, after all of the commands above:

```sh
uv run python scripts/fetch_development_slice.py --parent
uv run python scripts/audit_counts.py
```

The first command fetches giants near the red clump, whatever their quality, and can take ten minutes or more. The second takes a few seconds and writes tables and a figure whose names start with `count_audit`. The [count audit](../results/count-audit.md) explains them. The site uses the copies of the figure and its record in `docs/images/`.

To model the stars lost to missing spectra and to dust, after all of the commands above:

```sh
uv run python scripts/fetch_development_slice.py --dust
uv run python scripts/selection_model.py
```

The first command reads the parts of two dust maps that touch the slice. It took about an hour and a quarter, because the server limits the number of requests. The second takes about a minute and writes `selection_model_marks.csv`, `_pulls.csv`, `_left.csv`, `_limit.csv`, `_limited_left.csv` and `selection_model.json`. The [selection model](../results/selection-model.md) page explains them.

To check the same code on mock stars, which needs no data and takes about a minute and a half:

```sh
uv run python scripts/first_pass_jeans.py
```

This writes `first_pass_mock.csv` and `first_pass_mock.json`.

Download only the [development slice](../methods/sample.md#the-development-slice) until the analysis choices are fixed.

## Errors and selection

```sh
uv run python scripts/errors_table.py
```

This needs no data and takes about ten seconds on four cores. It writes `errors_baseline.csv`, the total error for each dispersion, and `errors_ports.csv`, the package’s values beside early figures. The [method](../methods/errors-and-selection.md) lists the choices.

For real stars, after the first three commands under [Sample of real stars](#sample-of-real-stars):

```sh
uv run python scripts/fetch_development_slice.py --dr4
uv run python scripts/fetch_development_slice.py --apogee
uv run python scripts/errors_table.py --real
uv run python scripts/purity_table.py
```

The DR4 download can take half an hour. The other commands take under a minute each. They write these files to `results/`:

* `errors_dr3.csv` and `errors_dr4.csv`: velocity errors and the false differences that they cause
* `errors_dr4_counts.csv` and `errors_dr4_magnitudes.csv`: star counts in DR4
* `errors_populations.csv`: counts and dispersions of each population
* `purity_leakage.csv`: stars that APOGEE puts in another population
* `purity_heights.csv` and `purity_tiers.csv`: ages and star types, and Tier 1 against Tier 2

## Null Test 2

```sh
uv run python scripts/null_test_2.py
```

This needs no data and takes about 45 minutes on four cores. It adds selection and measurement effects to a steady mock, one at a time and then together. The [method](../methods/null-test-2.md) lists the choices, and the [results](../results/null-test-2.md) are on their own page. The thresholds are not locked, so the output is provisional. It writes:

* `null_test_2.csv`: the false difference between populations, by effect and height
* `null_test_2_allowance.csv`: the allowance for bias in each height window

With the development slice in `data/`, the mock can use measured inputs:

```sh
uv run python scripts/slice_inputs.py
uv run python scripts/null_test_2.py --measured-radii data
```

The first writes `slice_mix.csv`, the change in the mix of low-α stars with distance, and `slice_checks.csv`, two checks on the first pass. The second weights the mock to the measured distribution of radius. The [method](../methods/null-test-2.md#measured-inputs-from-the-slice) explains both.
* `.json` files beside them: parameters, random seed, git commit and package versions

## Full-height fit

```sh
uv run python scripts/full_height_table.py
```

This needs no data and takes about eight minutes on three cores. It tests [estimates that use all heights at once](../methods/full-height-fit.md), and writes these files, whose names start with `full_height`:

* `_steady.csv`: bias and expected errors in a steady state, without noise
* `_mock.csv`: bias and scatter in random mocks
* `_signal.csv`: the population difference after a kick
* `_counts.csv`: stars expected outside the development slice
* `_marks.csv`: the pass marks

## Flexible full-height fit

```sh
uv run python scripts/flexible_fit_table.py
uv run python scripts/tracer_counts.py
```

The first needs no data and can take over an hour. It tests [estimates that allow several dispersions](../methods/flexible-fit.md), and writes `flexible_fit_steady.csv`, `_signal.csv`, `_mock.csv` and `_marks.csv`, as above. The second counts stars of other types in Gaia DR4, in the development slice only. It needs the first-pass sample for the high-α shares, and writes `tracer_counts.csv` and `tracer_summary.csv`.

## Pulsar detectability and Li and Widrow (2021)

```sh
uv run python scripts/pulsar_detectability.py
uv run python scripts/li_widrow_force_check.py
```

Both finish in a few seconds and need no survey data. The first writes `pulsar_detectability/pulsar_detectability.json` and reports the smallest shared error detectable from published pulsar timing constraints (see [Pulsar detectability](../methods/pulsar-detectability.md)). The second writes `li_widrow_force_check/li_widrow_force_check.json` and reproduces the published force curves in Tables 2 and 3 of Li and Widrow (2021).

## H3 joint uniqueness test

```sh
uv run python scripts/h3_joint_test.py
```

Pass `--quick` for a faster fixed-potential-only run. Writes `h3_joint_test/h3_joint_test.json` and measures how much of a false acceleration each candidate H3 disturbance class absorbs (see [H3 disturbance classes](../methods/h3-disturbance-class.md)).

## Stage 1 training-only design

```sh
uv run python scripts/stage1_training_design.py --settings held_out
```

Runs only the `train` split of `dualgrav.calibration.build_stage1_1d_design`. Held-out runs remain [locked](../methods/stage1-design.md#what-is-settled-and-what-is-left). `--settings held_out` uses the settings of the held-out runs, which take their correction factors from this output. `--settings coarse` is faster, and is for exploring. Writes `stage1_training_design/stage1_training_<settings>_settings.json` (see [Stage 1 design](../methods/stage1-design.md)).

```sh
uv run python scripts/stage1_settings_comparison.py
```

Compares the coarse and held-out outputs of the training script, so run it with both settings first. It runs no simulation. Writes `stage1_settings_comparison/stage1_settings_comparison.json`. The run at the held-out settings takes up to an hour on 4 cores and needs about 12 GB of memory.

```sh
uv run python scripts/dark_matter_error.py
```

Turns the missed errors of the training runs into errors in [local dark matter density](../methods/dark-matter-error.md). It needs the output at the held-out settings first, and runs no simulation. Writes `dark_matter_error/dark_matter_error_train.json`. For the held-out runs, once released, add `--input results/stage1_held_out/stage1_held_out.json`.

## Stage 2 cause-budget mocks

```sh
uv run python scripts/stage2_cause_budget_mock.py
```

Tests the [Stage 2 cause-budget method](../methods/cause-budget.md) on mocks where the size of each cause is known. It takes about six minutes, most of it on the coverage test with wrong central values, and needs no survey data. Writes `stage2_cause_budget_mock/stage2_cause_budget_mock.json`.

## Stage 1 held-out runs

```sh
uv run python scripts/stage1_held_out.py
```

Refuses to start unless the tag `v0.2.0` is in the history of `HEAD`, `src/`, `scripts/`, `docs/study/` and `uv.lock` are unchanged since it, and the working tree is clean. Run it once. Writes `stage1_held_out/stage1_held_out.json`.

## Diagrams for this site

```sh
uv run python scripts/explain_figures.py
```

This draws the diagrams of the method. If the [selected stars](#sample-of-real-stars) are in `data/`, it also draws `first_pass_abundance.png` and `first_pass_heights.png`, which show the real stars. The site build has no survey data, so it uses the copies in `docs/images/`. If the sample changes, replace those copies and `first_pass_stars.json`. The other diagrams read no survey data. The site build runs it, together with the fixed potential script, so most of the pictures here stay up to date with the code.

## Checks

```sh
uv run pre-commit install
uv run python scripts/check.py
uv run python scripts/check.py --full
```

The second command takes under a minute. The third runs every test, measures coverage and builds this site. The [list of checks](contributing.md#automated-checks) says what each one does.

## Preview this site

```sh
uv run --group docs mkdocs serve
```

Then open <http://127.0.0.1:8000/dualgrav/>.
