# Instructions for coding agents

## Research question

When stellar populations disagree about the Milky Way’s gravity, how much of the disagreement is caused by disequilibrium, and how much of the true error does it miss?

The purpose is to calibrate the comparison between populations in simulations and apply it to real Gaia DR3 and DR4 data in one combined main paper. Stages 0, 1, 2, 3 (Jeans) and 5 are the core, with real-data work proceeding in parallel inside the development slice until choices and null tests are locked. Normalising flows (gated by Stage 1) and the Stage 4 joint fit are possible follow-ups. Put work that the main paper needs first. See [Purpose](docs/project/question.md#purpose).

The research is defined by `docs/project/question.md`, `docs/project/theory.md` and the pages in `docs/study/`. Propose changes to them, and do not edit them without being asked. Planned work is in GitHub issues. Do not add a roadmap file.

## Commands

```sh
uv sync
uv run pre-commit install
uv run python scripts/check.py
uv run python scripts/check.py --full
uv run python scripts/toy_reference_table.py
uv run python scripts/self_gravity_table.py
uv run python scripts/convergence_table.py
uv run python scripts/self_gravity_convergence.py
uv run python scripts/late_convergence.py
uv run python scripts/self_gravity_late.py --stage sweep
uv run python scripts/forcing_table.py
uv run python scripts/forcing_search.py
uv run python scripts/realistic_breathing.py
uv run python scripts/banik_figures.py
uv run python scripts/make_mock.py
uv run python scripts/first_pass_jeans.py
uv run python scripts/tilt_table.py
uv run python scripts/full_height_table.py
uv run python scripts/flexible_fit_table.py
uv run python scripts/tracer_counts.py
uv run python scripts/velocity_test_table.py
uv run python scripts/diagnostic_checks.py
uv run python scripts/errors_table.py
uv run python scripts/purity_table.py
uv run python scripts/audit_counts.py
uv run python scripts/explain_figures.py
uv run python scripts/animation_data.py
uv run python scripts/self_gravity_figure.py
uv run python scripts/li_widrow_force_check.py
uv run python scripts/pulsar_detectability.py
uv run python scripts/h3_joint_test.py
uv run python scripts/stage1_training_design.py
uv run python scripts/stage1_held_out.py
uv run python scripts/update_references.py
uv run python scripts/verify_references.py
uv run --group docs mkdocs build --strict
```

`scripts/check.py` takes under a minute and runs the lint, format, type, layer and dependency checks, and the repository tests. `--full` adds every test, coverage and the site build. Run it before you push. The pre-push hook runs every test, which takes a few minutes, so allow a long timeout for `git push`.

## Checks on your work

* When a check fails, fix the cause. Do not add `noqa`, `type: ignore`, `skip` or `xfail`, lower the coverage floor or widen an ignore list to get past it
* The hooks in `.claude/` are described in `docs/code/contributing.md`. Do not work around them through the shell
* Each module in `src/dualgrav/` has a layer in `[tool.importlinter]` in `pyproject.toml`. Give a new module one

## Layout

* `src/dualgrav/units.py`: constants and conversions
* `src/dualgrav/potentials.py`: fixed disc and halo, in two forms
* `src/dualgrav/disturbances.py`: uniform, breathing and mixed kicks, and a continuing spiral-like force
* `src/dualgrav/dynamics.py`: leapfrog and backwards tracing
* `src/dualgrav/populations.py`: isothermal starting distributions
* `src/dualgrav/orbitphase.py`: populations set up by orbital energy and phase, for the breathing mode of Banik et al.
* `src/dualgrav/simulation.py`: combines the above into snapshots of f(z, v, t)
* `src/dualgrav/selfgravity.py`: disc that moves in its own gravity, and its snapshots
* `src/dualgrav/mock.py`: random star samples from the same model, and Gaia-like measurements of them
* `src/dualgrav/pulsars.py`: published pulsar timing constraints and shared-error detectability
* `src/dualgrav/kinematics.py`: vertical and radial velocities from Gaia measurements
* `src/dualgrav/sample.py`: cuts and chemical split for the red clump sample
* `src/dualgrav/counts.py`: smooth models of star counts against height, and weighted estimates
* `src/dualgrav/estimators.py`: steady-state acceleration estimates
* `src/dualgrav/jointtest.py`: joint uniqueness test and false-acceleration absorption diagnostics
* `src/dualgrav/velocitytest.py`: the velocity test on one population (model 8)
* `src/dualgrav/losses.py`: steady-state fits with other losses, including Deep Potential’s
* `src/dualgrav/fullheight.py`: estimates that use a wide range of heights at once
* `src/dualgrav/tilt.py`: size of the tilt term and of the difference in mean radius
* `src/dualgrav/systematics.py`: sizes of selection, smoothing and velocity error effects
* `src/dualgrav/metrics.py`: RMS errors in time windows
* `src/dualgrav/mixing.py`: orbital frequencies, phase winding and envelope decay
* `src/dualgrav/calibration.py`: Stage 1 calibration metrics, baseline selection and locked 1D run catalog
* `src/dualgrav/provenance.py`: run metadata
* `scripts/`: runs that write to `results/`, and `check.py`, which runs the checks
* `.claude/`: hooks that check a coding agent’s work
* `docs_hooks/`: draws the figures when the site is built
* `docs/literature/`: summaries of key papers, one per file, indexed in `README.md`. Read the summary before relying on a paper
* `archive/`: original scripts. Never change them
* `docs/methods/` and `docs/code/`: how the project works now, one page per topic. Edit a page in place when a choice changes, in the same pull request as the code. Do not add numbered decision records
* `docs/methods/claims.md`: each claim, its assumptions and what checks it. Update it when a claim or a check changes
* `tests/test_symbolic.py`: computer algebra checks of the theory. Each needs a false version that must fail
* `tests/test_properties.py`: exact rules tried on generated inputs. Set each tolerance from a rounding argument before the first run
* `lean/`: formal Lean 4 proofs of theoretical claims
* `docs/results/`: what has been found
* Each fact has one home in `docs/`. Link to it, and do not repeat it
* `mkdocs.yml`: the documentation site, built from `docs/`. Add new pages to its `nav`

## Units

* Heights are in pc, times in Myr, and densities in M⊙/pc² or M⊙/pc³
* Velocities are in pc/Myr inside the package. Names ending in `_kms` hold km/s
* Accelerations are in pc/Myr² inside the package. Report them in km/s/Myr
* 1 km/s = 1.0227 pc/Myr
* Error means the estimate minus the true acceleration

## Research rules

* Decision thresholds are fixed before runs. Never adjust one after seeing a result
* If a method or a cut changes after any data or result has been seen, say so on the page that describes it, with what had been seen
* Use only the development slice of real data until the analysis choices are fixed. The slice is Galactic longitude 60° to 120°, defined in `docs/methods/sample.md`. Do not download survey data outside it
* Keep training and held-out simulation runs separate
* Compare populations using the same estimator, and report the estimator with every result
* Do not report the correlation between the population difference and the cold population’s error as evidence. It is high by construction
* Every result records its parameters, random seed and git commit. Use `provenance.run_metadata`
* Many literature figures came from automated extraction. Check them against the papers before quoting them

## Code rules

* Every new physics function needs a test against a known answer or a limiting case
* If a test fails, find the cause. Do not loosen a tolerance or change a reference value to make it pass
* Prefer functions and small dataclasses to class hierarchies
* Do not add empty modules or placeholders for later work
* Runtime dependencies are `numpy`, `scipy`, `matplotlib` and `gaiadr3-zeropoint`. Ask before adding another
* Explain astronomy choices briefly in docstrings. The reader knows physics and may be new to Galactic dynamics

## Never commit

* Personal data, such as contact details, correspondence or notes about contacting people. Citations of published papers are fine
* PDFs, survey data, generated results or `context/`. The one exception is `docs/images/`, for figures of real stars that the site build cannot draw. See `docs/code/contributing.md`

## Commits

* A commit made with AI help names the tool in a `Co-Authored-By` line. See `docs/code/ai-use.md`

## Writing style

* Plain British English and short sentences
* `*` for bullets
* No overclaiming. State what a result does not show
