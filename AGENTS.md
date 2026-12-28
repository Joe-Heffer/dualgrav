# Instructions for coding agents

## Research question

When stellar populations disagree about the Milky Way’s gravity, how much of the disagreement is caused by disequilibrium, and how much of the true error does it miss?

The goal is one combined main paper: calibrate the comparison in simulations and apply it to Gaia DR3 and DR4 data. Core work is Stages 0, 1, 2, 3 (Jeans) and 5, with real-data work running in parallel inside the development slice until choices and null tests are locked. Normalising flows (gated by Stage 1) and the Stage 4 joint fit are possible follow-ups. Prioritise main-paper work. See [Purpose](docs/project/question.md#purpose).

`docs/project/question.md`, `docs/project/theory.md` and `docs/study/` define the research. Propose edits rather than changing them unasked. Track planned work in GitHub issues; never add a roadmap file.

## Commands

```sh
uv sync
uv run pre-commit install
uv run python scripts/check.py          # fast checks (< 1 min): lint, format, types, layers, deps, repo tests
uv run python scripts/check.py --full   # full suite: all tests, coverage, site build (run before pushing)
uv run --group docs mkdocs build --strict
```

Experiment scripts live in `scripts/` (run with `uv run python scripts/<name>.py`) and write to `results/`. Reference scripts are `scripts/update_references.py` and `scripts/verify_references.py`. The pre-push hook runs the full test suite, so allow a long timeout for `git push`.

## Layout

### Package (`src/dualgrav/`)

* **Physics & simulation**: `src/dualgrav/units.py` (constants/conversions), `src/dualgrav/potentials.py` (fixed disc and halo), `src/dualgrav/disturbances.py` (kicks and spiral-like forcing), `src/dualgrav/dynamics.py` (leapfrog and backwards tracing), `src/dualgrav/populations.py` (isothermal ICs), `src/dualgrav/orbitphase.py` (energy/phase ICs for Banik et al. breathing mode), `src/dualgrav/simulation.py` (snapshots of f(z, v, t)), `src/dualgrav/selfgravity.py` (self-gravitating disc snapshots), `src/dualgrav/mixing.py` (orbital frequencies, phase winding, envelope decay)
* **Mock & Gaia data**: `src/dualgrav/mock.py` (random star samples and Gaia-like errors), `src/dualgrav/kinematics.py` (vertical/radial velocities from Gaia), `src/dualgrav/sample.py` (red clump cuts and chemical split), `src/dualgrav/counts.py` (smooth vertical count models and weighted estimates), `src/dualgrav/pulsars.py` (pulsar timing constraints and shared-error detectability)
* **Estimators & diagnostics**: `src/dualgrav/estimators.py` (steady-state acceleration), `src/dualgrav/jointtest.py` (joint uniqueness and false-acceleration absorption), `src/dualgrav/velocitytest.py` (single-population velocity test, model 8), `src/dualgrav/losses.py` (alternative steady-state losses, including Deep Potential), `src/dualgrav/fullheight.py` (wide-height estimates), `src/dualgrav/tilt.py` (tilt term and mean-radius difference), `src/dualgrav/systematics.py` (selection, smoothing and velocity-error effects)
* **Evaluation & metadata**: `src/dualgrav/metrics.py` (windowed RMS errors), `src/dualgrav/calibration.py` (Stage 1 calibration metrics, baseline selection, locked 1D catalog), `src/dualgrav/provenance.py` (run metadata)

### Repository

* `scripts/`: experiment runners (output to `results/`) and `scripts/check.py`
* `.claude/`: agent guard hooks (see `docs/code/contributing.md`); never bypass them
* `archive/`: original scripts; never modify
* `docs/methods/` and `docs/code/`: current design, one page per topic; update in place in the same PR as code (no numbered decision records)
* `docs/methods/claims.md`: claims, assumptions and checks; update when any changes
* `docs/literature/`: paper summaries indexed in `README.md`; read before citing
* `docs/results/`: findings; keep each fact in one place and link to it
* `docs_hooks/` and `mkdocs.yml`: site figures and navigation (add new pages to `nav`)
* `tests/test_symbolic.py`: computer-algebra checks (each needs a failing false version)
* `tests/test_properties.py`: property tests (derive each tolerance from rounding before the first run)
* `lean/`: formal Lean 4 proofs

## Units

* Heights in pc, times in Myr, densities in M⊙/pc² or M⊙/pc³
* Internal velocities in pc/Myr (`*_kms` for km/s); 1 km/s = 1.0227 pc/Myr
* Internal accelerations in pc/Myr²; report in km/s/Myr
* Error = estimate minus true acceleration

## Rules

### Research

* Fix decision thresholds before runs; never adjust them after seeing results
* If a method or cut changes after seeing any data or result, record what was seen on its docs page
* Restrict real-data work to the development slice (Galactic longitude 60°–120°, see `docs/methods/sample.md`) until choices are locked; do not download survey data outside it
* Keep training and held-out simulation runs separate
* Compare populations with the same estimator and always report which estimator was used
* Never report the correlation between population difference and cold-population error as evidence (it is high by construction)
* Record parameters, random seed and git commit on every result via `provenance.run_metadata`
* Verify automated literature extractions against the original papers before quoting them

### Code & checks

* Fix failing checks at the root; never add `noqa`, `type: ignore`, `skip`, `xfail`, lower coverage, loosen tolerances or widen ignore lists
* Assign every new `src/dualgrav/` module a layer in `[tool.importlinter]` in `pyproject.toml`
* Test every new physics function against a known answer or limiting case
* Prefer functions and small dataclasses over class hierarchies; do not add empty modules or placeholders
* Runtime dependencies are fixed to `numpy`, `scipy`, `matplotlib` and `gaiadr3-zeropoint`; ask before adding another
* Explain astronomy choices briefly in docstrings (assume physics background, not Galactic dynamics)

### Git, privacy & style

* Never commit personal data, PDFs, survey data, generated results or `context/` (exception: `docs/images/` for real-star figures the site build cannot draw; see `docs/code/contributing.md`)
* Include a `Co-Authored-By` line naming the AI tool on AI-assisted commits (see `docs/code/ai-use.md`)
* Write in plain British English with short sentences, `*` for bullets, and no overclaiming (state what a result does not show)
