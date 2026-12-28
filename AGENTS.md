# Instructions for coding agents

## Scope

One combined main paper: calibrate the stellar-population gravity comparison in simulations and apply it to Gaia DR3 and DR4 data. Core work is Stages 0, 1, 2, 3 (Jeans) and 5, with real-data work running in parallel inside the development slice until choices and null tests are locked. Normalising flows (gated by Stage 1) and the Stage 4 joint fit are possible follow-ups. Prioritise main-paper work. See [Purpose](docs/project/question.md#purpose).

* Propose edits to `docs/project/question.md`, `docs/project/theory.md` and `docs/study/` rather than changing them unasked
* Track planned work in GitHub issues; never add a roadmap file

## Commands

```sh
uv run python scripts/check.py          # fast checks (< 1 min)
uv run python scripts/check.py --full   # full suite (run before pushing)
```

The pre-push hook runs the full test suite; allow a long timeout for `git push`.

## Repo conventions

* `archive/`: never modify
* `.claude/`: agent guard hooks; never bypass them
* `docs/methods/` and `docs/code/`: update in place in the same PR as code (no numbered decision records); update `docs/methods/claims.md` when claims or assumptions change
* `docs/literature/`: read before citing
* `docs/results/`: keep each fact in one place and link to it
* `mkdocs.yml`: add new docs pages to `nav`
* `tests/test_symbolic.py`: every check needs a failing false version
* `tests/test_properties.py`: derive each tolerance from rounding before the first run

## Units

* Heights in pc, times in Myr, densities in M⊙/pc² or M⊙/pc³
* Internal velocities in pc/Myr (`*_kms` for km/s; 1 km/s = 1.0227 pc/Myr)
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

* Never commit personal data, PDFs, survey data, generated results or `context/` (exception: `docs/images/` for real-star figures the site build cannot draw)
* Include a `Co-Authored-By` line naming the AI tool on AI-assisted commits (see `docs/code/ai-use.md`)
* Write in plain British English with short sentences, `*` for bullets, and no overclaiming (state what a result does not show)
