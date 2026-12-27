# 0001: Repository structure

**Status:** accepted, 27 December 2026

## Context

The project grows in layers inside one repository. It started as separate scripts that repeated the same model. Later work needs to vary the potential, the dispersion and the height, and must depend only on tested code.

## Decision

* Keep one installable package in `src/dualgrav/`, with a module for each part of the model
* Use `uv`, `ruff` and `pytest`, with `numpy` and `matplotlib` as the only runtime dependencies
* Put the shared “kick and follow” step in `simulation.py`, because scripts and tests both need it
* Put run metadata in `provenance.py`, because every result must record how it was made
* Keep agent instructions in `AGENTS.md`. `CLAUDE.md` only imports that file
* Plan work in GitHub issues, with no roadmap file
* Keep original scripts unmodified in `archive/`
* Keep PDFs, survey data, generated results and personal data out of git

## Consequences

Layers can be added as new modules. Results must be regenerated from the commit that they record.
