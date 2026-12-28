# Formal verification choice

This page records why `dualgrav` keeps Lean 4 with Mathlib for formal proofs, alongside SymPy and Hypothesis checks. It resolves [issue #138](https://github.com/Joe-Heffer/dualgrav/issues/138).

## Criteria

The project compares options against six criteria, ordered by relevance to the main paper (theory, simulation calibration and real Gaia analysis):

* **Mathematical coverage.** Real analysis, measure theory, Bochner integration, differentiation under the integral sign and linear algebra for the one-dimensional Boltzmann, Jeans and rigid-motion derivations.
* **Proof ergonomics and automation.** Effort to write, update and read proofs.
* **Trust and auditability.** Small trusted kernel, independent replay, axiom auditing and how easily a reviewer can compare a formal statement with the written claim in [claims and checks](claims.md).
* **CI and reproducibility.** Build times, caching, pinned versions and maintenance effort.
* **Ecosystem and AI tooling.** Library stability, community support and effectiveness with AI-assisted formalisation.
* **Migration cost.** Effort to port the six existing modules under `lean/Dualgrav/` (`BreathingMoments`, `ErrorFormulae`, `RigidMotion`, `SharedFit`, `Uniqueness` and `WeightedAverage`).

## Options compared

| Criterion | Lean 4 + Mathlib (current) | Isabelle/HOL | Rocq (Coq) | SymPy and Hypothesis only |
|---|---|---|---|---|
| Mathematical coverage | Strong and unified: Lebesgue/Bochner integration, `HasDerivAt`, parametric integrals, MVT and finite sums in one library | Strong real analysis and Bochner integration via HOL-Analysis and the AFP | Capable via MathComp/Coquelicot, but real analysis and measure theory are more fragmented | Covers algebraic identities and sampled numerical rules; cannot prove universal statements about arbitrary densities or measures |
| Proof ergonomics and automation | Good tactic automation (`simp`, `ring`, `linarith`, `positivity`, `fun_prop`) and readable `calc` blocks; tactic scripts still need care when reviewing | Strong automation (Sledgehammer) and readable structured Isar proofs | Flexible tactic language, steeper learning curve for analysis proofs | Fast to write and read, with no proof-assistant overhead |
| Trust and auditability | Small kernel, `leanchecker` replay and `axiom-audit` in CI (allowing only `propext`, `Classical.choice` and `Quot.sound`). Still relies on humans to check statements | Small LCF kernel and readable Isar statements; AFP/HOL-Analysis dependencies require pinning | Small kernel and mature extraction and checking story | Relies on SymPy simplifications and Hypothesis sampling; not a formal proof |
| CI and reproducibility | Pinned via `lean-toolchain`, `lakefile.toml` and `lake-manifest.json`. Mathlib cache keeps CI runs around two to three minutes | Reproducible via pinned Isabelle releases and session heaps; heavier CI setup | Reproducible via opam/Nix lockfiles; moderate CI setup | Already runs in under a minute as part of `scripts/check.py` |
| Ecosystem and AI tooling | Active analysis ecosystem and strong AI-assisted formalisation support | Mature community and tooling; weaker out-of-the-box AI formalisation support than Lean 4 | Mature community, focused mainly on programming languages and discrete maths | Widely known and easy to maintain in Python |
| Migration cost | None | High: rewrite six modules (3,477 lines, including `RigidMotion.lean`) | High: rewrite six modules with less unified analysis libraries | Low to drop, but loses machine-checked proofs already written |

## Decision

Keep **Lean 4 + Mathlib** for core one-dimensional theoretical claims, together with **SymPy** (`tests/test_symbolic.py`) for quick algebraic and arithmetic checks and **Hypothesis** (`tests/test_properties.py`) for numerical code properties.

Reasons:

* The six existing Lean modules already compile with `warningAsError = true`, pass `leanchecker` and pass `axiom-audit` in CI using only `propext`, `Classical.choice` and `Quot.sound`.
* Mathlib covers the exact analysis machinery needed here (for example `integral_mul_deriv_eq_deriv_mul_of_integrable`, `HasDerivAt` under the integral and `measurePreserving_sub_right`) in a single pinned dependency.
* The main remaining verification gap is human review of formal statements against written claims (see [#96](https://github.com/Joe-Heffer/dualgrav/issues/96) and [#139](https://github.com/Joe-Heffer/dualgrav/issues/139)). Switching proof assistants would not close that gap.
* Migrating existing proofs would spend time that the project reserves for simulation calibration and real Gaia data analysis (see [Purpose](../project/question.md#purpose)).

Reconsider this choice only if a future claim needs analysis or PDE machinery that becomes impractical in Mathlib, or if Lean/Mathlib upgrades impose sustained maintenance costs that outweigh the value of formal proofs.

## What this does not show

* This decision does not make existing Lean proofs independently reviewed. Statements still require human checking against [claims and checks](claims.md) and the method pages.
* Formal proofs in Lean do not check that one-dimensional model assumptions hold in the Milky Way.
* This comparison was drafted with AI assistance and reflects project priorities at the time of writing, not a general ranking of proof assistants.
