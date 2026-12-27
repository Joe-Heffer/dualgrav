# Lean proofs

This directory holds formal Lean 4 proofs of theoretical claims used by `dualgrav`. It is kept separate from the Python package.

Lean and Mathlib versions are pinned in `lean-toolchain`, `lakefile.toml` and `lake-manifest.json`.

## Building

Install [elan](https://github.com/leanprover/elan), then run:

```sh
cd lean
lake exe cache get
lake build
```

Warnings are treated as errors (`warningAsError = true`). CI also runs `axiom-audit` via `leanprover/lean-action`, which fails the build on `sorry` (`sorryAx`), `native_decide`, or any axiom beyond `propext`, `Classical.choice` and `Quot.sound`.

## Theorems

| Theorem | Written claim | Assumptions |
|---|---|---|
| `Dualgrav.WeightedAverage.beats_both_only_if_opposite_signs` (`Dualgrav/WeightedAverage.lean`) | The shared-potential fit [beats both populations only if their errors have opposite signs](../docs/methods/claims.md#study-design) | $e_1, e_2, w \in \mathbb{R}$, with $0 < w < 1$, and the weighted average $w e_1 + (1 - w) e_2$ is strictly smaller in absolute value than both $e_1$ and $e_2$. Does not itself prove that the shared-potential fit is a weighted average |

## What this does not show

A proof that compiles shows that the stated theorem follows from the stated assumptions. A person still has to check that the statement matches the written claim.
