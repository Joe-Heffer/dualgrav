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
| `Dualgrav.SharedFit.minimises_iff`, with `share_nonneg` and `sum_share` (`Dualgrav/SharedFit.lean`) | The shared-potential fit [is a weighted average](../docs/methods/claims.md#the-shared-potential-fit) of the single-population answers | Finite sets of populations and velocities at one position and time, a squared loss with weights that are not negative, and at least one population that fixes the acceleration |
| `Dualgrav.SharedFit.sharedLoss_eq_of_strength_eq_zero` and `share_eq_zero` | What happens [where $\partial f_k/\partial v$ is zero](../docs/methods/claims.md#the-shared-potential-fit) | As above, but no population, or not this one, fixes the acceleration |
| `Dualgrav.SharedFit.beats_all_only_if_opposite_signs` | The shared fit [beats every population only if two errors have opposite signs](../docs/methods/claims.md#the-shared-potential-fit) | As for `minimises_iff`, and the shared error is strictly smaller in absolute value than that of every population that fixes the acceleration |
| `Dualgrav.RigidMotion.rigid_isSolution` and `uniform_kick` (`Dualgrav/RigidMotion.lean`) | A uniformly kicked disc [moves as a rigid body](../docs/methods/rigid-motion.md#the-disc-moves-as-a-rigid-body) | One dimension, differentiable populations that are steady in their own gravity and a uniform halo, and a centre that oscillates at the halo frequency. Does not show that the solution is the only one |
| `Dualgrav.RigidMotion.rigid_isSolution_iff` | [When rigid motion is a solution](../docs/methods/rigid-motion.md#if-the-halo-is-not-uniform), for any halo | As above, with any halo pull and any motion of the centre that can be differentiated twice |
| `Dualgrav.RigidMotion.leastSquares_error` | The least-squares error [is the same for every population](../docs/methods/rigid-motion.md#least-squares) | A steady disc that is displaced, in a uniform halo. The population is even in velocity, the weight depends only on $f$, the population fixes the acceleration, and one integral is finite |
| `Dualgrav.RigidMotion.jeansCentral_error`, `jeansRaw_error` and `jeansRaw_differs_iff` | The [Jeans errors](../docs/methods/rigid-motion.md#jeans), and when two populations differ | A steady disc that is displaced, in a uniform halo. The populations are even in velocity and meet the conditions in `Moments`, and there are stars at that height |

## What this does not show

A proof that compiles shows that the stated theorem follows from the stated assumptions. A person still has to check that the statement matches the written claim.
