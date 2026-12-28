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

Warnings are treated as errors (`warningAsError = true`), and `lakefile.toml` sets `globs = ["Dualgrav", "Dualgrav.+"]` so `lake build` compiles every module under `lean/Dualgrav/` even if it is not yet imported in `lean/Dualgrav.lean`. CI also runs `leanchecker` (replaying compiled `.olean` files through Lean’s kernel, with `LEAN_NUM_THREADS=1`) and `axiom-audit` via `leanprover/lean-action`, which fails the build on `sorry` (`sorryAx`), `native_decide`, or any axiom beyond `propext`, `Classical.choice` and `Quot.sound`. In Python CI, `tests/test_repo_checks.py` checks that `lean/Dualgrav.lean` imports every module under `lean/Dualgrav/` (so `axiom-audit` covers them all) and that every theorem named in this file exists.

## Theorems

| Theorem | Written claim | Assumptions |
|---|---|---|
| `Dualgrav.WeightedAverage.beats_both_only_if_opposite_signs` (`Dualgrav/WeightedAverage.lean`) | The shared-potential fit [beats both populations only if their errors have opposite signs](../docs/methods/claims.md#study-design) | $e_1, e_2, w \in \mathbb{R}$, with $0 \le w \le 1$, and the weighted average $w e_1 + (1 - w) e_2$ is strictly smaller in absolute value than both $e_1$ and $e_2$. Derived from `Dualgrav.SharedFit.opposite_signs_of_beats_all`. Does not itself prove that the shared-potential fit is a weighted average |
| `Dualgrav.SharedFit.loss_minimises_iff`, `minimises_iff` and `minimises_sharedLoss_eq_weighted_average`, with `share_nonneg` and `sum_share` (`Dualgrav/SharedFit.lean`) | The shared-potential fit [is a weighted average](../docs/methods/claims.md#the-shared-potential-fit) of the single-population minimisers | Finite sets of populations and velocities at one position and time, fixed gradients $g$ and $s$ (flows fitted separately from the potential), an unconstrained scalar acceleration at one height (a parametric or regularised potential couples heights), a squared loss with weights that are not negative, and at least one population that fixes the acceleration |
| `Dualgrav.SharedFit.answer_eq_sum_pointwise` and `answer_eq_sum_pointwise_pos`, with `velocityShare_nonneg` and `sum_velocityShare` | Each single-population answer is a convex combination of pointwise estimates `-g j / s j` | As above, for one population with `0 < strength c s`. `answer_eq_sum_pointwise_pos` restricts the sum to velocities with `0 < c j * s j ^ 2` |
| `Dualgrav.SharedFit.answer_error` | Discrete [general least-squares error formula](../docs/methods/claims.md#the-shared-potential-fit) | Finite set of velocities, Boltzmann remainder `r j + g j + truth * s j = 0` at every velocity, and `strength c s ≠ 0` |
| `Dualgrav.SharedFit.sharedLoss_eq_of_strength_eq_zero` and `share_eq_zero` | What happens [where $\partial f_k/\partial v$ is zero](../docs/methods/claims.md#the-shared-potential-fit) | As above, but no population, or not this one, fixes the acceleration |
| `Dualgrav.SharedFit.beats_all_only_if_opposite_signs` and `opposite_signs_not_sufficient` | The shared fit [beats every population only if two errors have opposite signs](../docs/methods/claims.md#the-shared-potential-fit), and opposite signs are not sufficient | `beats_all_only_if_opposite_signs`: as for `minimises_iff`, and the shared error is strictly smaller in absolute value than that of every population that fixes the acceleration. `opposite_signs_not_sufficient`: explicit two-population counterexample |
| `Dualgrav.RigidMotion.rigid_isSolution` and `uniform_kick` (`Dualgrav/RigidMotion.lean`) | A uniformly kicked disc [moves as a rigid body](../docs/methods/rigid-motion.md#the-disc-moves-as-a-rigid-body) | One dimension, differentiable populations that are steady in their own gravity and a uniform halo, and a centre that oscillates at the halo frequency. `uniform_kick` also needs `ω ≠ 0`. Does not show that the solution is the only one |
| `Dualgrav.RigidMotion.steady_even` | A steady disc in a uniform halo [is even in velocity](../docs/methods/rigid-motion.md#why-the-distributions-are-even) | Non-negative `F`, `c ≥ 0`, `q > 0`, differentiable steady solution in a uniform halo, and finite total mass (`Integrable (density F)`) |
| `Dualgrav.RigidMotion.lagrangian_unique`, with `gronwall_zero` and `discForce_L1_le` | [No other solution has the same start](../docs/methods/rigid-motion.md#no-other-solution-has-the-same-start) (Lagrangian form, $t \ge 0$) | Finite measure space of stars, measurable trajectories solving the 1D equations of motion from the same start, and bounded density on the first solution. Does not prove equivalence with weak Eulerian solutions or instantiate $t < 0$ |
| `Dualgrav.RigidMotion.rigid_isSolution_iff` | [When rigid motion is a solution](../docs/methods/rigid-motion.md#if-the-halo-is-not-uniform), for any halo | As above, with any halo pull and any motion of the centre that can be differentiated twice |
| `Dualgrav.RigidMotion.rigid_halo_deriv_const` | [Only a uniform halo allows rigid motion](../docs/methods/rigid-motion.md#if-the-halo-is-not-uniform) | As above, with a differentiable halo pull `h`, `Z 0 = 0`, `V 0 ≠ 0`, and heights where some population has stars with a finite velocity integral |
| `Dualgrav.RigidMotion.leastSquares_error` | The least-squares error [is the same for every population](../docs/methods/rigid-motion.md#least-squares) | A steady disc that is displaced, in a uniform halo. The population is even in velocity, the weight depends only on $f$, the population fixes the acceleration, and one integral is finite |
| `Dualgrav.RigidMotion.jeansCentral_error`, `jeansRaw_error` and `jeansRaw_differs_iff` | The [Jeans errors](../docs/methods/rigid-motion.md#jeans), and when two populations differ | A steady disc that is displaced, in a uniform halo. The populations are even in velocity and meet the conditions in `Moments`, and there are stars at that height |
| `Dualgrav.Uniqueness.at_most_one`, `fits_iff` and `unique_iff` (`Dualgrav/Uniqueness.lean`) | [The joint test](../docs/methods/uniqueness.md#the-joint-test) | The allowed rates, and the allowed changes in acceleration, form linear spaces. The snapshot is known exactly at every velocity. `unique_iff` also needs one allowed acceleration that fits |
| `Dualgrav.Uniqueness.steady_passes`, `joint_passes_of_single` and `fails_of_shared_acceleration` | [Special cases](../docs/methods/uniqueness.md#special-cases) of the joint test | As above. `steady_passes` needs zero rates, densities that are differentiable in velocity with a finite integral, continuous changes in acceleration, and stars at a dense set of positions |
| `Dualgrav.Uniqueness.free_contours_fit` and `extra_populations_do_not_help` | [Populations that share contours](../docs/methods/uniqueness.md#populations-that-share-contours) do not fix the acceleration | Every population is a differentiable function of the same $Q$. The first needs an open region, a $Q$ with continuous first derivatives and a continuous acceleration. The second needs one population whose density always varies with $Q$ |
| `Dualgrav.Uniqueness.pointwise_eq` and `pointwise_error` | [Pointwise estimates agree](../docs/methods/uniqueness.md#populations-that-share-contours), and share their error | One dimension, differentiable functions of the same $Q$, and a velocity slope that is not zero. The error also needs the Boltzmann equation at that point |
| `Dualgrav.ErrorFormulae.continuity` and `momentum` (`Dualgrav/ErrorFormulae.lean`) | The [moment equations](../docs/methods/error-formulae.md#moments) | One dimension, the Boltzmann equation, and the smoothness and decay in `Regular` |
| `Dualgrav.ErrorFormulae.jeansRaw_error` and `jeansCentral_error` | The [Jeans error formulae](../docs/methods/error-formulae.md#derivations) | As above, with stars at that height |
| `Dualgrav.ErrorFormulae.weightedFit_error` and `leastSquares_error` | The [least-squares error formula](../docs/methods/error-formulae.md#least-squares) | The Boltzmann equation, a fit that fixes the acceleration, and one finite integral. No decay is assumed |
| `Dualgrav.ErrorFormulae.swinging_regular`, `swinging_boltzmann` and `swinging_error` | The assumptions of the Jeans formulae [can be met](../docs/methods/error-formulae.md#the-lean-proof), with an error that is not zero | None. This is one worked example |
| `Dualgrav.BreathingMoments.energy_eq` and `jacobian_eq` (`Dualgrav/BreathingMoments.lean`) | The coordinates used for the moments below: $E$ is the energy, and an area $\mathrm{d}z\,\mathrm{d}v$ is $\mathrm{d}E\,\mathrm{d}\theta/\omega$ | A uniform halo. `energy_eq` needs $\omega \ne 0$ and $E \ge 0$, and `jacobian_eq` needs $E > 0$ |
| `Dualgrav.BreathingMoments.f1_eq_deriv`, `mass_eq_one`, `mean_speed_sq`, `mean_height_sq` and `mean_height_speed` | [Moments of a breathing mode in a uniform halo](../docs/methods/claims.md#code-and-results) (Banik et al. 2017, section 2.2) | $\omega > 0$, $\sigma > 0$, and $\varepsilon, \gamma \in \mathbb{R}$. The moments are integrals over $E$ and $\theta$, and the change of variables from $z$ and $v$ is not proved. $f_0 + f_1$ is kept where it is negative, at high energy. Does not cover later times |

## What this does not show

A proof that compiles shows that the stated theorem follows from the stated assumptions. A person still has to check that the statement matches the written claim.
