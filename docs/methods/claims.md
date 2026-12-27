# Claims and checks

This page lists the claims that the project’s conclusions rest on, and what checks each one. It shows where the gaps are. The claims are explained on the [theory page](../project/theory.md) and in the [study design](../study/comparisons.md).

## Kinds of check

| Check | What it shows |
|---|---|
| Symbolic | Computer algebra finds that the formula follows from the stated assumptions, for the continuous equations |
| Lean | A formal proof in `lean/` compiles without `sorry` and uses only standard Lean and Mathlib axioms. A person still has to check that the statement matches the claim |
| Numerical | The code agrees with the claim in the cases that were run, within a tolerance |
| Generated inputs | The code obeys an exact rule for the inputs that Hypothesis chose, within a tolerance set from rounding arguments. It says nothing about other inputs |
| Written proof | An argument from stated assumptions. It is only as good as the people who have checked it |
| Open | Nothing in the repository checks it yet |

The symbolic checks are in `tests/test_symbolic.py`. Each one also tests a false version of its claim, which must fail. This guards against a check that would pass whatever it was given.

## Theory

| Claim | Assumptions | Symbolic | Numerical |
|---|---|---|---|
| The Boltzmann equation gives the continuity and momentum equations | One dimension. $f$ is smooth, and $f$, $vf$ vanish at high velocity. [Lean proof](error-formulae.md#the-lean-proof), which states the decay differently | Yes | |
| Error of `jeans_central` is $-\partial u/\partial t - u\,\partial u/\partial z$ | As above, with a Lean proof | Yes | [`test_error_formulae.py`](error-formulae.md#results) |
| Error of `jeans_raw` is $-\partial u/\partial t - u\,\partial\ln\nu/\partial t$ | As above, with a Lean proof | Yes | [`test_error_formulae.py`](error-formulae.md#results) |
| Error of `least_squares` is the [general formula](error-formulae.md#least-squares), for any velocity distribution | One dimension, and $f$ is smooth. [Lean proof](error-formulae.md#the-lean-proof) for any weight | Derived by hand | [`test_error_formulae.py`](error-formulae.md#results) |
| Error of `least_squares` is $-\partial u/\partial t$ | Velocities are exactly Gaussian at that height and time, with weight $1/f$. The density and dispersion may change | Yes | Holds after a uniform kick with self-gravity. **Fails after a breathing kick**, in [`test_error_formulae.py`](error-formulae.md#the-short-form-for-least-squares) |
| A uniformly kicked disc moves as a rigid body | One dimension, a uniform halo that stays still, and a disc that starts in equilibrium. [Written proof](rigid-motion.md#the-disc-moves-as-a-rigid-body) with the full list, not yet checked by a person. Lean proof in `lean/Dualgrav/RigidMotion.lean` that this is a solution, but not that it is the only one | Yes | `test_selfgravity.py` |
| Every population then has the same `least_squares` and `jeans_central` error | As above, with each population even in velocity before the kick. [Written proof](rigid-motion.md#the-error-of-each-estimator), not yet checked by a person, and a Lean proof in the same file | Yes | `test_selfgravity.py` |
| The `jeans_raw` error then differs between populations | Their density gradients differ and the disc is moving. Written and Lean proofs as above | Yes | `test_selfgravity.py` |
| Rigid motion needs a halo of uniform density over the heights of the disc | As for rigid motion, but with any halo that stays still. [Written proof](rigid-motion.md#if-the-halo-is-not-uniform), not yet checked by a person. The Lean proof covers the condition on the halo’s pull, but not the last step to its density | A cubic term only | |
| Pointwise estimates agree between populations | Each is a function of the same distorted quantity $Q$. This holds if both start as functions of the same energy, and the orbits of the stars seen can be [traced back to the start](uniqueness.md#when-contours-are-shared) in the same field. [Written proof](uniqueness.md#populations-that-share-contours), not yet checked by a person. [Lean proof](uniqueness.md#the-lean-proof), but not that contours stay shared as the disc moves | Yes | `test_physics.py` in the fixed potential, and [`test_selfgravity.py`](estimators.md#pointwise-agreement) with self-gravity, up to 300 Myr |
| A free $\partial Q/\partial t$ absorbs any change in acceleration | As above, with written and Lean proofs for any number of populations | Yes, for two populations | |
| If $\partial Q/\partial t$ is limited to a linear class, extra populations do not change the joint test | As above, and one population has $F'(Q) \neq 0$ everywhere. [Written proof](uniqueness.md#populations-that-share-contours), not yet checked by a person, and a [Lean proof](uniqueness.md#the-lean-proof) | | |
| Isothermal populations that start to accelerate together look like a steady state in another potential | All have the same acceleration, and no mean velocity yet | Yes | |
| The joint test decides whether the acceleration is unique | Linear classes, perfect data, and at least one acceleration that fits. [Written proof](uniqueness.md#the-joint-test) with the full list, not yet checked by a person, and a [Lean proof](uniqueness.md#the-lean-proof) | Two examples only | |
| Leaving out tilt changes the Jeans estimate by $-C(1/R - 1/h_\nu - 1/h_C)$ | Steady state, the same all the way round the disc. The number of stars and the cross term $C$ fall exponentially with radius | Yes | `test_tilt.py` |
| Unmodelled selection adds $\sigma^2\,\partial\ln(S_\text{true}/S_\text{model})/\partial z$ | Selection depends on height and not on velocity. Exact for `jeans_central` | Yes | |

For least squares, “exactly Gaussian” matters. If the velocities are skewed and the skewness is changing, there can be an error even when the mean velocity is steady. The symbolic checks include an example. After a kick the velocities are often far from Gaussian, so use the [general formula](error-formulae.md#least-squares).

## Study design

| Claim | Check |
|---|---|
| The shared-potential fit is a weighted average of the single-population answers | Symbolic, for two populations, two points and a squared loss. Lean proof in `lean/Dualgrav/SharedFit.lean`, for any number of populations and velocities, under the [assumptions below](#the-shared-potential-fit) |
| It beats every population only if two of their errors have opposite signs | Symbolic, for two populations at one point. Lean proof in `lean/Dualgrav/SharedFit.lean`, for any number of populations. `lean/Dualgrav/WeightedAverage.lean` has the case of two errors and $0 < w < 1$ |
| The cold population gets 90% or 81% of the weight | Symbolic |
| $1.30\,a_\text{cold} - 0.30\,a_\text{hot}$ removes shared selection | Symbolic |
| A 10% per kpc selection gradient adds 0.015 (cold) and 0.064 (hot) | Arithmetic, in `test_symbolic.py` |

### The shared-potential fit

The Lean proof covers one position and one time. For population $k$ at velocity $v_j$, write $s_{kj} = \partial f_k/\partial v$ and $g_{kj} = v_j\,\partial f_k/\partial z$. The loss for a trial acceleration $a$ is

$$
L(a) = \sum_k \sum_j c_{kj}\,(g_{kj} + a\,s_{kj})^2 \qquad \text{with every } c_{kj} \ge 0
$$

The factor $c_{kj}$ can be 1, $1/f_k$, or either of these times a weight chosen for each population. Let $D_k = \sum_j c_{kj}\,s_{kj}^2$.

* **The answer.** If some $D_k > 0$, the loss has exactly one minimum. It is the average of the single-population answers with weights $D_k/\sum_l D_l$. These are not negative and add up to 1
* **Where $\partial f_k/\partial v$ is zero.** Velocities where it is zero add nothing to $D_k$. If $D_k = 0$, population $k$ has no answer of its own, and its weight is zero. If every $D_k = 0$, all accelerations fit equally well
* **Beating every population.** If the shared error is smaller in size than the error of every population with $D_k > 0$, one of those errors is negative and another is positive. Opposite signs do not guarantee this

The proof does not cover an RMS error over several times, an integral over velocity in place of a sum, or Deep Potential’s loss. It has not yet been compared with the written claim by a person.

## Code and results

| Claim | Check |
|---|---|
| The disc and halo potential follows from its density | Symbolic, and compared with `potentials.py` |
| The estimators do not depend on the scale of $f$, and reverse sign when $z$ and $v$ do | Generated inputs, in `test_properties.py` |
| `leapfrog` retraces its path when run backwards | Generated inputs, in `test_properties.py`, for up to 100 Myr |
| `jeans_from_stars` does not depend on the order of the stars | Generated inputs, in `test_properties.py` |
| Heights and velocities survive conversion to Gaia units and back | Generated inputs, in `test_properties.py` |
| Both 1D models solve their equations accurately | [Numerical convergence](convergence.md). Not shown for self-gravity after 300 Myr, [#59](https://github.com/Joe-Heffer/dualgrav/issues/59) |
| Both models respond correctly to a force that changes with time | Numerical, against driven oscillators in a uniform halo, in `test_forcing.py` |
| The early table for a continuing force | **Partly reproduced**, and only with a gradual start that was [found afterwards](../results/toy-models.md#continuing-force) |
| The mixed-kick difference is 0.074 | **Not reproduced**, [#24](https://github.com/Joe-Heffer/dualgrav/issues/24) |
| Other figures under [Early checks](../results/early-checks.md) | Mostly open. Many of the scripts are not in the repository |

## What this does not show

* **The assumptions may not hold in the Galaxy.** One dimension, a uniform halo and populations that start as functions of the same energy are all simplifications. Stage 1 tests what happens without them
* **A symbolic check is not a formal proof.** It relies on SymPy, and on the claim having been written down correctly. A person still has to compare each test with the claim
* **These checks are not independent review.** They were written with AI help, as was much of what they check. See [Use of AI](../code/ai-use.md)

## Keeping the list up to date

* Add a row when a conclusion comes to rest on a new claim
* State the assumptions, including any that the check needs and the text does not mention
* Give every symbolic check a false version that must fail
* If a check fails, find the cause. Do not weaken the claim or the check to make it pass
