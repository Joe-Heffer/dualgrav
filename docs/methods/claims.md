# Claims and checks

This page lists the claims that the project’s conclusions rest on, and what checks each one. It shows where the gaps are. The claims are explained on the [theory page](../project/theory.md) and in the [study design](../study/comparisons.md).

## Kinds of check

| Check | What it shows |
|---|---|
| Symbolic | Computer algebra finds that the formula follows from the stated assumptions, for the continuous equations |
| Lean | A formal proof in `lean/` compiles without `sorry` and uses only standard Lean and Mathlib axioms. A person still has to check that the statement matches the claim |
| Numerical | The code agrees with the claim in the cases that were run, within a tolerance |
| Written proof | An argument from stated assumptions. It is only as good as the people who have checked it |
| Open | Nothing in the repository checks it yet |

The symbolic checks are in `tests/test_symbolic.py`. Each one also tests a false version of its claim, which must fail. This guards against a check that would pass whatever it was given.

## Theory

| Claim | Assumptions | Symbolic | Numerical |
|---|---|---|---|
| The Boltzmann equation gives the continuity and momentum equations | One dimension. $f$ is smooth, and $f$, $vf$ vanish at high velocity | Yes | |
| Error of `jeans_central` is $-\partial u/\partial t - u\,\partial u/\partial z$ | As above | Yes | [`test_error_formulae.py`](error-formulae.md#results) |
| Error of `jeans_raw` is $-\partial u/\partial t - u\,\partial\ln\nu/\partial t$ | As above | Yes | [`test_error_formulae.py`](error-formulae.md#results) |
| Error of `least_squares` is the [general formula](error-formulae.md#least-squares), for any velocity distribution | One dimension, and $f$ is smooth | Derived by hand | [`test_error_formulae.py`](error-formulae.md#results) |
| Error of `least_squares` is $-\partial u/\partial t$ | Velocities are exactly Gaussian at that height and time, with weight $1/f$. The density and dispersion may change | Yes | Holds after a uniform kick with self-gravity. **Fails after a breathing kick**, in [`test_error_formulae.py`](error-formulae.md#the-short-form-for-least-squares) |
| A uniformly kicked disc moves as a rigid body | One dimension, a uniform halo that stays still, and a disc that starts in equilibrium | Yes | `test_selfgravity.py` |
| Every population then has the same `least_squares` and `jeans_central` error | As above, with each population even in velocity before the kick | Yes | `test_selfgravity.py` |
| The `jeans_raw` error then differs between populations | Their density gradients differ and the disc is moving | Yes | `test_selfgravity.py` |
| Pointwise estimates agree between populations | Each is a function of the same distorted quantity $Q$. This holds if both start as functions of the same energy. [Written proof](uniqueness.md#populations-that-share-contours), not yet checked by a person | Yes | `test_physics.py` in the fixed potential, and [`test_selfgravity.py`](estimators.md#pointwise-agreement) with self-gravity, up to 300 Myr |
| A free $\partial Q/\partial t$ absorbs any change in acceleration | As above, with a written proof for any number of populations | Yes, for two populations | |
| If $\partial Q/\partial t$ is limited to a linear class, extra populations do not change the joint test | As above, and one population has $F'(Q) \neq 0$ everywhere. [Written proof](uniqueness.md#populations-that-share-contours), not yet checked by a person | | |
| Isothermal populations that start to accelerate together look like a steady state in another potential | All have the same acceleration, and no mean velocity yet | Yes | |
| The joint test decides whether the acceleration is unique | Linear classes, perfect data, and at least one acceleration that fits. [Written proof](uniqueness.md#the-joint-test) with the full list, not yet checked by a person | Two examples only | |
| Leaving out tilt changes the Jeans estimate by $-C(1/R - 1/h_\nu - 1/h_C)$ | Steady state, the same all the way round the disc. The number of stars and the cross term $C$ fall exponentially with radius | Yes | `test_tilt.py` |
| Unmodelled selection adds $\sigma^2\,\partial\ln(S_\text{true}/S_\text{model})/\partial z$ | Selection depends on height and not on velocity. Exact for `jeans_central` | Yes | |

For least squares, “exactly Gaussian” matters. If the velocities are skewed and the skewness is changing, there can be an error even when the mean velocity is steady. The symbolic checks include an example. After a kick the velocities are often far from Gaussian, so use the [general formula](error-formulae.md#least-squares).

## Study design

| Claim | Check |
|---|---|
| The shared-potential fit is a weighted average of the single-population answers | Symbolic, for two populations, two points and a squared loss. General proof open, [#37](https://github.com/Joe-Heffer/dualgrav/issues/37) |
| It beats both populations only if their errors have opposite signs | Symbolic, for two populations at one point. Lean proof in `lean/Dualgrav/WeightedAverage.lean` (for a strict weighted average with $0 < w < 1$) |
| The cold population gets 90% or 81% of the weight | Symbolic |
| $1.30\,a_\text{cold} - 0.30\,a_\text{hot}$ removes shared selection | Symbolic |
| A 10% per kpc selection gradient adds 0.015 (cold) and 0.064 (hot) | Arithmetic, in `test_symbolic.py` |

## Code and results

| Claim | Check |
|---|---|
| The disc and halo potential follows from its density | Symbolic, and compared with `potentials.py` |
| Both 1D models solve their equations accurately | [Numerical convergence](convergence.md). Not shown for self-gravity after 300 Myr, [#59](https://github.com/Joe-Heffer/dualgrav/issues/59) |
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
