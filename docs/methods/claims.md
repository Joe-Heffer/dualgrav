# Claims and checks

This page lists the claims that the project’s conclusions rest on, and what checks each one. It shows where the gaps are. The claims are explained on the [theory page](../project/theory.md) and in the [study design](../study/comparisons.md).

## Kinds of check

| Check | What it shows |
|---|---|
| Symbolic | Computer algebra finds that the formula follows from the stated assumptions, for the continuous equations |
| Lean | A formal proof in `lean/` compiles without `sorry` and uses only standard Lean and Mathlib axioms. A person still has to check that the statement matches the claim. See [formal verification choice](formal-verification.md) |
| Arithmetic | A figure quoted in the docs follows from its formula and the stated inputs, to the precision quoted. It does not check the formula |
| Numerical | The code agrees with the claim in the cases that were run, within a tolerance |
| Generated inputs | The code obeys an exact rule for the inputs that Hypothesis chose, within a tolerance set from rounding arguments. It says nothing about other inputs |
| Written proof | An argument from stated assumptions. It is only as good as the people who have checked it |
| Open | Nothing in the repository checks it yet |

The symbolic and arithmetic checks are in `tests/test_symbolic.py`. Each one also tests a false version of its claim, which must fail. This guards against a check that would pass whatever it was given.

## Theory

| Claim | Assumptions | Symbolic | Numerical |
|---|---|---|---|
| The Boltzmann equation gives the continuity and momentum equations | One dimension. The acceleration $a(z, t)$ does not depend on $v$. $f$ is smooth, and $f$, $vf$ vanish at high velocity. Derivatives in $z$ and $t$ can be moved outside the integral over velocity. [Lean proof](error-formulae.md#the-lean-proof), which states the decay differently and proves that last step | Yes, for the integrand only | |
| Error of `jeans_central` is $-\partial u/\partial t - u\,\partial u/\partial z$ | As above, and there are stars at that height ($\nu > 0$). Lean proof in the same file | Yes | [`test_error_formulae.py`](error-formulae.md#results) |
| Error of `jeans_raw` is $-\partial u/\partial t - u\,\partial\ln\nu/\partial t$ | As above, with $\nu > 0$. Lean proof in the same file | Yes | [`test_error_formulae.py`](error-formulae.md#results) |
| Error of `least_squares` is the [general formula](error-formulae.md#least-squares), for any velocity distribution | $f$ is smooth and follows the one-dimensional Boltzmann equation, with $a$ the same at every velocity. The weights $w$ are not negative, both sums are finite, and $\sum w\,(\partial f/\partial v)^2 > 0$. [Lean proof](error-formulae.md#the-lean-proof) for any weight, as a sum or an integral | Yes, for a sum over three velocities with any positive weights | [`test_error_formulae.py`](error-formulae.md#results) |
| Error of `least_squares` is $-\partial u/\partial t$ | As for the general formula. Velocities are also exactly Gaussian at that height and time. The fit is an integral over all velocities, with weight exactly $1/f$ and no limit where $f$ is small. $\partial f/\partial t$ can be anything with a finite mean velocity, so $f$ need not stay Gaussian | Yes | Holds after a uniform kick with self-gravity. **Fails after a breathing kick**, in [`test_error_formulae.py`](error-formulae.md#the-short-form-for-least-squares) |
| A uniformly kicked disc moves as a rigid body | One dimension, a uniform halo that stays still, and a disc that starts in equilibrium and gets the same kick $V_0$ everywhere, so $Z = 0$ and $\dot Z = V_0$ at the start. The disc’s pulls far above and far below it are equal and opposite. [Written proof](rigid-motion.md#the-disc-moves-as-a-rigid-body) with the full list, not yet checked by a person. Lean proof in `lean/Dualgrav/RigidMotion.lean` that this is a solution (`rigid_isSolution`, `uniform_kick`, and `uniform_kick_zero` for $\omega = 0$), that steady non-negative discs with finite mass are even in velocity (`steady_even`), that Lagrangian particle solutions for all $t \in \mathbb{R}$ are unique (`lagrangian_unique`, `lagrangian_unique_all`), and that `discForce` agrees with `discPull` for an integrable density (`discForce_eq_discPull`). Equivalence of weak Eulerian solutions with particle flows is not formalised | Yes, that it is a solution with this start, and that the disc’s pull moves with it | `test_selfgravity.py` |
| Every population then has the same `least_squares` and `jeans_central` error | As above, with each population even in velocity before the kick (proved in `steady_even` for $c \ge 0$, $\omega > 0$, $F_k \ge 0$ and finite mass). [Written proof](rigid-motion.md#the-error-of-each-estimator), not yet checked by a person, and a Lean proof in the same file | Yes | `test_selfgravity.py` |
| The `jeans_raw` error then differs between populations | As above. Their density gradients differ and the disc is moving. Written and Lean proofs as above | Yes, for two populations | `test_selfgravity.py` |
| Rigid motion needs a halo of uniform density over the heights of the disc | As for rigid motion, but with any halo that stays still. [Written proof](rigid-motion.md#if-the-halo-is-not-uniform), not yet checked by a person. The Lean proof covers both the condition on the halo’s pull (`rigid_isSolution_iff`) and the step to constant $h'(x)$ wherever the disc has stars (`rigid_halo_deriv_const`) | A cubic term only | |
| Pointwise estimates agree between populations | Each is a function of the same distorted quantity $Q$, and $\partial f_k/\partial v \neq 0$ for each at that point. This holds if both start as functions of the same energy, and the orbits of the stars seen can be [traced back to the start](uniqueness.md#when-contours-are-shared) in the same field. [Written proof](uniqueness.md#populations-that-share-contours), not yet checked by a person. [Lean proof](uniqueness.md#the-lean-proof), but not that contours stay shared as the disc moves | Yes | `test_physics.py` in the fixed potential, and [`test_selfgravity.py`](estimators.md#pointwise-agreement) with self-gravity, up to 300 Myr |
| A free $\partial Q/\partial t$ absorbs any change in acceleration | Each population is a function of the same $Q$. $\partial f_k/\partial v$ may be zero. Written and Lean proofs for any number of populations | Yes, for two populations | |
| If $\partial Q/\partial t$ is limited to a linear class, extra populations do not change the joint test | As above, and one population has $F'(Q) \neq 0$ everywhere. [Written proof](uniqueness.md#populations-that-share-contours), not yet checked by a person, and a [Lean proof](uniqueness.md#the-lean-proof) | Yes, for two populations | |
| Isothermal populations that start to accelerate together look like a steady state in another potential | Each starts steady in the same potential. All then get the same extra acceleration, uniform in height in the check, and have no mean velocity yet | Yes, at the first moment only | |
| The joint test decides whether the acceleration is unique | Linear classes, perfect data, and at least one acceleration that fits. [Written proof](uniqueness.md#the-joint-test) with the full list, not yet checked by a person, and a [Lean proof](uniqueness.md#the-lean-proof) | Two examples only | |
| Leaving out tilt changes the Jeans estimate by $-C(1/R - 1/h_\nu - 1/h_C)$ | Steady state, the same all the way round the disc. No mean radial or vertical velocity, so that $C = \langle v_R v_z\rangle$. $f$ vanishes at high velocity, and there are stars at that position. The number of stars and the cross term $C$ fall exponentially with radius | Yes, from the Boltzmann equation in cylindrical coordinates, for the integrand only | `test_tilt.py` |
| Full 3D vertical Jeans error includes radial and azimuthal advection and azimuthal cross-covariance; a 1 km/s per kpc azimuthal gradient with $\Delta u_\phi = 30$ km/s gives about 0.03 km/s/Myr | Collisionless 3D disc in cylindrical coordinates; $f$ and $v_z f$ vanish at high velocity, $\nu > 0$, and derivatives move outside velocity integrals | Yes, from the 3D Boltzmann equation (integrand) and continuity/momentum moments, plus arithmetic for the quoted scale | |
| An acceleration error $\Delta a$ is read as a halo density error $-\Delta a/(4\pi G z)$, and a surface density error $\Delta\Sigma$ as $-\Delta\Sigma\tanh(z/h)/(2z)$ | One dimension. The halo has uniform density. The visible matter has a sech² profile of known scale height, and is held fixed for the first formula. One height is used at a time. [Method](dark-matter-error.md) | Yes | `test_halodensity.py` |
| Unmodelled selection adds $\sigma^2\,\partial\ln(S_\text{true}/S_\text{model})/\partial z$ | Selection depends on height and not on velocity. $S_\text{true}$, $S_\text{model}$ and $\nu$ are positive and can be differentiated in $z$. Exact for `jeans_central` | Yes | |
| The [velocity test](velocity-test.md) is zero in a steady state | One dimension and one isothermal population. $f$ vanishes at high velocity, and the window vanishes at its edges. A mixture of populations gives a small signal | Yes, that each part satisfies the steady equation, for the integrand only | [`test_velocitytest.py`](../results/estimator-checks.md#steady-state) |

For least squares, ‘exactly Gaussian’ matters. If the velocities are skewed and the skewness is changing, there can be an error even when the mean velocity is steady. The symbolic checks include an example, with a density that is positive at every velocity. After a kick the velocities are often far from Gaussian, so use the [general formula](error-formulae.md#least-squares).

## Study design

| Claim | Check |
|---|---|
| The shared-potential fit is a weighted average of the single-population answers | Symbolic, for two populations at one height, each at two velocities, and a squared loss with any positive weights. Lean proof in `lean/Dualgrav/SharedFit.lean`, for any number of populations and velocities, under the [assumptions below](#the-shared-potential-fit) |
| It beats every population only if two of their errors have opposite signs | Symbolic, for two populations at one point. Lean proof in `lean/Dualgrav/SharedFit.lean` (necessary condition and counterexample for the converse), for any number of populations. `lean/Dualgrav/WeightedAverage.lean` derives the two-error case for $0 \le w \le 1$ from `SharedFit` |
| The cold population gets 90% or 81% of the weight | Symbolic integral over a Gaussian, then arithmetic for 12 and 25 km/s |
| With Deep Potential’s loss, the joint answer at one height is always one of the pointwise estimates | Symbolic, that each term is concave between them. Numerical, against a fine scan, in `test_losses.py`. It covers the first term of the loss only |
| For Gaussian populations that each give one answer, the cold answer wins above 0.48 cold stars per hot star if $\alpha$ is small | Symbolic, for both forms of the loss. [Larger $\alpha$](../results/estimator-checks.md#gaussian-populations) is numerical |
| The slow stars have 35% of the Jeans estimate in the velocity test | Symbolic integral over a Gaussian |
| $1.30\,a_\text{cold} - 0.30\,a_\text{hot}$ removes shared selection | Arithmetic, from the selection formula above |
| A 10% per kpc selection gradient adds 0.015 (cold) and 0.064 (hot) | Arithmetic, from the same formula. Numerical, in `test_systematics.py` |

### The shared-potential fit

The Lean proof covers one position and one time. For population $k$ at velocity $v_j$, write $s_{kj} = \partial f_k/\partial v$ and $g_{kj} = v_j\,\partial f_k/\partial z$. The loss for a trial acceleration $a$ is

$$
L(a) = \sum_k \sum_j c_{kj}\,(g_{kj} + a\,s_{kj})^2 \qquad \text{with every } c_{kj} \ge 0
$$

The factor $c_{kj}$ can be 1, $1/f_k$, or either of these times a weight chosen for each population. Let $D_k = \sum_j c_{kj}\,s_{kj}^2$.

* **The answer.** If $D_k > 0$, population $k$’s own loss has a unique minimum at its closed-form answer (`loss_minimises_iff`). If some $D_k > 0$, the shared loss has exactly one minimum (`minimises_iff`), equal to the average of any single-population minimisers with weights $D_k/\sum_l D_l$ (`minimises_sharedLoss_eq_weighted_average`). These weights are not negative and add up to 1
* **Pointwise decomposition and error formula.** Each single-population answer is a convex combination of the pointwise estimates $-g_{kj}/s_{kj}$ over velocities with $c_{kj}\,s_{kj}^2 > 0$ (`answer_eq_sum_pointwise` and `answer_eq_sum_pointwise_pos`). If the residuals $r_j = \partial f/\partial t$ satisfy the discrete one-dimensional Boltzmann equation $r_j + g_j + a_\text{true}\,s_j = 0$, the error is $\sum_j c_j r_j s_j / D$ (`answer_error`)
* **Where $\partial f_k/\partial v$ is zero.** Velocities where it is zero add nothing to $D_k$. If $D_k = 0$, population $k$ has no answer of its own, and its weight is zero. If every $D_k = 0$, all accelerations fit equally well
* **Beating every population.** If the shared error is smaller in size than the error of every population with $D_k > 0$, one of those errors is negative and another is positive (`beats_all_only_if_opposite_signs`). Opposite signs do not guarantee this, as shown by the counterexample `opposite_signs_not_sufficient`

The proof assumes fixed gradients $g_{kj}$ and $s_{kj}$ (flows fitted separately from the potential) and an unconstrained scalar acceleration at one height. A parametric or regularised potential couples heights, so model 4 no longer decomposes height by height. The proof does not cover an RMS error over several times, an integral over velocity in place of a sum, or Deep Potential’s loss. It has not yet been compared with the written claim by a person.

## Code and results

| Claim | Check |
|---|---|
| The disc and halo potential follows from its density | Symbolic. The acceleration and the potential are both compared with `potentials.py` |
| The estimators do not depend on the scale of $f$, and reverse sign when $z$ and $v$ do | Generated inputs, in `test_properties.py` |
| The estimators and `jeans_from_stars` scale with length and velocity as acceleration does | Generated inputs, in `test_properties.py` |
| `least_absolute`, `least_squares_free_density` and `abundance_least_squares` obey scale invariance and dimensional scaling; `least_absolute` reverses sign under reflection; `abundance_least_squares` ignores height-dependent selection | Generated inputs, in `test_properties.py` |
| `jeans_central` and `jeans_from_stars` (with the mean subtracted) are unchanged by a constant velocity shift | Generated inputs, in `test_properties.py` |
| `leapfrog` retraces its path when run backwards, and preserves phase-space area in a uniform halo | Generated inputs, in `test_properties.py`, for up to 100 Myr (retracing) and 200 steps (area) |
| `trace_back_changing` retraces a forward leapfrog path with a changing force | Generated inputs, in `test_properties.py`, for up to 150 steps |
| `disc_acceleration` obeys Newton’s third law, Gauss’s law, and reflection antisymmetry | Generated inputs, in `test_properties.py` |
| `vertical_velocity` agrees with `galactocentric_motion`’s vertical velocity across the sky | Generated inputs, in `test_properties.py` |
| Positions and velocities relative to the plane match `Galactocentric` in astropy | Numerical, for five stars, in `test_tilt.py` |
| `fit_symmetric` is unchanged when bins and assumed mid-plane shift together | Generated inputs, in `test_properties.py` |
| `jeans_strength` is unchanged by reflection, and scaling multiplicity weights by $2^p$ keeps the strength fixed and scales its error by $2^{-p/2}$ | Generated inputs, in `test_properties.py` |
| Errors that are odd in a uniform kick cancel in `jeans_strength`, whatever the ratio of north to south stars | Numerical, in `test_fullheight.py`. Pooling the stars is the false version, and fails |
| `fit_mixture` finds the strength for a population with several dispersions, where one dispersion does not | Numerical, in `test_fullheight.py` |
| The shares in `fit_mixture` are the best ones when they are returned | The slopes bound the gain that is left, because the loss is convex. Tested with a trace of fast stars, in `test_fullheight.py` |
| `DividingLine.split` produces disjoint masks that exclude the gap | Generated inputs, in `test_properties.py` |
| `jeans_from_stars` does not depend on the order of the stars | Generated inputs, in `test_properties.py` |
| Heights and velocities survive conversion to Gaia units and back | Generated inputs, in `test_properties.py` |
| Lean imports, theorem names, docs navigation, code reference, `archive/` immutability, development slice, provenance metadata and script CLIs stay in sync | Automated repository checks, in `test_repo_checks.py` |
| Both 1D models solve their equations accurately | [Numerical convergence](convergence.md). Self-gravity to 600 Myr (including the mixed kick) passes with `n_v` = 2,401; self-gravity from 600 to 1,500 Myr [misses the limit](convergence.md#result-for-the-candidate), with 0.0026 km/s/Myr reached |
| Both models respond correctly to a force that changes with time | Numerical, against driven oscillators in a uniform halo, in `test_forcing.py` |
| The early table for a continuing force | **Partly reproduced**, and only with a gradual start that was [found afterwards](../results/toy-models.md#continuing-force) |
| The mixed-kick difference is 0.074 | **Not reproduced.** The figure fits a [different quantity](../results/toy-models.md#the-mixed-kick-figure). `test_selfgravity.py` records the mismatch |
| The spiral makes about 0.8, 1.5 and 2.0 turns in 500 Myr at 12, 18 and 25 km/s | Reproduced in `test_mixing.py`, with a [definition found by search](../results/toy-models.md#how-far-the-spiral-winds) |
| The early table for weak breathing and close populations | Reproduced, in `test_realistic_breathing.py`. The [assumptions](toy-models.md#realistic-breathing) were fixed before the first run |
| Early figures for an absolute loss, mean abundance and a free density | Reproduced in `test_losses.py`. The free-density figures needed a [time between snapshots found afterwards](../results/estimator-checks.md#the-early-figures) |
| The standard error of the velocity test | Numerical, against random samples, in `test_velocitytest.py` and `scripts/velocity_test_table.py` |
| Banik et al. (2017), Figures 3, 9 and 11 | **Partly reproduced**, and only with a [weaker perturbation](../results/toy-models.md#repeating-banik-et-al) than the paper states. `test_banik_figures.py` records what does and does not match |
| Moments of a breathing mode in a uniform halo | Symbolic, in `test_symbolic.py`, and numerical, in `test_orbitphase.py`. Lean proof in `lean/Dualgrav/BreathingMoments.lean`, for the start only. The symbolic check and the proof keep $f$ where it is negative, at high energy |
| `KuijkenGilmorePotential.from_frequencies` matches Li and Widrow (2021) Eq. (10) and (14) and reproduces their Tables 2 and 3 curves | Symbolic, in `test_symbolic.py`, and numerical, in `test_li_widrow.py` and `scripts/li_widrow_force_check.py`. Parameter covariances are unpublished |
| Minimum detectable shared error from published pulsar constraints (Donlon et al. 2024, 2025, 2026) | Unit tests in `test_pulsars.py` and [method summary](pulsar-detectability.md) via `scripts/pulsar_detectability.py`. Uses published summary uncertainties, not a full pulsar-by-pulsar joint likelihood |
| Parity of $b\,\partial_v f$ and linked-mode uniqueness across two Maxwellians | Symbolic, in `test_symbolic.py`, and numerical absorption diagnostics in `test_jointtest.py` and `scripts/h3_joint_test.py` ([H3 disturbance classes](h3-disturbance-class.md)). The script uses unweighted $L^2$, and also Poisson $1/f$ weights for combinations of trial errors |
| Stage 1 calibration metrics, Wilson bounds, flagging threshold, noisy model 8 scores, windowed errors, agreement with noise, AUC ordering, baseline selection and locked train/held-out split | Unit and deterministic Hypothesis property tests in `test_calibration.py` and `test_stage1_held_out.py`, and training-only 1D run design in `scripts/stage1_training_design.py`, repeated at the held-out settings ([Stage 1 design](stage1-design.md#coarse-and-held-out-settings)). Held-out runs have not been executed |
| When two populations agree, the error in local dark matter density has a [95% bound](dark-matter-error.md) that can be calculated from Stage 1 output | The training table is still to be added. The calculation is in `scripts/dark_matter_error.py`. The bound that combines the terms is tested against Gaussian limits, percentiles and random samples in `test_halodensity.py`. It treats sampling error in the estimate as independent of agreement, and the share of cases depends on the mix of runs. Not repeated on held-out runs |
| The effects in [Null Test 2](null-test-2.md) have the size that theory gives: Kepler’s law for binaries, $s^2/\sigma^2$ for extra spread, $\sigma^2\,\nabla\ln S$ for selection, and the local pull at another radius | Numerical, in `test_nulltest.py`. The change of mix is read from the spread of velocities |
| The [selection model](selection-model.md) recovers a known loss behind dust, and weights of one over the share kept return the pull of all the stars | Numerical, on mock stars, in `test_selection.py`. For real stars it assumes that the true mix does not depend on dust, which is not tested |
| Stage 2 cause-budget Shapley closure and pairwise interactions, density-law and isothermal-mixture biases, rotation-curve density shift, Monte Carlo overlap intervals, finite-star recovery (with noisy empirical tilt, window-averaged disequilibrium truth and single-sample influence-function SE coverage) and template collinearity | Symbolic checks in `test_symbolic.py`, deterministic Hypothesis property tests in `test_properties.py`, unit tests in `test_causebudget.py`, and synthetic-mock benchmark in `scripts/stage2_cause_budget_mock.py` ([method](cause-budget.md), [results](../results/cause-budget-mocks.md)). Synthetic mocks only; no Gaia survey data used |
| 95% intervals on the Stage 2 disequilibrium residual keep at least 90% coverage when the assumed central values are wrong by their stated uncertainty | Fails for the ablation residual at 800 pc (88.75%). Holds at all four heights for observed minus modelled. One smooth mock only, in `scripts/stage2_cause_budget_mock.py` ([results](../results/cause-budget-mocks.md#coverage-with-wrong-central-values)). The coverage function is tested against the Gaussian answer in `test_causebudget.py` |
| Other figures under [Early checks](../results/early-checks.md) | Mostly open. Many of the scripts are not in the repository |

## What this does not show

* **The assumptions may not hold in the Galaxy.** One dimension, a uniform halo and populations that start as functions of the same energy are all simplifications. Stage 1 tests what happens without them
* **A symbolic check is not a formal proof.** It relies on SymPy, and on the claim having been written down correctly. A person still has to compare each test with the claim
* **These checks are not independent review.** They were written with AI help, as was much of what they check. See [Use of AI](../code/ai-use.md)

## Keeping the list up to date

* Add a row when a conclusion comes to rest on a new claim
* State the assumptions, including any that the check needs and the text does not mention
* Give every symbolic or arithmetic check a false version that must fail
* If a check fails, find the cause. Do not weaken the claim or the check to make it pass
