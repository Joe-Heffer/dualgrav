# Testing Stellar Population Comparisons as a Diagnostic of Milky Way Disequilibrium

*Working draft (v0.2) — Joe Salvador Thornhill Heffer — 28 December 2026*

## Abstract

Most estimates of the Milky Way’s vertical gravitational acceleration assume
that stars near the Sun are in a steady state, even though the Gaia phase
spiral shows that the disc is disturbed. Astronomers compare cold and hot
stellar populations at the same location to test that assumption, because
all stars feel the same gravity. This working draft (v0.2) asks how much
disequilibrium error that comparison catches and how much it misses. It
brings together the theory, formal Lean 4 and symbolic verification,
one-dimensional simulations, a training design for calibrating the test,
independent pulsar-timing bounds and exploratory checks on real stars from
the `dualgrav` repository. In theory and in one-dimensional self-gravitating
simulations, a uniformly kicked disc in a uniform halo moves as a rigid body.
Both populations then share the same error (0.071 km/s/Myr root mean square
at 400 pc after a 5 km/s kick), and their difference vanishes for the centred
Jeans and least-squares estimators, whereas averaging north and south removes
the error. After a breathing kick, the difference flags the disturbance
(0.136 to 0.155 km/s/Myr), two-sided averaging leaves the error unchanged,
and self-gravity offsets the apparent spiral winding start by 58 Myr between
cold and hot energies. In a 48-run one-dimensional training catalogue (with
54 held-out runs locked and unexecuted), agreement within 2% keeps 95% of hot
errors below 1.1%, yet shared errors still reach 13.2%. Published
pulsar-timing constraints can detect a shared symmetric error at $3\sigma$
only above 35% to 38% including systematics. Full-height isothermal fits fail
precision and steady-state bias targets. An exploratory first pass on Gaia
DR3 red clump stars in the Galactic longitude $60^\circ$ to $120^\circ$
development slice is dominated by dust-driven selection effects, missing
southern XP spectra, small high-$\alpha$ counts, differing mean radii and
parallax-inversion smearing. This draft does not measure the Milky Way’s
gravity or local dark matter density.

## Introduction

We cannot see dark matter directly, but we can measure how stars move near the
Sun. Stars bob up and down through the Galactic disc, and their vertical
positions and velocities measure the gravitational pull towards the plane.
Subtracting the gravity of visible stars and gas leaves an estimate of the
local dark matter density ([Read (2014)](https://arxiv.org/abs/1404.1938); [de Salas and Widmark (2020)](https://arxiv.org/abs/2012.11477)).

Most dynamical estimates assume that the stellar distribution is in a steady
state ([de Salas and Widmark (2020)](https://arxiv.org/abs/2012.11477)). Observations from Gaia show that this assumption
does not hold. Stars in the Solar neighbourhood form a spiral in height and
vertical velocity, which indicates an ongoing disturbance ([Antoja et al. (2018)](https://arxiv.org/abs/1804.10196); [Gaia Collaboration et al. (2022)](https://arxiv.org/abs/2208.00211)). A steady-state method reads part of that motion as
gravity. In simulated disturbed discs, the resulting bias varies with position
and disturbance type ([Haines et al. (2019)](https://arxiv.org/abs/1903.00607); [Sivertsson et al. (2022)](https://arxiv.org/abs/2201.01822)).

All stars at the same location feel the same gravitational acceleration.
Following multiple-population mass modelling ([Bovy and Rix (2013)](https://arxiv.org/abs/1309.0809)),
[Banik, Widrow and Dodelson (2016)](https://arxiv.org/abs/1608.03338) proposed comparing different stellar populations to reveal
disequilibrium. A cold group has small vertical velocities and a hot group has
larger ones. When two populations agree, authors often treat the estimate as
more reliable ([Schutz et al. (2017)](https://arxiv.org/abs/1711.03103)). Published comparisons are hard to interpret
because velocity-ellipsoid tilt, selection effects and disequilibrium all enter
the difference ([Büdenbender, van de Ven and Watkins (2014)](https://arxiv.org/abs/1407.4808); [Sivertsson et al. (2017)](https://arxiv.org/abs/1708.07836)). [Banik, Widrow and Dodelson (2016)](https://arxiv.org/abs/1608.03338) also
showed that populations can share a common error and agree closely on the wrong
acceleration.

This working draft (v0.2) collects the current results of the `dualgrav`
project. It addresses one research question:

> When stellar populations disagree about the Milky Way’s gravity, how much of
> the disagreement is caused by disequilibrium, and how much of the true error
> does it miss?

This draft updates v0.1 with the novelty checks and one-dimensional
calibration design now completed in the repository. It covers analytic error
formulae and formal Lean 4 proofs, disturbance-class uniqueness diagnostics
and one-dimensional simulations out to 1.5 Gyr, both with and without
self-gravity. It also reports a single-population velocity test, alternative
fit losses and a locked one-dimensional training and held-out calibration
design (training split only). Finally, it adds independent pulsar-timing bounds
and exploratory audits of sample purity, selection and velocity errors on Gaia
DR3, Gaia DR4 and APOGEE data inside a restricted slice of sky. It does
**not** measure the Milky Way’s gravity or the local dark matter density.

## Theory and verification

In one dimension, a collisionless population of stars with phase-space density
$f(z, v, t)$ obeys the Boltzmann equation:
$$
\frac{\partial f}{\partial t} + v\,\frac{\partial f}{\partial z}
  + a(z, t)\,\frac{\partial f}{\partial v} = 0,
$$
where $z$ is height above the plane, $v$ is vertical velocity and $a$ is the
vertical acceleration. A single survey snapshot provides the spatial and
velocity gradients, not $\partial f/\partial t$. Setting $\partial f/\partial t
= 0$ yields the pointwise steady-state estimate
$$
a_{\mathrm{est}}(z, v) = -v\,\frac{\partial f/\partial z}{\partial f/\partial v}.
$$
In a true steady state, $a_{\mathrm{est}}$ is independent of $v$ at fixed $z$.
Any variation with $v$ signals disequilibrium, unmodelled selection or method
error.

### Exact estimator error formulae

Estimators average the phase-space constraint over velocity to produce one
acceleration per height. Let $\nu$ be the number density, $u$ the mean vertical
velocity and $\sigma$ the vertical velocity dispersion. Throughout this
draft, error means the estimated minus the true acceleration.

* **Centred Jeans (`jeans_central`).** Subtracting the mean velocity gives the
  main estimator used in this project:
  $$
  a_{\mathrm{est}} - a_{\mathrm{true}}
    = -\frac{\partial u}{\partial t} - u\,\frac{\partial u}{\partial z}.
  $$
* **Raw Jeans (`jeans_raw`).** Using $\langle v^2 \rangle$ without subtracting
  the mean gives:
  $$
  a_{\mathrm{est}} - a_{\mathrm{true}}
    = -\frac{\partial u}{\partial t} - u\,\frac{\partial \ln \nu}{\partial t}.
  $$
* **Least squares (`least_squares`).** Fitting $a$ directly to the steady-state
  Boltzmann residual yields a general weighted formula. When the velocity
  distribution is exactly Gaussian at that height and time (with weight $1/f$),
  it reduces to $-\partial u/\partial t$. After a breathing kick, velocities
  depart strongly from Gaussian, and this short form fails.

Because the error depends on both the estimator and the population, we must
compare populations with the same estimator. Every result below names the
estimator used.

### Rigid motion, contour sharing and uniqueness

Two theoretical results govern what a two-population comparison can catch.

First, consider a one-dimensional self-gravitating disc in a static,
uniform-density halo. Suppose the disc starts in equilibrium and receives a
uniform velocity kick (a bending disturbance). It then moves through the halo
as a rigid body with $\partial u/\partial z = 0$, so every population has the
same $\partial u/\partial t$. The `jeans_central` and `least_squares`
estimators give the exact same error for every population, and their difference
is identically zero. By contrast, `jeans_raw` depends on $\partial \ln \nu /
\partial t$, which differs across populations with different scale heights. It
therefore reports a spurious population difference caused by the estimator.
Because true vertical gravity reverses sign across $z = 0$ whereas a uniform
rigid-body error does not, averaging the north and south sides cancels the
error even with one population. A breathing mode reverses sign like gravity, so
two-sided averaging does not remove it ([Widrow et al. (2014)](https://arxiv.org/abs/1404.4069)).

Second, suppose several populations start as functions of the same vertical
energy and feel the same acceleration field. Each remains a function of the
same distorted phase-space quantity $Q(z, v, t)$. Where $\partial f_k/\partial
v \neq 0$, their pointwise estimates $a_{\mathrm{est}}(z, v)$ coincide
exactly, with or without self-gravity. Differences between populations then
arise solely from how each weights velocity. Extending the single-population
uniqueness analysis of [An et al. (2021)](https://arxiv.org/abs/2106.05981), constrain the time derivatives $g_k
= \partial f_k/\partial t$ to a linear class $G$. Suppose that at least one
acceleration fits the snapshot with rates in $G$. It is unique if and only if
no non-zero continuous function of height $b(z)$ satisfies $(b\,\partial
f_1/\partial v, \ldots, b\,\partial f_K/\partial v) \in G$. When populations
share contours in $Q$, changing $\partial Q/\partial t$ absorbs any shift in
$a$ for any number of populations. Likewise, a pointwise shared-potential
least-squares fit is a weighted average of the single-population estimates. Its
error can be smaller than every individual error only when at least two
populations have errors of opposite sign. Opposite signs alone do not
guarantee an improvement.

### Disturbance classes and false-acceleration absorption

To test whether a disturbance model can hide a potential error in practice
(hypothesis H3, a joint fit that allows for disequilibrium),
`dualgrav.jointtest` calculates the **false-acceleration absorption fraction**:
$$
A(b; G) = \frac{\lVert \Pi_G y \rVert_W^2}{\lVert y \rVert_W^2} \in [0, 1],
\qquad y = (b\,\partial_v f_1, \dots, b\,\partial_v f_K),
$$
where $\Pi_G$ is the weighted orthogonal projection onto $G$. An absorption of
100% means a disturbance in $G$ mimics the false acceleration $b(z)$ exactly.

We tested five candidate disturbance classes (`scripts/h3_joint_test.py`):

* **Shared-contour class (C1).** Absorbs 100% of any $b(z)$ regardless of the
  number of populations.
* **Parity-restricted class (C2).** Pure bending ($G_{\mathrm{odd}}$) absorbs
  0% of symmetric halo or disc errors ($b(-z) = -b(z)$) and 100% of constant
  bending offsets. Pure breathing ($G_{\mathrm{even}}$) absorbs 100% of
  symmetric errors.
* **Polynomial-Hermite velocity basis (C3a).** Including the first Hermite mode
  ($n = 1$) freely per population absorbs 100% of $b(z) \propto z$. Sharing
  coefficients still absorbs 96.6%. Restricting to $n \ge 2$ passes algebraically
  (59.8% unweighted $L^2$ absorption) but cannot represent the main Jeans error
  $-\partial u/\partial t$.
* **Shared-parameter linearised response subspace (C3b, proposed class for the
  joint fit).** Built from singular value decomposition modes of
  multi-population kick responses with amplitudes shared across populations. In
  the fixed potential (18 snapshots, $M = 12$ modes), adding the hot population
  cuts absorption from 65.4% to 4.15% for $b(z) \propto z$ and from 69.0% to
  1.38% for $b(z) \propto \tanh(z/h)$. In a six-snapshot self-gravitating check
  (breathing and mixed kicks over 100 to 300 Myr), two-population absorption at
  $M = 6$ is 18.9% and still passes the uniqueness condition.
* **Nonlinear winding spiral (C4).** Because this family is nonlinear, the
  linear uniqueness theorem does not apply globally. Locally, the
  two-dimensional tangent space of a breathing kick at 200 Myr absorbs 0.15% of
  $b(z) \propto z$.

These absorption tests use noiseless one-dimensional densities and unweighted
$L^2$ projections. Finite Gaia star counts and Poisson $1/f$ weighting remain
to be tested on simulated galaxies.

### Selection bias and three-dimensional terms

If a survey misses stars as a function of height alone and the model omits that
selection function, `jeans_central` suffers a false acceleration of
$$
a_{\mathrm{sel}} \approx \sigma^2\,\frac{\partial}{\partial z}
  \ln \frac{S_{\mathrm{true}}}{S_{\mathrm{model}}},
$$
where $S$ is the observed fraction. Because this term scales as $\sigma^2$, the
same selection error biases a hot population much more than a cold one and can
mimic disequilibrium.

In three dimensions, cylindrical coordinates introduce extra terms. Assume
axisymmetry, zero mean radial and vertical motion and exponential radial
profiles in number density (scale length $h_\nu$) and covariance $C = \langle
v_R v_z \rangle$ (scale length $h_C$). Omitting velocity-ellipsoid tilt then
shifts the Jeans estimate by
$$
\Delta a_{\mathrm{tilt}}
  = -C\left(\frac{1}{R} - \frac{1}{h_\nu} - \frac{1}{h_C}\right),
$$
where $R$ is Galactocentric radius. Non-axisymmetry adds radial and azimuthal
advection terms. For reference, a 1 km/s per kpc azimuthal gradient with a
30 km/s azimuthal velocity offset produces an error scale near 0.03 km/s/Myr.

### Automated verification status

SymPy symbolic tests in `tests/test_symbolic.py` check the continuous
equations, estimator error formulae, rigid-body solution, uniqueness test,
shared-potential weighted-average theorem and selection and tilt terms. Every
symbolic test includes a false variant that must fail. Property-based tests in
`tests/test_properties.py` check scaling, symmetry, time reversibility and
Gauss’s law on generated inputs.

Six Lean 4 modules using Mathlib formally verify the core theorems under
`lean/Dualgrav/`: `BreathingMoments`, `ErrorFormulae`, `RigidMotion`,
`SharedFit`, `Uniqueness` and `WeightedAverage`. They compile with
`warningAsError = true`, replay with `leanchecker` and are audited in CI to use
only standard axioms (`propext`, `Classical.choice` and `Quot.sound`). Recent
updates closed mechanical gaps in `RigidMotion` (`discForce_eq_discPull`,
`rigid_isSolution`, `rigid_isSolution_iff`, `rigid_halo_deriv_const`,
`steady_even`, `lagrangian_unique` and `lagrangian_unique_all`). They also
strengthened `SharedFit` with uniqueness (`loss_minimises_iff`), pointwise
decomposition (`answer_eq_sum_pointwise`), the discrete error formula
(`answer_error`) and a counterexample showing that opposite signs do not
guarantee improvement (`opposite_signs_not_sufficient`). After comparing Lean 4
with Isabelle/HOL, Rocq and symbolic checks alone, the project retains Lean 4
with Mathlib (`docs/methods/formal-verification.md`). Automated checks are not
independent peer review. Specialist human review of the Lean statements and
symbolic checks remains open.

## One-dimensional simulations

All simulations in this section evolve isothermal populations in one dimension,
mainly a cold group ($\sigma = 12$ km/s) and a hot group ($\sigma = 25$
km/s). We use two models:

* **Fixed potential.** A static $\mathrm{sech}^2$ disc (surface density
  $53\,M_\odot/\mathrm{pc}^2$, scale height $250$ pc) and a uniform halo
  ($0.0084\,M_\odot/\mathrm{pc}^3$). We trace orbits backwards from
  $(z, v, t)$ to read off the initial distribution without sampling noise.
* **Self-gravitating disc.** The two populations supply the disc’s own gravity
  with equal surface densities inside the same fixed uniform halo. We place
  $400{,}000$ equal-mass particles per population deterministically on an even
  cumulative lattice and evolve them forwards. The stored acceleration field
  is then used to trace orbits backwards.

At $t = 0$, the default disturbance is a $5$ km/s kick: uniform (bending),
breathing ($5\tanh(z / 500\text{ pc})$ km/s) or mixed (half of each). These
kicks are idealised test cases and are not fitted to the Milky Way. We report
accelerations in km/s/Myr ($1\text{ km/s} = 1.0227\text{ pc/Myr}$).

### Fixed-potential reference errors

In the fixed potential, the true pull towards the plane at $400$ pc is
$1.54$ km/s/Myr, of which the halo supplies about $0.19$ km/s/Myr. After a kick,
stars at larger heights take longer to return and wind into a phase spiral
([Antoja et al. (2018)](https://arxiv.org/abs/1804.10196)). While the spiral winds, steady-state estimates oscillate
about the true acceleration (Figure 1).

![Figure 1. Simulated vertical acceleration error against time in the fixed potential at 400 pc for `least_squares`, `jeans_central` and `jeans_raw`, after uniform and breathing 5 km/s kicks. Cold stars (12 km/s) exhibit larger and longer-lived errors than hot stars (25 km/s).](figures/toy_reference.png)

Table 1 summarises the root mean square (RMS) errors at $400$ pc across three
time windows. In every row, the cold population has a larger error than the hot
population. During the first $300$ Myr, the cold error is comparable in size to
the halo acceleration. These simulations omit tilt ([Büdenbender, van de Ven and Watkins (2014)](https://arxiv.org/abs/1407.4808)) and
selection bias, both of which affect hot stars more strongly, so they do not
imply that hot stars are preferable in real surveys.

: Table 1. RMS errors (km/s/Myr) in the fixed potential at 400 pc after a 5 km/s kick. ‘Jeans’ denotes `jeans_central`; ‘Jeans $\langle v^2 \rangle$’ denotes `jeans_raw`. {#tab:fixed-rms}

| Kick | Window (Myr) | LS, cold | LS, hot | Jeans, cold | Jeans, hot | Jeans $\langle v^2 \rangle$, cold | Jeans $\langle v^2 \rangle$, hot |
|---|---|---:|---:|---:|---:|---:|---:|
| Uniform | 0--100 | 0.236 | 0.177 | 0.254 | 0.188 | 0.293 | 0.176 |
| Uniform | 100--300 | 0.181 | 0.074 | 0.266 | 0.068 | 0.215 | 0.071 |
| Uniform | 300--600 | 0.083 | 0.020 | 0.130 | 0.012 | 0.091 | 0.012 |
| Breathing | 0--100 | 0.257 | 0.154 | 0.287 | 0.156 | 0.282 | 0.158 |
| Breathing | 100--300 | 0.144 | 0.034 | 0.162 | 0.028 | 0.154 | 0.028 |
| Breathing | 300--600 | 0.057 | 0.014 | 0.052 | 0.006 | 0.051 | 0.006 |

### Self-gravitating disc catches breathing and misses uniform kicks

In the self-gravitating disc, the true pull at $400$ pc starts at
$1.31$ km/s/Myr. Table 2 and Figure 2 show the RMS errors and cold-minus-hot
differences $100$ to $300$ Myr after each kick, measured at $400$ pc north of
the plane.

![Figure 2. Error against time in the 1D self-gravitating disc at 400 pc north of the plane for `jeans_central`, after uniform, breathing and mixed 5 km/s kicks. After the uniform kick, the cold and hot error curves coincide and their difference remains near zero.](figures/self_gravity_errors.png)

: Table 2. RMS errors and cold-minus-hot differences (km/s/Myr) in the 1D self-gravitating disc at 400 pc north, 100--300 Myr after a 5 km/s kick. The final column averages north and south for the hot population. Run at commit `2a261f4`. {#tab:sg-rms}

| Estimator | Kick | Cold error | Hot error | Cold--hot diff. | Hot error, 2-sided |
|---|---|---:|---:|---:|---:|
| `least_squares` | Uniform | 0.071 | 0.071 | $< 0.001$ | $< 0.001$ |
| `least_squares` | Breathing | 0.156 | 0.048 | 0.136 | 0.048 |
| `least_squares` | Mixed | 0.096 | 0.035 | 0.087 | 0.024 |
| `jeans_central` | Uniform | 0.071 | 0.071 | $< 0.001$ | $< 0.001$ |
| `jeans_central` | Breathing | 0.171 | 0.053 | 0.155 | 0.053 |
| `jeans_central` | Mixed | 0.105 | 0.041 | 0.092 | 0.025 |
| `jeans_raw` | Uniform | 0.187 | 0.087 | 0.120 | 0.034 |
| `jeans_raw` | Breathing | 0.175 | 0.052 | 0.158 | 0.052 |
| `jeans_raw` | Mixed | 0.120 | 0.043 | 0.104 | 0.028 |

Three conclusions follow from Table 2:

* **Uniform kicks are completely missed.** Both `least_squares` and
  `jeans_central` suffer a shared error of $0.071$ km/s/Myr while reporting a
  cold--hot difference below $0.001$ km/s/Myr. Averaging north and south lowers
  the error to below $0.001$ km/s/Myr. The large uniform-kick differences seen
  in the fixed potential are artefacts of omitting self-gravity.
* **Breathing kicks are flagged, but two-sided averaging fails.** The
  cold--hot difference is $0.136$ to $0.158$ km/s/Myr, while the two-sided hot
  error stays at $0.048$ to $0.053$ km/s/Myr. The difference lies close to the
  cold error and well above the hot error, so it serves as a detection signal
  and not as a direct estimate of the error in either population. In an
  optimistic in-sample test, a single linear scaling of the difference reduced
  the hot error by only 4% with self-gravity (21% without).
* **The estimator changes the signal.** Under a uniform kick, `jeans_raw`
  produces a difference of $0.120$ km/s/Myr and leaves a two-sided error of
  $0.034$ km/s/Myr because the disc’s motion enters $\langle v^2 \rangle$.

With no kick, every entry is below $0.001$ km/s/Myr. Numerical convergence
checks pass the pre-set $0.002$ km/s/Myr threshold up to $300$ Myr at the
default settings. They also pass up to $600$ Myr for uniform, breathing and
mixed kicks (largest change $0.00102$ km/s/Myr) when we halve the velocity step
($n_v = 2{,}401$). One earlier lost-script reference figure for the mixed-kick
difference ($0.074$ km/s/Myr) is not reproduced and matches the two-sided cold
error instead. The current model yields $0.087$ north and $0.070$ south.

### Weak breathing, close populations and Banik et al. (2017)

Realistic stellar splits produce weaker differences than the 12 against 25 km/s
toy pair. After a weaker $2$ km/s breathing kick with self-gravity
(`scripts/realistic_breathing.py`), observed breathing gradients span $0.50$ to
$2.00$ km/s/kpc. Each $1$ km/s/kpc corresponds to a 3% to 4% acceleration
error. At $400$ pc ($100$--$300$ Myr, `least_squares`), the RMS population
difference drops from $4.6\%$ for (12, 25) km/s to $1.8\%$ for an age split
(16, 21 km/s) and $2.5\%$ for a chemical split (19, 37 km/s). Across heights
and windows, the difference shrinks by a factor of $1.5$ to $3.4$.

Reproducing the breathing-mode test of [Banik, Widrow and Dodelson (2016)](https://arxiv.org/abs/1608.03338)
(`scripts/banik_figures.py`) shows that their stated perturbation strength
($\epsilon = 0.2$) is about four times too large for their published figures.
Fitting $\epsilon = 0.051$ to their Figure 3 reproduces the hot populations
(35--55 km/s), while the coldest population (20 km/s) damps faster here. At
$100$ Myr, all eight populations (20--55 km/s) sit $7.1\%$ to $9.5\%$ below the
true $K_{1.1}$ and agree within $2.4\%$ of each other. This supports their
main point, that populations can agree closely while all being wrong, at a
different epoch.

### Continuing periodic force

To represent repeated passages past spiral arms, we forced both models
continuously (with no kick) with an antisymmetric breathing force. Its
amplitude was 10% of the asymptotic disc pull ($0.135$ km/s/Myr at $400$ pc),
and its period $P$ ran from $100$ to $600$ Myr. Table 3 covers `least_squares`
in the fixed potential over $300$ to $600$ Myr (initial phase $0^\circ$). It
contrasts error against the *total* acceleration (including the spiral force)
with error against the *smooth* acceleration (excluding it).

: Table 3. RMS errors (km/s/Myr) for `least_squares` in the fixed potential under a continuing 10% periodic force, 300--600 Myr, phase $0^\circ$. ‘Smooth’ excludes the spiral’s own force from the truth. {#tab:forcing}

| Period (Myr) | Height (pc) | Cold error | Hot error | Cold--hot diff. | Cold, smooth | Hot, smooth |
|---:|---:|---:|---:|---:|---:|---:|
| 100 | 400 | 0.077 | 0.051 | 0.050 | 0.151 | 0.143 |
| 100 | 800 | 0.118 | 0.114 | 0.069 | 0.206 | 0.215 |
| 150 | 400 | 0.015 | 0.016 | 0.007 | 0.109 | 0.110 |
| 150 | 800 | 0.049 | 0.037 | 0.040 | 0.137 | 0.135 |
| 300 | 400 | 0.005 | 0.003 | 0.003 | 0.099 | 0.099 |
| 600 | 400 | 0.002 | 0.001 | 0.001 | 0.096 | 0.097 |

At slow forcing periods ($P \ge 150$ Myr), stars nearly track the changing
gravity and errors against the total pull are small. Against the smooth
potential, both populations share an error of $0.096$ to $0.215$ km/s/Myr and
agree closely, because the steady-state estimate absorbs the spiral’s own pull.
How forcing starts also matters. Switching the initial phase to $90^\circ$ (an
abrupt start) raises the cold error at $P = 300$ Myr and $800$ pc from $0.017$
to $0.071$ km/s/Myr. In the self-gravitating disc at $P = 150$ Myr and $800$
pc, the cold and hot errors against the total pull are $0.078$ and $0.051$
km/s/Myr. All continuing-force runs pass the $0.002$ km/s/Myr convergence
check up to $600$ Myr.

### Late-time phase mixing and self-gravity to 1.5 Gyr

We ran the fixed potential to $1{,}500$ Myr with converged settings ($\Delta t =
0.5$ Myr, $\Delta z = 0.5$ pc, $n_v = 9{,}601$) to measure how fast breathing
errors fade through phase mixing. For `jeans_central` after a $5$ km/s
breathing kick, the cold RMS error at $400$ pc drops from $0.023$ ($600$--$900$
Myr) to $0.013$ ($900$--$1{,}200$ Myr) and $0.009$ km/s/Myr ($1{,}200$--$1{,}500$
Myr). Over the same windows, the hot error drops from $0.003$ to $0.001$
km/s/Myr. At $800$ pc, cold errors stay larger at $0.104$, $0.059$ and $0.039$
km/s/Myr. Hot stars mix sooner in this potential. Their local vertical orbital
frequency spread $\sigma_\Omega$ is $2.6$ to $2.9$ times wider than that of
cold stars ($0.00636$ against $0.00242$ rad/Myr at $400$ pc; $0.00330$ against
$0.00115$ rad/Myr at $800$ pc). Their 50 Myr sliding-RMS error envelope also
crosses the 50%, 25% and 10% peak thresholds two to four times earlier.

With self-gravity (`scripts/self_gravity_late.py`), two findings stand out:

* **Late-time errors (600--1,500 Myr) narrowly miss the limit.** In a parameter
  sweep over time step, height step, velocity grid, table spacing and particle
  count, no tested height step or particle count met the $0.002$ km/s/Myr
  limit across $600$--$1{,}500$ Myr. Raising the particle count to $6.4 \times
  10^6$ per population cuts the $1$ pc against $0.25$ pc height-step change
  from $0.0043$ to $0.0019$ km/s/Myr. Particle noise accounts for much of the
  discrepancy, though a residual of about $0.0020$ km/s/Myr at $0.5$ pc
  remains unexplained. One set of finer settings, chosen in advance, was then
  compared with a run twice as fine after three $5$ km/s kicks. All three pass up
  to $1{,}200$ Myr. The breathing kick reaches $0.0026$ km/s/Myr from $1{,}200$ to
  $1{,}500$ Myr, about 5% of the error itself, and the others pass.
* **Self-gravity shifts the apparent spiral winding start by 58 Myr.** Fitting
  the phase-spiral winding age over $300$--$1{,}500$ Myr with frozen gravity
  extrapolates cleanly to $0$ Myr for both populations (growth $1.000$ Myr/Myr).
  With moving self-gravity after a breathing kick, the extrapolated start is
  $-31$ Myr for cold stars and $+27$ Myr for hot stars (converged to under
  $0.1$ Myr). This matches delayed phase mixing in self-gravitating discs
  ([Asano and Antoja (2025)](https://arxiv.org/abs/2510.11801)). Evaluating both populations at the same energies removes
  the offset ($-31$ Myr at cold energies; $25$--$27$ Myr at hot energies),
  confirming contour-sharing theory. After a uniform kick with self-gravity,
  nothing winds. The rigid-body oscillation keeps an undamped RMS error of
  $0.077$ km/s/Myr over a full cycle at every height.

### Single-population velocity test, other losses and full-height fits

We tested three alternative estimator families in one-dimensional simulations
against two-population `jeans_central`:

* **Single-population velocity test (`scripts/velocity_test_table.py`).**
  Comparing fast and slow stars within one population gives zero signal in a
  steady state ($< 0.0001$ km/s/Myr noiseless). Its quoted standard error
  matches mock scatter within 7%. However, it is $1.2$ to $1.6$ times noisier
  than the Jeans estimate from the same stars. At $2{,}500$ stars and $400$ pc,
  $1\sigma$ is $0.092$ km/s/Myr cold and $0.225$ km/s/Myr hot (7% and 15% of
  the pull). A $400$ pc window also introduces a steady-state cold--hot Jeans
  difference of up to $0.083$ km/s/Myr (about 7%) because cold stars sit closer
  to the plane inside the window.
* **Deep Potential’s loss and conditional fits (`scripts/diagnostic_checks.py`).**
  In a single-height, noise-free test of the loss function of
  [Green, Ting and Kamdar (2022)](https://arxiv.org/abs/2205.02244), population weights depend strongly on the regularisation
  parameter $\alpha$. The joint fit was worse than the hot population alone in
  all 24 cases tested. Leaving the spatial density free (a conditional fit)
  multiplies breathing-kick errors by three to six times ($0.225$ hot, $0.446$
  cold at $400$ pc, $100$--$300$ Myr).
* **Full-height parametric fits (200--1,200 pc, `scripts/full_height_table.py`).**
  We tested four estimators against pre-set pass marks on 400 idealised
  one-dimensional mocks (Table 4). No estimator passed all marks, so
  `jeans_central` remains our main estimator. The one-scale isothermal fit
  reaches the smallest random error allowed by its assumptions, but still needs
  about $111{,}000$ high-$\alpha$ stars for 1% precision on the difference.
  That is roughly four times the $25{,}600$ to $30{,}000$ expected outside the
  development slice. It also suffers steady-state biases of $-7.5\%$ (rising
  dispersion) and $-9.5\%$ (cross-population contamination). Under a uniform
  kick with self-gravity, fixed-$z=0$ full-height fits report a spurious $7.6\%$
  to $8.6\%$ difference from the disc’s rigid-body shift (about $235$ pc). The
  wide Jeans strength estimator (`jeans_strength`) now weights north and south
  equally so uniform-kick errors cancel regardless of north--south star-count
  asymmetry.

: Table 4. Summary of pre-set pass marks and precision for full-height estimators (200--1,200 pc) on idealised 1D mocks. All percentages are relative to the true acceleration. {#tab:fullheight}

| Metric | Limit | Fit, 1 scale | Fit, disc+halo | Wide Jeans | Windowed Jeans |
|---|---|---|---|---|---|
| Largest false diff., steady | $1\%$ | **9.5%** | **23%** | **4.9%** | 0.02% |
| Diff. error, $5\times$ first-pass stars | $1\%$ | **2.1%** | **4.7%** | **3.2%** | **12.6%** |
| Smallest breathing signal kept | $50\%$ | **47%** | 76% | **32%** | 100% |
| High-$\alpha$ stars needed for $1\%$ | --- | 111,000 | 571,000 | 268,000 | 3,600,000 |

### Calibration framework for the one-dimensional training design

To calibrate detection rates, false-positive rates and conditional error
envelopes without overfitting, `dualgrav.calibration` defines a deterministic
**153-run one-dimensional catalogue** (**66 training**, **87 held-out**). Runs
are split strictly at the run level with disjoint parameters and random seeds.
**Held-out runs have not been executed.** They stay locked behind a runtime
guard until a dated release fixes the design (issue #168).

We ran only the 66 training runs (`scripts/stage1_training_design.py`, $t \ge
100$ Myr, two-sided averages at $400$ and $800$ pc, giving $8{,}250$ disturbed
and $852$ steady records). They use the numerical settings planned for the
held-out runs. Results at coarser settings had been seen first. Runs in the
fixed potential last 1,500 Myr. Steady and single-kick runs with self-gravity
also last 1,500 Myr, although these settings narrowly miss our limit on
numerical error after 1,200 Myr. Self-gravity runs with a spiral force stop at
600 Myr. Four design findings follow:

* **Receiver operating characteristic (ROC) and conditional upper envelope.**
  For detecting true errors $|e| > 10\%$ with `jeans_central`, the area under
  the ROC curve is $0.985$ for cold errors and $0.886$ for hot errors. When
  populations agree within $X = 2\%$ (83.8% of disturbed training records), 95%
  of cold errors stay below $2.2\%$ and 95% of hot errors stay below $1.4\%$.
  Yet the worst missed error still reaches **28.0% (cold) and 28.7% (hot)**
  from shared errors (Table 5).
* **Decision rules on training runs.** For the primary pair, 16 and 21 km/s,
  subtracting the scaled population difference cuts the RMS error of the best
  single population (19 km/s at 400 pc and 21 km/s at 800 pc) by 0.8% in windows
  of $\pm 200$ pc, against a required 20%. A flag at three standard errors of the
  difference, about 12% with 35,000 stars, detects 26.9% of the 26 single-height
  errors above 10%, against a required 80%. The first rule fails, and the second
  is inconclusive because it needs 30 such errors. Leaving out self-gravity after
  1,200 Myr changes neither verdict. Both the window and the choice at 800 pc
  were fixed after training scores were known. At a single height, and with
  19 km/s at both heights, the reduction was 27.6% in earlier runs at coarser
  settings. Moving to the present settings changed neither verdict. The first rule is judged
  without sampling noise. With the noise of 35,000 stars, the same correction
  increases the RMS error by 6%. The held-out runs will decide.
* **Agreement in windows.** When windowed estimates from 35,000 stars agree
  within 5%, the error of the best single population from disequilibrium is below
  1.7% in 95% of cases, but reaches 24.5% in the worst. Of all cases, 78% agree
  this well, so agreement does little to pick out the good ones.
* **Finite-sample false-positive rate and rare cases.** At $N = 2{,}500$ stars,
  a fixed 5% flagging threshold gives a 53.2% analytical steady-state
  false-positive rate. Thresholds must combine absolute fractions with
  significance ratios (for example $\max(5\%, 3\sigma_{\mathrm{noise}})$). The
  catalogue includes breathing kicks of up to $10$ km/s, but strong cases stay
  rare. Only 14 training records fall in the $5$--$8$ km/s/kpc
  breathing-gradient bin, and 38 hot records exceed $|e| > 10\%$.
* **Baseline population selection.** Combining training disequilibrium RMS with
  illustrative tilt, linear selection and $N = 35{,}000$ sampling noise selects
  **16 to 21 km/s**, depending on the size of the selection error. The total RMS
  is $2.2\%$--$2.8\%$, against $2.4\%$--$5.9\%$ for the 25 km/s reference.
  This is at 400 pc. With the nominal assumptions the rule gives 19 km/s there
  and 21 km/s at 800 pc, for one side of the plane and for the average of both.

: Table 5. Conditional upper envelope of true acceleration errors ($Y_{90}$, $Y_{95}$, $Y_{\max}$) on the 8,250 disturbed 1D training records when `jeans_central` populations agree within $X\%$. **Training split only; held-out runs are locked.** {#tab:stage1-env}

| Agreement cap $X$ | Cases below $X$ | Cold $Y_{90}$ | Cold $Y_{95}$ | Cold $Y_{\max}$ | Hot $Y_{90}$ | Hot $Y_{95}$ | Hot $Y_{\max}$ |
|---|---|---:|---:|---:|---:|---:|---:|
| $2\%$ | 6,915 (83.8%) | 1.7% | 2.2% | 28.0% | 0.8% | 1.4% | 28.7% |
| $5\%$ | 7,699 (93.3%) | 2.7% | 3.8% | 28.0% | 1.0% | 1.8% | 28.7% |
| $10\%$ | 8,022 (97.2%) | 3.5% | 5.6% | 37.2% | 1.2% | 2.0% | 28.7% |
| $15\%$ | 8,129 (98.5%) | 3.8% | 6.6% | 37.2% | 1.2% | 2.2% | 28.7% |

## Independent benchmarks: pulsar timing and literature curves

Because two-population comparisons miss shared errors, independent dynamical
benchmarks are essential. We implemented two checks in the repository.

### Pulsar detectability of shared errors

Pulsar timing measures line-of-sight accelerations from spin and orbital
period derivatives without assuming a steady state (with the unit identity
$1\text{ mm/s/yr} = 1\text{ km/s/Myr}$). `dualgrav.pulsars`
(`scripts/pulsar_detectability.py`) encodes published local constraints from
[Donlon et al. (2024)](https://arxiv.org/abs/2401.15808) (24 binary pulsars within 3 kpc), [Donlon et al. (2025)](https://arxiv.org/abs/2501.03409) (48
pulsars within 3 kpc, $\rho_0 = 0.108 \pm 0.008\text{ (stat)} \pm 0.011\text{
(sys)}\,M_\odot/\mathrm{pc}^3$) and [Donlon, Widrow and Chakrabarti (2025)](https://arxiv.org/abs/2511.15865) (non-parametric
divergence-theorem forecasts for 50 and 1,000 pulsars). Table 6 shows the
smallest fractional shared error each sample can detect.

: Table 6. Minimum detectable fractional shared acceleration error from published pulsar timing constraints (assuming zero Jeans error as an optimistic limit). {#tab:pulsars}

| Constraint | $N$ | Stat $1\sigma$ | Total $1\sigma$ | $3\sigma$ (total) | 80% power (total) |
|---|---:|---:|---:|---:|---:|
| Donlon et al. (2024) $\alpha$ model | 24 | 13.8% | 13.8% | 41.4% | 38.7% |
| Donlon et al. (2025) headline $\rho_0$ | 48 | 7.4% | 12.6% | 37.8% | 35.3% |
| Donlon et al. (2025) isothermal $\rho_0$ | 48 | 6.7% | 6.7% | 20.2% | 18.9% |
| Donlon et al. (2026) divergence (50) | 50 | 10.0% | 10.0% | 30.0% | 28.0% |
| Donlon et al. (2026) divergence (1,000) | 1,000 | 1.0% | 1.0% | 3.0% | 2.8% |

Current pulsar samples can detect a shared symmetric acceleration error at
$3\sigma$ only if it exceeds roughly **35% to 38%** including model-choice
systematics (20% to 22% statistical only). Shared errors of 5% to 10%, the
regime of interest for calibration, lie well below current pulsar sensitivity.
Detecting a 5% shared error at $3\sigma$ requires roughly **1,000 or more**
well-measured pulsars and potential-model systematics below 1%. North--south
bending asymmetries are constrained more tightly ($1\sigma$ of $0.086$ km/s/Myr,
or 5.6% at $400$ pc), but they do not separate symmetric breathing errors from
the true disc potential.

### Literature force-curve check: Li and Widrow (2021)

Using `KuijkenGilmorePotential.from_frequencies`
(`scripts/li_widrow_force_check.py`), we reproduced the vertical force curves
from Tables 2 and 3 of [Li and Widrow (2021)](https://arxiv.org/abs/2101.07080). The full-sample curve matches their
published values at $0.5$, $1.0$ and $1.5$ kpc and midplane density
($0.0666\,M_\odot/\mathrm{pc}^3$ against $0.067^{+0.004}_{-0.003}$). Comparing
their cold and hot fits confirms a $+23.9\%$ difference at $200$ pc and
agreement within $4.2\%$ at $800$ pc. Parameter covariances are unpublished, so
the significance of these curve differences cannot be reconstructed from the
tables alone.

## Exploratory first pass on real stars (development slice)

To test the analysis pipeline before touching the main dataset, we ran a first
pass only inside the pre-defined development slice. This covers Galactic
longitude $l = 60^\circ$ to $120^\circ$, distance along the plane $0.5$ to
$2.0$ kpc and height $200$ to $1{,}200$ pc on both sides of the plane (with the
Sun $20.8$ pc above the plane). We will not use data outside this slice until
all analysis choices are fixed.

Primary red clump stars come from the main catalogue subset (Tier 2) of
[Yu and Chen (2026)](https://arxiv.org/abs/2608.28522) (86% complete and 84% pure on the authors’ test sample). We
cross-matched them with Gaia DR3 astrometry and radial velocities
([Gaia Collaboration et al. (2022)](https://arxiv.org/abs/2208.00211)) and AspGap chemistry ([Li et al. (2023)](https://arxiv.org/abs/2309.14294)). Cuts require
$G_{\mathrm{RVS}} < 13$, parallax error below 10%, renormalised unit weight
error ($\mathrm{RUWE}$) below $1.4$ and a valid radial velocity. We split stars
chemically along $[\alpha/\mathrm{M}] = 0.099 - 0.182[\mathrm{M/H}]$ (for
$-0.55 \le [\mathrm{M/H}] \le +0.05$, level outside), with a $0.05$ dex
exclusion gap. That dividing line was fixed before any real velocities were
downloaded.

The sample passes the basic kinematic checks. Error-deconvolved vertical
dispersions at $\pm 400$ pc are $18.4$--$18.8$ km/s (low-$\alpha$) and
$38.1$--$38.5$ km/s (high-$\alpha$), close to the thin- and thick-disc values
of $19.2$ and $37.0$ km/s reported by [Sun et al. (2025)](https://arxiv.org/abs/2504.18014). Across 400
steady-state mocks matching the real star counts and measurement errors, the
pipeline met all 16 pre-set pass marks. Between 65% and 75% of estimates fell
within one standard error of the truth.

### Windowed Jeans estimates

Figure 3 and Table 7 show the Tier 2 `jeans_central` pulls towards the plane
(negative values point away from the plane). The table lists the original run
(commit `5b937b8`) beside values after fixing a $0.15^\circ$ coordinate-frame
tilt between $b = 0^\circ$ and the Galactic plane.

![Figure 3. Estimated vertical pull towards the plane from low-$\alpha$ and high-$\alpha$ Tier 2 red clump stars in the $l = 60^\circ$--$120^\circ$ development slice using `jeans_central`, beside their difference. Error bars show sampling noise only; counts are not corrected for dust or selection effects.](figures/explain_first_pass.png)

: Table 7. Exploratory Tier 2 `jeans_central` pull towards the plane (km/s/Myr) in the development slice ($l = 60^\circ$--$120^\circ$), before and after the $0.15^\circ$ plane-tilt fix. Uncertainties are sampling noise only. **Not a measurement of Milky Way gravity.** {#tab:first-pass}

| Height (pc) | Low-$\alpha$ $N$ | Low-$\alpha$ pull, before (after) | High-$\alpha$ $N$ | High-$\alpha$ pull, before (after) | Diff., before | Diff., after |
|---:|---:|---:|---:|---:|---:|---:|
| $-800$ | 2,297 | $1.68 \pm 0.23$ ($1.65$) | 855 | $2.99 \pm 0.76$ ($2.90$) | $-1.31 \pm 0.79$ | $-1.24 \pm 0.80$ |
| $-400$ | 15,188 | $1.39 \pm 0.06$ ($1.39$) | 1,274 | $1.14 \pm 0.60$ ($1.12$) | $0.26 \pm 0.61$ | $0.27 \pm 0.61$ |
| $+400$ | 20,059 | $1.46 \pm 0.05$ ($1.45$) | 1,283 | $-0.46 \pm 0.62$ ($-0.41$) | $1.91 \pm 0.62$ | $1.87 \pm 0.62$ |
| $+800$ | 3,483 | $1.61 \pm 0.15$ ($1.63$) | 1,051 | $1.45 \pm 0.74$ ($1.46$) | $0.16 \pm 0.75$ | $0.17 \pm 0.75$ |

These numbers do **not** measure the Milky Way’s gravity. The two populations
agree within $1.7\sigma$ in three windows and disagree by $3.1\sigma$
($3.0\sigma$ after the tilt fix) at $+400$ pc, where the high-$\alpha$ estimate
has the wrong sign. Switching to `jeans_raw` yields similar differences
($-1.39$, $0.25$, $1.95$ and $0.18$ km/s/Myr). The purer subset (Tier 1) shows
the same anomaly at $+400$ pc ($2.67 \pm 0.77$ km/s/Myr). There are eight to
12 times fewer high-$\alpha$ stars than planned. Difference uncertainties
therefore reach $0.61$ to $0.80$ km/s/Myr (40% to 50% of the pull), which is
far too large to detect the few-per-cent disequilibrium signals expected.

### Exploratory count audit: dust and missing spectra

An exploratory audit (`scripts/audit_counts.py`, run after seeing the
first-pass results) traced the unphysical $+400$ pc high-$\alpha$ pull to flat
star counts. In $100$ pc bins moving away from the plane, Tier 2 high-$\alpha$
counts are $313$, $323$, $293$ and $354$. Figure 4 shows the two largest
selection effects uncovered in the slice.

![Figure 4. Left: fraction of parent red clump-region giants possessing a Gaia XP spectrum against height, dropping to 70% in the south while staying at 100% in the north. Right: high-$\alpha$ fraction of Tier 2 stars against local median extinction $A_{K_s}$ in northern and southern height bins.](images/count_audit.png)

* **Dust-dependent high-$\alpha$ loss in the north.** At $200$ to $500$ pc
  north of the plane, high-$\alpha$ stars make up $4.9\%$ to $11.2\%$ of Tier 2
  behind little dust ($A_{K_s} < 0.04$ mag), but only $0.3\%$ to $1.8\%$ behind
  heavy dust ($A_{K_s} > 0.08$ mag). Both AspGap chemistry labels and the Tier
  2 red clump selection contribute. Reweighting dusty cells to the high-$\alpha$
  share of clean cells shifts the Tier 2 $+400$ pc high-$\alpha$ pull from
  $-0.46$ to between $+0.64$ and $+1.38$ km/s/Myr. That cuts the gap from $1.9$
  to between $0.1$ and $0.8$ km/s/Myr, with about $0.6$ km/s/Myr noise. These
  reweighted values are diagnostic only. Tier 1 stays negative ($-0.60$ to
  $-1.27$ km/s/Myr) under the same reweighting.
* **Missing Gaia low-resolution (XP) spectra in the south.** Up to $30\%$ of
  parent giants south of the plane (and $65\%$ to $75\%$ in the worst cells at
  $b < -20^\circ$, $l = 60^\circ$--$100^\circ$) lack a Gaia XP spectrum. Both
  AspGap and the red clump catalogue require that spectrum. Weighting for
  pre-chemistry losses lowers the north-to-south count ratio from $1.35$ to
  $1.21$ (low-$\alpha$) and from $1.14$ to $0.94$ (high-$\alpha$). No single
  mid-plane offset fits all samples at once.

### Velocity errors, Gaia DR4 counts and sample purity

Follow-up audits (`scripts/errors_table.py --real` and
`scripts/purity_table.py`) measured errors, DR4 completeness and chemical
purity inside the same development slice:

* **Velocity errors are negligible.** In Gaia DR3, RMS vertical velocity errors
  are $0.37$ to $0.89$ km/s (low-$\alpha$) and $0.58$ to $1.27$ km/s
  (high-$\alpha$), driven mostly by parallax uncertainty (74% to 97% of the
  variance). They produce a false population difference below $0.04\%$ in every
  window. In Gaia DR4, RMS errors drop by a factor of $1.7$ to $2.2$ (largest
  false difference $0.17\%$ for the 12 and 25 km/s pair at $-800$ pc).
* **Gaia DR4 adds almost no stars inside this volume.** Raising the limit from
  $G_{\mathrm{RVS}} = 13$ to $14$ increases red clump candidates in the volume
  only from $62{,}769$ to $62{,}896$ (Tier 2 members: $40{,}743$ to $40{,}789$).
  More stars must come from a larger volume or wider tracer classes.
* **Third population split fails at $\pm 800$ pc.** Splitting low-$\alpha$
  stars at the median $[\alpha/\mathrm{M}]$ distance from the dividing line
  yields distinct dispersions at $\pm 400$ pc ($15.6$ against $20.8$ km/s south;
  $16.1$ against $21.5$ km/s north). It fails at $\pm 800$ pc, where the two
  halves have nearly identical dispersions and small counts. A $\sigma^2$
  selection fit with one population to spare is usable at $\pm 400$ pc only.
* **Cross-population contamination and red clump purity.** Against APOGEE
  labels ($854$ low-$\alpha$ and $211$ high-$\alpha$ Tier 2 stars), $1.5 \pm
  0.4\%$ of low-$\alpha$ and $4.7 \pm 1.5\%$ of high-$\alpha$ stars fall in the
  opposite population. This is a best case, because AspGap was trained on
  APOGEE and dusty cells had only one high-$\alpha$ APOGEE star. Gravity-based
  checks ([Bovy et al. (2014)](https://arxiv.org/abs/1405.1032)) classify 96% to 98% of low-$\alpha$ and 87% to 91%
  of high-$\alpha$ Tier 2 stars as red clump giants, with $2.1\%$ to $3.8\%$ of
  low-$\alpha$ stars (and no high-$\alpha$ stars) younger than $1.3$ Gyr.
* **Tier 1 against Tier 2 dispersion gap.** Low-$\alpha$ stars in Tier 1 are
  hotter than Tier 2-only stars at $\pm 400$ pc ($21.4$--$22.4$ against
  $16.7$--$17.5$ km/s). Reweighting to match $[\mathrm{M/H}]$,
  $[\alpha/\mathrm{M}]$ and height removes the gap in three of four windows,
  leaving $2.0$ km/s ($4.9\sigma$) at $+400$ pc behind heavier dust.

### Omitted three-dimensional effects and parallax smearing

Three further systematics sit well below the current sampling noise in the
slice, yet are as large as the target few-per-cent disequilibrium signals:

* **Velocity-ellipsoid tilt.** Adding the tilt term raises the low-$\alpha$
  pull by $0.8\%$ to $2.8\%$ ($0.012$ to $0.050$ km/s/Myr). For high-$\alpha$
  stars, the shift spans $-1.6\%$ to $+9.5\%$ with uncertainties near $3\%$.
* **Differing mean Galactocentric radii.** Low-$\alpha$ stars in the slice sit
  $86$ to $254$ pc farther from the Galactic centre than high-$\alpha$ stars.
  Modelling disc and halo radial gradients separately ([McMillan (2016)](https://arxiv.org/abs/1608.00971)), this
  offset alone produces a low-$\alpha$ minus high-$\alpha$ difference of
  $-0.046$ to $-0.129$ km/s/Myr ($-3.1\%$ to $-8.8\%$ of the pull). That has
  the opposite sign to the $+400$ pc anomaly. Reweighting low-$\alpha$ stars to
  match the high-$\alpha$ radius distribution cuts the offset to $\le 1.9$ pc
  and keeps 72% to 95% of the effective low-$\alpha$ sample.
* **Inverse-parallax smearing.** Distances use $1/\varpi$ without a Bayesian
  prior ([Luri et al. (2018)](https://arxiv.org/abs/1804.09376)). Follow-up mocks (`scripts/parallax_smearing_table.py`,
  40 repeats of $300{,}000$ stars, `jeans_central`) test the effect. At 10%
  fractional parallax error with the 10% cut applied, pulls are biased low by
  $3.5\%$--$6.2\%$ (low-$\alpha$) and $7.4\%$--$10.8\%$ (high-$\alpha$). That
  creates a false low-$\alpha$ minus high-$\alpha$ difference of $+1.8\%$ to
  $+4.9\%$. For a fixed $0.05$ mas error reaching 10% at $2$ kpc, the
  three-dimensional cut trims distant high-$|z|$ stars preferentially, biasing
  pulls upward by $3\%$--$10\%$ (low-$\alpha$) and $15\%$--$35\%$
  (high-$\alpha$). Correlated astrometric errors were tested separately and
  changed no estimate by more than $0.0001$ km/s/Myr. We have not yet added
  Gaia DR3 selection modelling ([Cantat-Gaudin et al. (2022)](https://arxiv.org/abs/2208.09335)).

## Limitations, transparency and next steps

This working draft (v0.2) does **not** establish any measurement of the Milky
Way’s vertical gravity, dark matter density or disequilibrium amplitude. Its
main limitations are:

* **One-dimensional idealised models.** The simulations omit radial-vertical
  coupling (tilt), azimuthal structure, three-dimensional spiral-arm gravity, a
  responsive dark matter halo and star formation after a disturbance. Exact
  rigid-body cancellation of uniform kicks requires one dimension and a uniform
  halo.
* **Open simulation and calibration steps.** Self-gravity results
  from $1{,}200$ to $1{,}500$ Myr miss our limit on numerical error after a
  breathing kick. The 87 one-dimensional held-out runs stay locked until a dated
  release fixes the design (issue #168). Three-dimensional held-out simulations
  have not yet been run.
* **Incomplete verification review.** Formal Lean 4 proofs and SymPy checks
  pass automated CI, but an independent domain specialist has not yet reviewed
  them (issues #96 and #139). Literature checks of Amirov, A. Kh. (2001) and
  Neshchadim, M. V. (2008) (see [prior work](project/prior-work.md)) against the
  uniqueness proof remain open (issue #160).
* **Real-star systematics and statistical power.** Dust-dependent high-$\alpha$
  loss, missing southern XP spectra, parallax-inversion bias and differing mean
  radii dominate or rival the target signal. High-$\alpha$ red clump counts in
  the current volume are too small to reach 1% precision even across the full
  sky or in Gaia DR4 (issue #119).

Next steps are tracked in GitHub issues. They include human sign-off on the
calibration checklist (#168) to unlock the held-out runs, specialist review of the formal proofs (#96 and
#139), extending the calibration to three-dimensional simulations, and testing
higher-density Gaia DR4 tracers and non-isothermal full-height models (#119).
The analysis of real Gaia DR3 and DR4 data runs in parallel with the simulation
calibration, and will form part of the same paper. It covers dust and selection
modelling, null tests 1 and 2, and the causes of published disagreements. Runs
outside the development slice start only once the analysis choices are locked.

### Use of AI and reproducibility

AI tools, mainly Anthropic’s Claude and Google Antigravity, helped with code,
tests, formal proofs, documentation and this manuscript. AI tools are not
listed as authors. The maintainer, Joe Salvador Thornhill Heffer, is
responsible for all content in the repository and manuscript. AI assistance is
not independent review, and these results have not been peer reviewed.

All source code, tests, formal proofs and documentation for this write-up live
at [github.com/Joe-Heffer/dualgrav](https://github.com/Joe-Heffer/dualgrav).
From the repository root, `uv run --locked --group docs mkdocs build --strict`
regenerates the simulated figures and builds this documentation site.

## References

* An et al. (2021). *Charting Galactic Accelerations: When and How to Extract a Unique Potential from the Distribution Function*. [arXiv:2106.05981](https://arxiv.org/abs/2106.05981).
* Antoja et al. (2018). *A dynamically young and perturbed Milky Way disk*. [arXiv:1804.10196](https://arxiv.org/abs/1804.10196).
* Asano and Antoja (2025). *Delayed phase mixing in the self-gravitating Galactic disc*. [arXiv:2510.11801](https://arxiv.org/abs/2510.11801).
* Banik, Widrow and Dodelson (2016). *Galactoseismology and the Local Density of Dark Matter*. [arXiv:1608.03338](https://arxiv.org/abs/1608.03338).
* Bovy and Rix (2013). *A direct dynamical measurement of the Milky Way's disk surface density profile, disk scale length, and dark matter profile at 4 kpc &lt; R &lt; 9 kpc*. [arXiv:1309.0809](https://arxiv.org/abs/1309.0809).
* Bovy et al. (2014). *The APOGEE red-clump catalog: Precise distances, velocities, and high-resolution elemental abundances over a large area of the Milky Way's disk*. [arXiv:1405.1032](https://arxiv.org/abs/1405.1032).
* Büdenbender, van de Ven and Watkins (2014). *The tilt of the velocity ellipsoid in the Milky Way disk*. [arXiv:1407.4808](https://arxiv.org/abs/1407.4808).
* Cantat-Gaudin et al. (2022). *An empirical model of the Gaia DR3 selection function*. [arXiv:2208.09335](https://arxiv.org/abs/2208.09335).
* de Salas and Widmark (2020). *Dark matter local density determination: recent observations and future prospects*. [arXiv:2012.11477](https://arxiv.org/abs/2012.11477).
* Donlon et al. (2024). *Galactic Structure From Binary Pulsar Accelerations: Beyond Smooth Models*. [arXiv:2401.15808](https://arxiv.org/abs/2401.15808).
* Donlon et al. (2025). *Empirical Modeling of Magnetic Braking in Millisecond Pulsars to Measure the Local Dark Matter Density and Effects of Orbiting Satellite Galaxies*. [arXiv:2501.03409](https://arxiv.org/abs/2501.03409).
* Donlon, Widrow and Chakrabarti (2025). *Mean Mass Density near the Sun from the Divergence Theorem and Pulsar Accelerations*. [arXiv:2511.15865](https://arxiv.org/abs/2511.15865).
* Gaia Collaboration et al. (2022). *Gaia Data Release 3: Summary of the content and survey properties*. [arXiv:2208.00211](https://arxiv.org/abs/2208.00211).
* Green, Ting and Kamdar (2022). *Deep Potential: Recovering the gravitational potential from a snapshot of phase space*. [arXiv:2205.02244](https://arxiv.org/abs/2205.02244).
* Haines et al. (2019). *Implications of a time-varying Galactic potential for determinations of the dynamical surface density*. [arXiv:1903.00607](https://arxiv.org/abs/1903.00607).
* Li and Widrow (2021). *The Stellar Distribution Function and Local Vertical Potential from Gaia DR2*. [arXiv:2101.07080](https://arxiv.org/abs/2101.07080).
* Li et al. (2023). *AspGap: Augmented Stellar Parameters and Abundances for 23 million RGB stars from Gaia XP low-resolution spectra*. [arXiv:2309.14294](https://arxiv.org/abs/2309.14294).
* Luri et al. (2018). *Gaia Data Release 2: using Gaia parallaxes*. [arXiv:1804.09376](https://arxiv.org/abs/1804.09376).
* McMillan (2016). *The mass distribution and gravitational potential of the Milky Way*. [arXiv:1608.00971](https://arxiv.org/abs/1608.00971).
* Read (2014). *The Local Dark Matter Density*. [arXiv:1404.1938](https://arxiv.org/abs/1404.1938).
* Schutz et al. (2017). *Constraining a Thin Dark Matter Disk with Gaia*. [arXiv:1711.03103](https://arxiv.org/abs/1711.03103).
* Sivertsson et al. (2017). *The Local Dark Matter Density from SDSS-SEGUE G-dwarfs*. [arXiv:1708.07836](https://arxiv.org/abs/1708.07836).
* Sivertsson et al. (2022). *Estimating the local dark matter density in a non-axisymmetric wobbling disc*. [arXiv:2201.01822](https://arxiv.org/abs/2201.01822).
* Sun et al. (2025). *The Kinematic Signature of the Warp and Waves in the Milky Way Disk*. [arXiv:2504.18014](https://arxiv.org/abs/2504.18014).
* Widrow et al. (2014). *Bending and Breathing Modes of the Galactic Disk*. [arXiv:1404.4069](https://arxiv.org/abs/1404.4069).
* Yu and Chen (2026). *An All-Sky Catalog of 6.5 Million Primary Red Clump Stars from Gaia DR3 XP Spectra*. [arXiv:2608.28522](https://arxiv.org/abs/2608.28522).
