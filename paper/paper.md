# Introduction

We cannot see dark matter directly, but we can measure how stars move near the
Sun. Stars bob up and down through the Galactic disc, and their vertical
positions and velocities measure the gravitational pull towards the plane.
Subtracting the gravity of visible stars and gas leaves an estimate of the
local dark matter density [@arXiv:1404.1938; @arXiv:2012.11477].

Most dynamical estimates assume that the stellar distribution is in a steady
state [@arXiv:2012.11477]. Observations from Gaia show that this assumption
does not hold. Stars in the Solar neighbourhood form a spiral in height and
vertical velocity, which indicates an ongoing disturbance [@arXiv:1804.10196;
@arXiv:2208.00211]. A steady-state method interprets part of that motion as
gravity. In simulated disturbed discs, the resulting bias varies with position
and disturbance type [@arXiv:1903.00607; @arXiv:2201.01822].

All stars at the same location feel the same gravitational acceleration.
Following multiple-population mass modelling [@arXiv:1309.0809],
@arXiv:1608.03338 proposed comparing different stellar populations—a cold
group with small vertical velocities and a hot group with larger ones—to reveal
disequilibrium. If two populations agree, the estimate is often treated as
more reliable [@arXiv:1711.03103]. Published comparisons, however, are hard
to interpret because velocity-ellipsoid tilt, selection effects, and
disequilibrium all enter the difference [@arXiv:1407.4808; @arXiv:1708.07836].
Crucially, @arXiv:1608.03338 also showed that populations can share a common
error and agree closely on the wrong acceleration.

This working draft (v0.2) collects the current results of the `dualgrav`
project. The research question is:

> When stellar populations disagree about the Milky Way's gravity, how much of
> the disagreement is caused by disequilibrium, and how much of the true error
> does it miss?

This draft updates v0.1 to incorporate the full Stage 0 foundations and
Stage 1 preparation now completed in the repository: analytic error formulae
and Lean 4 formal proofs, disturbance-class uniqueness diagnostics,
one-dimensional fixed-potential and self-gravitating simulations out to 1.5
Gyr, the single-population velocity test and alternative losses, the locked
1D Stage 1 training/held-out calibration design (training split only),
independent pulsar-timing detectability bounds, and exploratory pipeline,
purity, and velocity-error audits on Gaia DR3, Gaia DR4, and APOGEE data
inside the restricted development slice. It does **not** measure the Milky
Way's gravity or the local dark matter density.

# Theory and Verification

In one dimension, a collisionless population of stars with phase-space density
$f(z, v, t)$ obeys the Boltzmann equation:
$$
\frac{\partial f}{\partial t} + v\,\frac{\partial f}{\partial z}
  + a(z, t)\,\frac{\partial f}{\partial v} = 0,
$$
where $z$ is height above the plane, $v$ is vertical velocity, and $a$ is the
vertical acceleration. A single survey snapshot provides the spatial and
velocity gradients, not $\partial f/\partial t$. Setting $\partial f/\partial t
= 0$ yields the pointwise steady-state estimate
$$
a_{\mathrm{est}}(z, v) = -v\,\frac{\partial f/\partial z}{\partial f/\partial v}.
$$
In a true steady state, $a_{\mathrm{est}}$ is independent of $v$ at fixed $z$.
Any variation with $v$ signals disequilibrium, unmodelled selection, or method
error.

## Exact Estimator Error Formulae

Estimators average the phase-space constraint over velocity to produce one
acceleration per height. Let $\nu$ be the number density, $u$ the mean vertical
velocity, and $\sigma$ the vertical velocity dispersion. The error is defined
throughout as the estimated minus the true acceleration.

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

Because the error depends on both the estimator and the population, populations
must always be compared using the same estimator. Every result below names the
estimator used.

## Rigid Motion, Contour Sharing, and Uniqueness

Two theoretical results govern what a two-population comparison can catch.

First, consider a one-dimensional self-gravitating disc embedded in a static,
uniform-density halo. If the disc starts in equilibrium and receives a uniform
velocity kick (a bending disturbance), it moves through the halo as a rigid
body with $\partial u/\partial z = 0$. Every population has the same
$\partial u/\partial t$. Consequently, `jeans_central` and `least_squares` give
the exact same error for every population, and the population difference is
identically zero. By contrast, `jeans_raw` depends on $\partial \ln \nu /
\partial t$, which differs across populations with different scale heights, so
it reports a spurious population difference caused by the estimator itself.
Because true vertical gravity reverses sign across $z = 0$ whereas a uniform
rigid-body error does not, averaging the north and south sides cancels the
error even with a single population. A breathing mode reverses sign like
gravity, so two-sided averaging does not remove it [@arXiv:1404.4069].

Second, if several populations begin as functions of the same vertical energy
and experience the same acceleration field, each remains a function of the same
distorted phase-space quantity $Q(z, v, t)$. Where $\partial f_k/\partial v \neq
0$, their pointwise estimates $a_{\mathrm{est}}(z, v)$ coincide exactly, with
or without self-gravity. Differences between populations then arise solely from
how each weights velocity. Extending the single-population uniqueness analysis
of @arXiv:2106.05981, if the time derivatives $g_k = \partial f_k/\partial t$
are constrained to a linear class $G$, the acceleration is unique if and only if
no non-zero function $b(z, v)$ satisfies $(b\,\partial f_1/\partial v, \ldots,
b\,\partial f_K/\partial v) \in G$. When populations share contours in $Q$,
changing $\partial Q/\partial t$ absorbs any shift in $a$ for any number of
populations. Likewise, a pointwise shared-potential least-squares fit is a
weighted average of the single-population estimates, so its error can be
smaller than every individual error only when at least two populations have
errors of opposite sign—and opposite signs alone are not sufficient to guarantee
an improvement.

## Disturbance Classes and False-Acceleration Absorption

To evaluate whether a disturbance model can hide a potential error in practice
(hypothesis H3), `dualgrav.jointtest` quantifies the **false-acceleration
absorption fraction**:
$$
A(b; G) = \frac{\lVert \Pi_G y \rVert_W^2}{\lVert y \rVert_W^2} \in [0, 1],
\qquad y = (b\,\partial_v f_1, \dots, b\,\partial_v f_K),
$$
where $\Pi_G$ is the weighted orthogonal projection onto $G$. An absorption of
100% means a disturbance in $G$ mimics the false acceleration $b(z)$ exactly.

Five candidate disturbance classes were tested (`scripts/h3_joint_test.py`):

* **Shared-contour class (C1).** Absorbs 100% of any $b(z)$ regardless of the
  number of populations.
* **Parity-restricted class (C2).** Pure bending ($G_{\mathrm{odd}}$) absorbs
  0% of symmetric halo or disc errors ($b(-z) = -b(z)$) and 100% of constant
  bending offsets; pure breathing ($G_{\mathrm{even}}$) absorbs 100% of
  symmetric errors.
* **Polynomial-Hermite velocity basis (C3a).** Including the first Hermite mode
  ($n = 1$) freely per population absorbs 100% of $b(z) \propto z$; sharing
  coefficients still absorbs 96.6%. Restricting to $n \ge 2$ passes algebraically
  (59.8% unweighted $L^2$ absorption) but cannot represent the main Jeans error
  $-\partial u/\partial t$.
* **Shared-parameter linearised response subspace (C3b, proposed H3 class).**
  Constructed from SVD modes of multi-population kick responses with amplitudes
  shared across populations. In the fixed potential (18 snapshots, $M = 12$
  modes), adding the hot population cuts absorption from 65.4% to 4.15% for
  $b(z) \propto z$ and from 69.0% to 1.38% for $b(z) \propto \tanh(z/h)$. In a
  6-snapshot self-gravitating check (breathing and mixed kicks over 100–300
  Myr), two-population absorption at $M = 6$ is 18.9% (still passing Theorem 1).
* **Nonlinear winding spiral (C4).** Not linear, so Theorem 1 does not apply
  globally; locally, the 2D tangent space of a breathing kick at 200 Myr absorbs
  0.15% of $b(z) \propto z$.

These absorption tests use noiseless 1D densities and unweighted $L^2$
projections; finite Gaia star counts and Poisson $1/f$ weighting remain to be
tested in Stage 4.

## Selection Bias and Three-Dimensional Terms

If a survey misses stars as a function of height alone and the model omits that
selection function, `jeans_central` suffers a false acceleration of
$$
a_{\mathrm{sel}} \approx \sigma^2\,\frac{\partial}{\partial z}
  \ln \frac{S_{\mathrm{true}}}{S_{\mathrm{model}}},
$$
where $S$ is the observed fraction. Because this scales as $\sigma^2$, the same
selection error biases a hot population much more than a cold one and can mimic
disequilibrium.

In three dimensions, cylindrical coordinates introduce additional terms. Under
axisymmetry with zero mean radial and vertical motion and exponential radial
profiles in number density (scale length $h_\nu$) and covariance $C = \langle
v_R v_z \rangle$ (scale length $h_C$), omitting velocity-ellipsoid tilt shifts
the Jeans estimate by
$$
\Delta a_{\mathrm{tilt}}
  = -C\left(\frac{1}{R} - \frac{1}{h_\nu} - \frac{1}{h_C}\right),
$$
where $R$ is Galactocentric radius. Non-axisymmetry adds radial and azimuthal
advection terms; for reference, a 1 km/s per kpc azimuthal gradient with a
30 km/s azimuthal velocity offset produces an error scale near 0.03 km/s/Myr.

## Automated Verification Status

The continuous equations, estimator error formulae, rigid-body solution,
uniqueness test, shared-potential weighted-average theorem, and selection and
tilt terms are checked with SymPy symbolic tests in `tests/test_symbolic.py`.
Every symbolic test includes a deliberately false variant that must fail.
Property-based tests in `tests/test_properties.py` check scaling, symmetry,
time reversibility, and Gauss's law on generated inputs.

Core theorems are formally verified in Lean 4 with Mathlib across six modules
under `lean/Dualgrav/` (`BreathingMoments`, `ErrorFormulae`, `RigidMotion`,
`SharedFit`, `Uniqueness`, and `WeightedAverage`), compiled with
`warningAsError = true`, replayed with `leanchecker`, and audited in CI to use
only standard axioms (`propext`, `Classical.choice`, `Quot.sound`). Recent
updates closed mechanical gaps in `RigidMotion` (`discForce_eq_discPull`,
`rigid_isSolution`, `rigid_isSolution_iff`, `rigid_halo_deriv_const`,
`steady_even`, `lagrangian_unique`, `lagrangian_unique_all`) and strengthened
`SharedFit` with uniqueness (`loss_minimises_iff`), pointwise decomposition
(`answer_eq_sum_pointwise`), the discrete error formula (`answer_error`), and a
counterexample showing opposite signs do not guarantee improvement
(`opposite_signs_not_sufficient`). Following a formal comparison against
Isabelle/HOL, Rocq, and symbolic checks alone, the project retains Lean 4 with
Mathlib (`docs/methods/formal-verification.md`). These automated checks are not
independent peer review: specialist human review of the Lean statements and
symbolic checks remains open.

# One-Dimensional Simulations

All simulations in this section evolve isothermal populations in one dimension,
principally a cold group ($\sigma = 12$ km/s) and a hot group ($\sigma = 25$
km/s). Two models are used:

* **Fixed potential (Model 1).** A static $\mathrm{sech}^2$ disc (surface
  density $53\,M_\odot/\mathrm{pc}^2$, scale height $250$ pc) and a uniform
  halo ($0.0084\,M_\odot/\mathrm{pc}^3$). Orbits are traced backwards from
  $(z, v, t)$ to read off the initial distribution without sampling noise.
* **Self-gravitating disc (Model 2).** The two populations supply the disc's
  own gravity with equal surface densities inside the same fixed uniform halo.
  $400{,}000$ equal-mass particles per population are placed deterministically
  on an even cumulative lattice and evolved forwards; the stored acceleration
  field is then used to trace orbits backwards.

At $t = 0$, the default disturbance is a $5$ km/s kick: uniform (bending),
breathing ($5\tanh(z / 500\text{ pc})$ km/s), or mixed (half of each). These
kicks are idealised test cases and are not fitted to the Milky Way.
Accelerations are reported in km/s/Myr ($1\text{ km/s} = 1.0227\text{ pc/Myr}$).

## Fixed-Potential Reference Errors

In the fixed potential, the true pull towards the plane at $400$ pc is
$1.54$ km/s/Myr, of which the halo supplies about $0.19$ km/s/Myr. After a kick,
stars at larger heights take longer to return and wind into a phase spiral
[@arXiv:1804.10196]. While the spiral winds, steady-state estimates oscillate
about the true acceleration (Figure 1).

![Figure 1. Simulated vertical acceleration error against time in the fixed potential at 400 pc for `least_squares`, `jeans_central`, and `jeans_raw`, after uniform and breathing 5 km/s kicks. Cold stars (12 km/s) exhibit larger and longer-lived errors than hot stars (25 km/s).](figures/toy_reference.png){#fig:toy-ref width=95%}

Table 1 summarises the RMS errors at $400$ pc across three time windows. In
every row, the cold population has a larger error than the hot population.
During the first $300$ Myr, the cold error is comparable in size to the halo
acceleration. However, these simulations omit tilt [@arXiv:1407.4808] and
selection bias, both of which affect hot stars more strongly, so they do not
imply that hot stars are preferable in real surveys.

: Table 1. RMS errors (km/s/Myr) in the fixed potential at 400 pc after a 5 km/s kick. "Jeans" denotes `jeans_central`; "Jeans $\langle v^2 \rangle$" denotes `jeans_raw`. {#tab:fixed-rms}

| Kick | Window (Myr) | LS, cold | LS, hot | Jeans, cold | Jeans, hot | Jeans $\langle v^2 \rangle$, cold | Jeans $\langle v^2 \rangle$, hot |
|---|---|---:|---:|---:|---:|---:|---:|
| Uniform | 0--100 | 0.236 | 0.177 | 0.254 | 0.188 | 0.293 | 0.176 |
| Uniform | 100--300 | 0.181 | 0.074 | 0.266 | 0.068 | 0.215 | 0.071 |
| Uniform | 300--600 | 0.083 | 0.020 | 0.130 | 0.012 | 0.091 | 0.012 |
| Breathing | 0--100 | 0.257 | 0.154 | 0.287 | 0.156 | 0.282 | 0.158 |
| Breathing | 100--300 | 0.144 | 0.034 | 0.162 | 0.028 | 0.154 | 0.028 |
| Breathing | 300--600 | 0.057 | 0.014 | 0.052 | 0.006 | 0.051 | 0.006 |

## Self-Gravitating Disc: What the Comparison Catches and Misses

In the self-gravitating disc, the true pull at $400$ pc starts at
$1.31$ km/s/Myr. Table 2 and Figure 2 show the RMS errors and cold-minus-hot
differences $100$ to $300$ Myr after each kick, measured at $400$ pc north of
the plane.

![Figure 2. Error against time in the 1D self-gravitating disc at 400 pc north of the plane for `jeans_central`, after uniform, breathing, and mixed 5 km/s kicks. After the uniform kick, the cold and hot error curves coincide and their difference remains near zero.](figures/self_gravity_errors.png){#fig:sg-errors width=95%}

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

Three conclusions follow directly from Table 2:

* **Uniform kicks are completely missed.** Both `least_squares` and
  `jeans_central` suffer a shared error of $0.071$ km/s/Myr while reporting a
  cold--hot difference below $0.001$ km/s/Myr. Averaging north and south lowers
  the error to below $0.001$ km/s/Myr. The large uniform-kick differences seen
  in the fixed potential are artefacts of omitting self-gravity.
* **Breathing kicks are flagged, but two-sided averaging fails.** The
  cold--hot difference is $0.136$ to $0.158$ km/s/Myr, while the two-sided hot
  error remains unchanged at $0.048$ to $0.053$ km/s/Myr. Note that the
  difference lies close to the cold error and well above the hot error, so it
  is a detection signal rather than a direct estimate of the error in either
  population. In an optimistic in-sample test, a single linear scaling of the
  difference reduced the hot error by only 4% with self-gravity (21% without).
* **The estimator changes the signal.** Under a uniform kick, `jeans_raw`
  produces a difference of $0.120$ km/s/Myr and leaves a two-sided error of
  $0.034$ km/s/Myr because the disc's motion enters $\langle v^2 \rangle$.

With no kick, every entry is below $0.001$ km/s/Myr. Numerical convergence
checks pass the pre-set $0.002$ km/s/Myr threshold up to $300$ Myr at the
default settings and up to $600$ Myr (for uniform, breathing, and mixed kicks,
largest change $0.00102$ km/s/Myr) when the velocity step is halved
($n_v = 2{,}401$). One earlier lost-script reference figure for the mixed-kick
difference ($0.074$ km/s/Myr) is not reproduced and matches the two-sided cold
error instead; the current model yields $0.087$ north and $0.070$ south.

## Weak Breathing, Close Populations, and Banik et al. (2017)

Realistic stellar splits produce weaker differences than the 12 vs 25 km/s toy
pair. After a weaker $2$ km/s breathing kick with self-gravity
(`scripts/realistic_breathing.py`), observed breathing gradients span $0.50$ to
$2.00$ km/s/kpc, and each $1$ km/s/kpc corresponds to a $3$ to $4\%$
acceleration error. At $400$ pc ($100$--$300$ Myr, `least_squares`), the RMS
population difference drops from $4.6\%$ for (12, 25) km/s to $1.8\%$ for an
age split (16, 21 km/s) and $2.5\%$ for a chemical split (19, 37 km/s)—a
reduction by a factor of $1.5$ to $3.4$ across heights and windows.

Reproducing the breathing-mode test of @arXiv:1608.03338
(`scripts/banik_figures.py`) shows that their stated perturbation strength
($\epsilon = 0.2$) is about four times too large for their published figures.
Fitting $\epsilon = 0.051$ to their Figure 3 reproduces the hot populations
(35--55 km/s) while the coldest population (20 km/s) damps faster here.
Crucially, at $100$ Myr all eight populations (20--55 km/s) sit $7.1\%$ to
$9.5\%$ below the true $K_{1.1}$ and agree within $2.4\%$ of each other,
supporting their main point—that populations can agree closely while all being
wrong—at a different epoch.

## Continuing Periodic Force

To represent repeated passages past spiral arms, both models were also forced
continuously (with no kick) by an antisymmetric breathing force of amplitude
10% of the asymptotic disc pull ($0.135$ km/s/Myr at $400$ pc) and period $P$
from $100$ to $600$ Myr. For `least_squares` in the fixed potential over $300$
to $600$ Myr (initial phase $0^\circ$), Table 3 contrasts error against the
*total* acceleration (including the spiral force) and error against the *smooth*
acceleration (excluding it).

: Table 3. RMS errors (km/s/Myr) for `least_squares` in the fixed potential under a continuing 10% periodic force, 300--600 Myr, phase $0^\circ$. "Smooth" excludes the spiral's own force from the truth. {#tab:forcing}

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
potential, however, both populations share an error of $0.096$ to $0.215$
km/s/Myr and agree closely, because the steady-state estimate absorbs the
spiral's own pull. The start of forcing also matters: switching the initial
phase to $90^\circ$ (an abrupt start) raises the cold error at $P = 300$ Myr
and $800$ pc from $0.017$ to $0.071$ km/s/Myr. In the self-gravitating disc at
$P = 150$ Myr and $800$ pc, the cold and hot errors against the total pull are
$0.078$ and $0.051$ km/s/Myr. All continuing-force runs pass the $0.002$
km/s/Myr convergence check up to $600$ Myr.

## Late-Time Phase Mixing and Self-Gravity to 1.5 Gyr

Running the fixed potential to $1{,}500$ Myr with converged settings
($\Delta t = 0.5$ Myr, $\Delta z = 0.5$ pc, $n_v = 9{,}601$) quantifies how
rapidly breathing errors fade through phase mixing. For `jeans_central` after
a $5$ km/s breathing kick, the cold RMS error drops at $400$ pc from $0.023$
($600$--$900$ Myr) to $0.013$ ($900$--$1{,}200$ Myr) and $0.009$ km/s/Myr
($1{,}200$--$1{,}500$ Myr), while the hot error drops from $0.003$ to $0.001$
km/s/Myr. At $800$ pc, cold errors remain larger: $0.104$, $0.059$, and
$0.039$ km/s/Myr across the same three windows. Hot stars mix sooner in this
potential: their local vertical orbital frequency spread $\sigma_\Omega$ is
$2.6$ to $2.9$ times wider than that of cold stars ($0.00636$ vs $0.00242$
rad/Myr at $400$ pc; $0.00330$ vs $0.00115$ rad/Myr at $800$ pc), and their
50 Myr sliding-RMS error envelope crosses the 50%, 25%, and 10% peak thresholds
$2$ to $4$ times earlier.

With self-gravity (`scripts/self_gravity_late.py`), two new findings emerge:

* **Late-time error convergence (600--1,500 Myr) remains open.** In a parameter
  sweep over time step, height step, velocity grid, table spacing, and particle
  count, no tested height step or particle count met the $0.002$ km/s/Myr
  limit across $600$--$1{,}500$ Myr. Raising the particle count to $6.4 \times
  10^6$ per population cuts the $1$ pc vs $0.25$ pc height-step change from
  $0.0043$ to $0.0019$ km/s/Myr, showing that particle noise accounts for much
  of the discrepancy, though a $\sim 0.0020$ km/s/Myr residual at $0.5$ pc
  remains unexplained (issue #93).
* **Self-gravity shifts the apparent spiral winding start by 58 Myr.** Fitting
  the phase-spiral winding age over $300$--$1{,}500$ Myr shows that with frozen
  gravity both populations extrapolate cleanly to start at $0$ Myr (growth
  $1.000$ Myr/Myr). With moving self-gravity after a breathing kick, the
  extrapolated start is $-31$ Myr for cold stars and $+27$ Myr for hot stars
  (converged to under $0.1$ Myr), consistent with delayed phase mixing in
  self-gravitating discs [@arXiv:2510.11801]. Evaluating both populations at
  the same energies removes the offset ($-31$ Myr at cold energies; $25$--$27$
  Myr at hot energies), confirming contour-sharing theory. After a uniform kick
  with self-gravity, nothing winds and the rigid-body oscillation keeps an
  undamped RMS error of $0.077$ km/s/Myr over a full cycle at every height.

## Single-Population Velocity Test, Other Losses, and Full-Height Fits

Three alternative estimator families were evaluated in 1D simulations to test
whether they outperform two-population `jeans_central`:

* **Single-population velocity test (Model 8, `scripts/velocity_test_table.py`).**
  Comparing fast and slow stars within a single population gives zero signal
  in a steady state ($< 0.0001$ km/s/Myr noiseless), and its quoted standard
  error matches mock scatter within 7%. However, it is $1.2$ to $1.6$ times
  noisier than the Jeans estimate from the same stars (at $2{,}500$ stars,
  $1\sigma$ is $0.092$ km/s/Myr cold and $0.225$ km/s/Myr hot at $400$ pc,
  or 7% and 15% of the pull). In addition, a $400$ pc window introduces a
  steady-state cold--hot Jeans difference of up to $0.083$ km/s/Myr ($\sim 7\%$)
  because cold stars sit closer to the plane inside the window.
* **Deep Potential's loss and conditional fits (`scripts/diagnostic_checks.py`).**
  In a single-height, noise-free test of the loss function of
  @arXiv:2205.02244, population weights depend strongly on the regularisation
  parameter $\alpha$, and the joint fit was worse than the hot population alone
  in all 24 cases tested. Leaving the spatial density free (a conditional fit)
  multiplies breathing-kick errors by 3 to 6 times ($0.225$ hot, $0.446$ cold
  at $400$ pc, $100$--$300$ Myr).
* **Full-height parametric fits (200--1,200 pc, `scripts/full_height_table.py`).**
  Four estimators were tested against pre-set pass marks on 400 idealised 1D
  mocks (Table 4). No estimator passed all marks, so `jeans_central` remains
  the primary estimator. Although the one-scale isothermal fit achieves the
  smallest possible random error under its assumptions, it still requires
  $\sim 111{,}000$ high-$\alpha$ stars to reach 1% precision on the difference—
  roughly four times the $25{,}600$ to $30{,}000$ expected outside the
  development slice—and suffers steady-state biases of $-7.5\%$ (rising
  dispersion) and $-9.5\%$ (cross-population contamination). Under a uniform
  kick with self-gravity, fixed-$z=0$ full-height fits report a spurious $7.6$
  to $8.6\%$ difference from the disc's rigid-body shift ($\sim 235$ pc); the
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

## Stage 1 Calibration Framework (1D Training Design Only)

To calibrate detection rates, false-positive rates (FPR), and conditional error
envelopes without overfitting, `dualgrav.calibration` defines a deterministic
**102-run 1D catalog** (**48 training**, **54 held-out**) split strictly at the
run level with disjoint parameters and random seeds. **Held-out runs have not
been executed** and are locked behind a hard runtime guard pending human
sign-off on thresholds and catalog updates (issues #89, #94, #122, #167, #168).

Running only the 48 training runs (`scripts/stage1_training_design.py`, $t \ge
100$ Myr, two-sided averages at $400$ and $800$ pc, $3{,}816$ disturbed and
$504$ steady records) yields three key design findings:

* **ROC and conditional upper envelope.** For detecting true errors $|e| > 10\%$
  with `jeans_central`, ROC AUC is $0.987$ for cold errors and $0.880$ for hot
  errors. When populations agree within $X = 2\%$ (88.4% of disturbed training
  records), 95% of cold errors stay below $1.9\%$ and 95% of hot errors stay
  below $1.1\%$—yet the worst missed error still reaches **12.4% (cold) and
  13.2% (hot)** from shared errors (Table 5).
* **Finite-sample FPR and design gap.** At $N = 2{,}500$ stars, a fixed 5%
  flagging threshold yields a 53.2% analytical steady-state FPR, showing that
  thresholds must combine absolute fractions with significance ratios
  (e.g. $\max(5\%, 3\sigma_{\mathrm{noise}})$). Furthermore, no training records
  fall in the $5$--$8$ km/s/kpc breathing-gradient bin and only 3 hot records
  exceed $|e| > 10\%$, so stronger breathing kicks ($6$--$10$ km/s) should be
  added before locking the held-out catalog.
* **Baseline population selection (Models 3 and 9).** Combining training
  disequilibrium RMS with illustrative tilt, linear selection, and $N = 35{,}000$
  sampling noise selects **16 km/s** (total RMS $1.9$--$2.2\%$) over the fixed
  25 km/s reference ($2.3$--$5.9\%$) across nearly the entire systematic grid.

: Table 5. Conditional upper envelope of true acceleration errors ($Y_{90}$, $Y_{95}$, $Y_{\max}$) on the 3,816 disturbed 1D training records when `jeans_central` populations agree within $X\%$. **Training split only; held-out runs are locked.** {#tab:stage1-env}

| Agreement cap $X$ | Cases below $X$ | Cold $Y_{90}$ | Cold $Y_{95}$ | Cold $Y_{\max}$ | Hot $Y_{90}$ | Hot $Y_{95}$ | Hot $Y_{\max}$ |
|---|---|---:|---:|---:|---:|---:|---:|
| $2\%$ | 3,375 (88.4%) | 1.5% | 1.9% | 12.4% | 0.6% | 1.1% | 13.2% |
| $5\%$ | 3,680 (96.4%) | 2.3% | 3.3% | 14.7% | 0.8% | 1.3% | 13.2% |
| $10\%$ | 3,781 (99.1%) | 2.7% | 4.2% | 17.6% | 0.8% | 1.4% | 13.2% |
| $15\%$ | 3,801 (99.6%) | 2.8% | 4.5% | 17.6% | 0.9% | 1.5% | 13.2% |

# Independent Benchmarks: Pulsar Timing and Literature Curves

Because two-population comparisons miss shared errors, independent dynamical
benchmarks are essential. Two checks were implemented in the repository.

## Pulsar Detectability of Shared Errors

Pulsar timing measures line-of-sight accelerations directly from spin and
orbital period derivatives without assuming a steady state (with the unit
identity $1\text{ mm/s/yr} = 1\text{ km/s/Myr}$). Encoding published local
constraints from @arXiv:2401.15808 (24 binary pulsars within 3 kpc),
@arXiv:2501.03409 (48 pulsars within 3 kpc, $\rho_0 = 0.108 \pm 0.008\text{
(stat)} \pm 0.011\text{ (sys)}\,M_\odot/\mathrm{pc}^3$), and @arXiv:2511.15865
(non-parametric divergence-theorem forecasts for 50 and 1,000 pulsars),
`dualgrav.pulsars` (`scripts/pulsar_detectability.py`) computes the minimum
detectable fractional shared error (Table 6).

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
systematics (20% to 22% statistical only). Shared errors of 5% to 10%—the
regime of interest in Stage 1—lie well below current pulsar sensitivity.
Detecting a 5% shared error at $3\sigma$ requires roughly **1,000 or more**
well-measured pulsars and reducing potential-model systematics below 1%.
North--south bending asymmetries are constrained more tightly ($1\sigma$ of
$0.086$ km/s/Myr or 5.6% at $400$ pc), but do not separate symmetric breathing
errors from the true disc potential.

## Literature Force-Curve Check: Li and Widrow (2021)

Using `KuijkenGilmorePotential.from_frequencies`
(`scripts/li_widrow_force_check.py`), we reproduced the vertical force curves
from Tables 2 and 3 of @arXiv:2101.07080. The full-sample curve matches their
published values at $0.5$, $1.0$, and $1.5$ kpc and midplane density
($0.0666\,M_\odot/\mathrm{pc}^3$ vs $0.067^{+0.004}_{-0.003}$). Comparing their
cold and hot fits confirms a $+23.9\%$ difference at $200$ pc and agreement
within $4.2\%$ at $800$ pc, though parameter covariances are unpublished so the
significance of the curve differences cannot be reconstructed from the tables
alone.

# Exploratory First Pass on Real Stars (Development Slice)

To test the end-to-end analysis pipeline before touching the main dataset, a
first pass was run exclusively inside the pre-defined development slice:
Galactic longitude $l = 60^\circ$ to $120^\circ$, distance along the plane
$0.5$ to $2.0$ kpc, and height $200$ to $1{,}200$ pc on both sides of the plane
(with the Sun $20.8$ pc above the plane). Only this slice may be used until
all analysis choices are fixed.

Primary red clump stars come from Tier 2 of @arXiv:2608.28522 (86% complete,
84% pure on the authors' test sample), cross-matched with Gaia DR3 astrometry
and radial velocities [@arXiv:2208.00211] and AspGap chemistry
[@arXiv:2309.14294]. Cuts require $G_{\mathrm{RVS}} < 13$, parallax error
below 10%, $\mathrm{RUWE} < 1.4$, and a valid radial velocity. Stars are split
chemically rather than kinematically along $[\alpha/\mathrm{M}] = 0.099 -
0.182[\mathrm{M/H}]$ (for $-0.55 \le [\mathrm{M/H}] \le +0.05$, level outside),
with a $0.05$ dex exclusion gap. The dividing line was fixed before any real
velocities were downloaded.

The sample passes the basic kinematic sanity checks: error-deconvolved vertical
dispersions at $\pm 400$ pc are $18.4$--$18.8$ km/s (low-$\alpha$) and
$38.1$--$38.5$ km/s (high-$\alpha$), close to the thin- and thick-disc values
of $19.2$ and $37.0$ km/s reported by @arXiv:2504.18014. Across 400
steady-state mocks matching the real star counts and measurement errors, the
pipeline met all 16 pre-set pass marks, with 65 to 75% of estimates falling
within one standard error of the truth.

## Windowed Jeans Estimates

Figure 3 and Table 7 show the Tier 2 `jeans_central` pulls towards the plane
(a negative value points away from the plane), listing both the original run
(commit `5b937b8`) and the values after fixing a $0.15^\circ$ coordinate-frame
tilt between $b = 0^\circ$ and the Galactic plane.

![Figure 3. Estimated vertical pull towards the plane from low-$\alpha$ and high-$\alpha$ Tier 2 red clump stars in the $l = 60^\circ$--$120^\circ$ development slice using `jeans_central`, beside their difference. Error bars show sampling noise only; counts are not corrected for dust or selection effects.](figures/explain_first_pass.png){#fig:first-pass width=95%}

: Table 7. Exploratory Tier 2 `jeans_central` pull towards the plane (km/s/Myr) in the development slice ($l = 60^\circ$--$120^\circ$), before and after the $0.15^\circ$ plane-tilt fix. Uncertainties are sampling noise only. **Not a measurement of Milky Way gravity.** {#tab:first-pass}

| Height (pc) | Low-$\alpha$ $N$ | Low-$\alpha$ pull, before (after) | High-$\alpha$ $N$ | High-$\alpha$ pull, before (after) | Diff., before | Diff., after |
|---:|---:|---:|---:|---:|---:|---:|
| $-800$ | 2,297 | $1.68 \pm 0.23$ ($1.65$) | 855 | $2.99 \pm 0.76$ ($2.90$) | $-1.31 \pm 0.79$ | $-1.24 \pm 0.80$ |
| $-400$ | 15,188 | $1.39 \pm 0.06$ ($1.39$) | 1,274 | $1.14 \pm 0.60$ ($1.12$) | $0.26 \pm 0.61$ | $0.27 \pm 0.61$ |
| $+400$ | 20,059 | $1.46 \pm 0.05$ ($1.45$) | 1,283 | $-0.46 \pm 0.62$ ($-0.41$) | $1.91 \pm 0.62$ | $1.87 \pm 0.62$ |
| $+800$ | 3,483 | $1.61 \pm 0.15$ ($1.63$) | 1,051 | $1.45 \pm 0.74$ ($1.46$) | $0.16 \pm 0.75$ | $0.17 \pm 0.75$ |

These numbers do **not** measure the Milky Way's gravity. The two populations
agree within $1.7\sigma$ in three windows and disagree by $3.1\sigma$
($3.0\sigma$ after the tilt fix) at $+400$ pc, where the high-$\alpha$ estimate
has the wrong sign. Switching to `jeans_raw` yields very similar differences
($-1.39$, $0.25$, $1.95$, and $0.18$ km/s/Myr), and the purer Tier 1 subset
shows the same anomaly at $+400$ pc ($2.67 \pm 0.77$ km/s/Myr). There are 8 to
12 times fewer high-$\alpha$ stars than planned, producing difference
uncertainties of $0.61$ to $0.80$ km/s/Myr (40 to 50% of the pull)—far too
large to detect the few-per-cent disequilibrium signals expected.

## Exploratory Count Audit: Dust and Missing Spectra

An exploratory audit (`scripts/audit_counts.py`, performed after seeing the
first-pass results) traced the unphysical $+400$ pc high-$\alpha$ pull to flat
star counts: in $100$ pc bins moving away from the plane, Tier 2 high-$\alpha$
counts are $313$, $323$, $293$, and $354$. Figure 4 shows the two largest
selection effects uncovered in the slice.

![Figure 4. Left: fraction of parent red clump-region giants possessing a Gaia XP spectrum against height, dropping to 70% in the south while staying at 100% in the north. Right: high-$\alpha$ fraction of Tier 2 stars against local median extinction $A_{K_s}$ in northern and southern height bins.](images/count_audit.png){#fig:count-audit width=95%}

* **Dust-dependent high-$\alpha$ loss in the north.** At $200$ to $500$ pc
  north of the plane, high-$\alpha$ stars comprise $4.9$ to $11.2\%$ of Tier 2
  behind little dust ($A_{K_s} < 0.04$ mag), but only $0.3$ to $1.8\%$ behind
  heavy dust ($A_{K_s} > 0.08$ mag). Both AspGap chemistry labels and the Tier
  2 red clump selection contribute. Reweighting dusty cells to the high-$\alpha$
  share of clean cells shifts the Tier 2 $+400$ pc high-$\alpha$ pull from
  $-0.46$ to between $+0.64$ and $+1.38$ km/s/Myr (reducing the gap from $1.9$
  to $0.1$--$0.8$ km/s/Myr, with $\sim 0.6$ km/s/Myr noise). These reweighted
  values are diagnostic only; Tier 1 remains negative ($-0.60$ to $-1.27$
  km/s/Myr) under the same reweighting.
* **Missing Gaia XP spectra in the south.** Up to $30\%$ of parent giants south
  of the plane (and $65$ to $75\%$ in the worst cells at $b < -20^\circ$,
  $l = 60^\circ$--$100^\circ$) lack a Gaia XP spectrum, which both AspGap and
  the red clump catalogue require. Weighting for pre-chemistry losses lowers
  the north-to-south count ratio from $1.35$ to $1.21$ (low-$\alpha$) and from
  $1.14$ to $0.94$ (high-$\alpha$). A single mid-plane offset does not fit all
  samples simultaneously.

## Velocity Errors, Gaia DR4 Counts, and Sample Purity

Follow-up audits (`scripts/errors_table.py --real` and `scripts/purity_table.py`)
quantified measurement errors, DR4 completeness, and chemical purity inside the
same development slice:

* **Velocity errors are negligible.** In Gaia DR3, RMS vertical velocity errors
  are $0.37$ to $0.89$ km/s (low-$\alpha$) and $0.58$ to $1.27$ km/s
  (high-$\alpha$), driven mostly by parallax uncertainty (74 to 97% of the
  variance). They produce a false population difference below $0.04\%$ in every
  window. In Gaia DR4, RMS errors drop by a factor of $1.7$ to $2.2$ (largest
  false difference $0.17\%$ for the 12 and 25 km/s pair at $-800$ pc).
* **Gaia DR4 adds almost no stars inside this volume.** Raising the limit from
  $G_{\mathrm{RVS}} = 13$ to $14$ increases red clump candidates in the volume
  only from $62{,}769$ to $62{,}896$ (Tier 2 members: $40{,}743$ to $40{,}789$).
  More stars must come from a larger volume or wider tracer classes.
* **Third population split fails at $\pm 800$ pc.** Splitting low-$\alpha$
  stars at the median $[\alpha/\mathrm{M}]$ distance from the dividing line
  yields distinct dispersions at $\pm 400$ pc ($15.6$ vs $20.8$ km/s south;
  $16.1$ vs $21.5$ km/s north), but fails at $\pm 800$ pc where the two halves
  have nearly identical dispersions and small counts. A $\sigma^2$ selection
  fit with one population to spare is therefore usable at $\pm 400$ pc only.
* **Cross-population contamination and red clump purity.** Against APOGEE
  labels ($854$ low-$\alpha$ and $211$ high-$\alpha$ Tier 2 stars), $1.5 \pm
  0.4\%$ of low-$\alpha$ and $4.7 \pm 1.5\%$ of high-$\alpha$ stars fall in the
  opposite population (a best case, because AspGap was trained on APOGEE and
  dusty cells had only one high-$\alpha$ APOGEE star). Gravity-based checks
  [@arXiv:1405.1032] classify 96--98% of low-$\alpha$ and 87--91% of
  high-$\alpha$ Tier 2 stars as red clump giants, with $2.1$--$3.8\%$ of
  low-$\alpha$ stars (and no high-$\alpha$ stars) younger than $1.3$ Gyr.
* **Tier 1 vs Tier 2 dispersion gap.** Low-$\alpha$ stars in Tier 1 are hotter
  than Tier 2-only stars at $\pm 400$ pc ($21.4$--$22.4$ vs $16.7$--$17.5$
  km/s). Reweighting to match $[\mathrm{M/H}]$, $[\alpha/\mathrm{M}]$, and
  height removes the gap in three of four windows, leaving $2.0$ km/s
  ($4.9\sigma$) at $+400$ pc behind heavier dust.

## Omitted Three-Dimensional Effects and Parallax Smearing

Three further systematics are well below the current sampling noise in the
slice but as large as the target few-per-cent disequilibrium signals:

* **Velocity-ellipsoid tilt.** Adding the tilt term raises the low-$\alpha$
  pull by $0.8$ to $2.8\%$ ($0.012$ to $0.050$ km/s/Myr). For high-$\alpha$
  stars, the shift spans $-1.6\%$ to $+9.5\%$ with uncertainties near $3\%$.
* **Differing mean Galactocentric radii.** Low-$\alpha$ stars in the slice sit
  $86$ to $254$ pc farther from the Galactic centre than high-$\alpha$ stars.
  Modelling disc and halo radial gradients separately [@arXiv:1608.00971], this
  offset alone produces a low-$\alpha$ minus high-$\alpha$ difference of
  $-0.046$ to $-0.129$ km/s/Myr ($-3.1\%$ to $-8.8\%$ of the pull)—opposite in
  sign to the $+400$ pc anomaly. Reweighting low-$\alpha$ stars to match the
  high-$\alpha$ radius distribution reduces the offset to $\le 1.9$ pc while
  retaining 72% to 95% of the effective low-$\alpha$ sample.
* **Inverse-parallax smearing.** Distances use $1/\varpi$ without a Bayesian
  prior [@arXiv:1804.09376]. Follow-up mocks (`scripts/parallax_smearing_table.py`,
  40 repeats of $300{,}000$ stars, `jeans_central`) show that at 10% fractional
  parallax error with the 10% cut applied, pulls are biased low by $3.5$--$6.2\%$
  (low-$\alpha$) and $7.4$--$10.8\%$ (high-$\alpha$), creating a false
  low-$\alpha$ minus high-$\alpha$ difference of $+1.8\%$ to $+4.9\%$. For a
  fixed $0.05$ mas error reaching 10% at $2$ kpc, the 3D cut preferentially
  trims distant high-$|z|$ stars, biasing pulls upward by $3$--$10\%$
  (low-$\alpha$) and $15$--$35\%$ (high-$\alpha$). Correlated astrometric
  errors were tested separately and changed no estimate by more than $0.0001$
  km/s/Myr. Gaia DR3 selection modelling [@arXiv:2208.09335] has not yet been
  incorporated.

# Limitations, Transparency, and Next Steps

This working draft (v0.2) does **not** establish any measurement of the Milky
Way's vertical gravity, dark matter density, or disequilibrium amplitude. Its
main limitations are:

* **One-dimensional idealised models.** The simulations omit radial-vertical
  coupling (tilt), azimuthal structure, spiral-arm gravity in 3D, a responsive
  dark matter halo, and star formation after a disturbance. Exact rigid-body
  cancellation of uniform kicks requires one dimension and a uniform halo.
* **Open simulation and calibration steps.** Self-gravity numerical convergence
  from $600$ to $1{,}500$ Myr remains open (issue #93). The Stage 1 1D held-out
  runs (54 runs) are locked pending human sign-off on thresholds, stronger
  breathing amplitudes, and the Model 3/9 baseline selection rule (issues #89,
  #94, #122, #167, #168), and 3D held-out simulations have not yet been run.
* **Incomplete verification review.** Formal Lean 4 proofs and SymPy checks
  pass automated CI, but have not yet been reviewed by an independent domain
  specialist (issues #96 and #139). Literature checks of Amirov (2001) and
  Neshchadim (2008) against the uniqueness proof remain open (issue #160).
* **Real-star systematics and statistical power.** Dust-dependent high-$\alpha$
  loss, missing southern XP spectra, parallax-inversion bias, and differing
  mean radii dominate or rival the target signal, while high-$\alpha$ red clump
  counts in the current volume are too small to reach 1% precision even across
  the full sky or in Gaia DR4 (issue #119).

Next steps tracked in the repository's GitHub issues are human sign-off on the
Stage 1 checklist (#168) to unlock the 1D held-out calibration runs, resolving
late-time self-gravity convergence (#93), specialist review of the formal
proofs (#96, #139), extending the calibration to 3D simulations, and testing
higher-density Gaia DR4 tracers and non-isothermal full-height models (#119).

## Use of AI and Reproducibility

AI tools—mainly Anthropic's Claude and Google Antigravity—helped with writing
code, tests, formal proofs, documentation, and this manuscript. AI tools are
not listed as authors. The maintainer, Joe Salvador Thornhill Heffer, is
responsible for all content in the repository and manuscript. AI assistance is
not independent review, and these results have not been peer reviewed.

All source code, tests, formal proofs, documentation, and the build scripts for
this manuscript are available at `https://github.com/Joe-Heffer/dualgrav`. From
the repository root, `./paper/build.sh` regenerates the simulated figures and
compiles standalone HTML, EPUB 3, and XeLaTeX PDF outputs from this Markdown
source and `docs/references.json`.

# References
