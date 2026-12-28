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
more reliable [@arXiv:1711.03103]. Published comparisons, however, can be hard
to interpret because velocity-ellipsoid tilt, selection effects, and
disequilibrium all enter the difference [@arXiv:1407.4808; @arXiv:1708.07836].
Crucially, @arXiv:1608.03338 also showed that populations can share a common
error and agree closely on the wrong acceleration.

This working draft collects the current results of the `dualgrav` project. The
research question is:

> When stellar populations disagree about the Milky Way's gravity, how much of
> the disagreement is caused by disequilibrium, and how much of the true error
> does it miss?

This is a first draft intended for iterative improvement. It presents the
analytic error formulae and their verification status, one-dimensional
simulations with and without self-gravity, an evaluation of full-height
parametric fits, and an exploratory pipeline test on real Gaia DR3 stars in a
restricted development slice. It does not measure the Milky Way's gravity or
the local dark matter density.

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
errors of opposite sign.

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

Core theorems—including the moment equations, estimator error formulae,
`rigid_isSolution`, `rigid_isSolution_iff`, `steady_even`,
`lagrangian_unique`, the joint uniqueness test, and the pointwise shared-fit
theorem—are also formalised in Lean 4 under `lean/` without `sorry` or custom
axioms. These checks are not independent peer review: specialist human review
of the Lean statements and symbolic checks remains open (see
Section \ref{limitations-transparency-and-next-steps}).

# One-Dimensional Simulations

All simulations in this section evolve two isothermal populations in one
dimension: a cold group ($\sigma = 12$ km/s) and a hot group ($\sigma = 25$
km/s). Two models are used:

* **Fixed potential (Model 1).** A static $\mathrm{sech}^2$ disc (surface
  density $53\,M_\odot/\mathrm{pc}^2$, scale height $250$ pc) and a uniform
  halo ($0.0084\,M_\odot/\mathrm{pc}^3$). Orbits are traced backwards from
  $(z, v, t)$ to read off the initial distribution without sampling noise.
* **Self-gravitating disc (Model 2).** The two populations supply the disc's
  own gravity with equal surface densities inside the same fixed uniform halo.
  $400{,}000$ particles per population are placed deterministically on an even
  cumulative lattice and evolved forwards; the stored acceleration field is
  then used to trace orbits backwards.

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

Table 1 summarises the RMS errors at $400$ pc across three
time windows. In every row, the cold population has a larger error than the hot
population. During the first $300$ Myr, the cold error is comparable in size to
the halo acceleration. However, these simulations omit tilt [@arXiv:1407.4808]
and selection bias, both of which affect hot stars more strongly, so they do
not imply that hot stars are preferable in real surveys.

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
$1.31$ km/s/Myr. Table 2 and Figure 2 show
the RMS errors and cold-minus-hot differences $100$ to $300$ Myr after each
kick, measured at $400$ pc north of the plane.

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
checks pass the $0.002$ km/s/Myr threshold up to $300$ Myr for uniform and
breathing kicks and up to $600$ Myr for the continuing-force runs below. One
earlier reference figure for the mixed-kick difference ($0.074$ km/s/Myr) is
not reproduced; the current model yields $0.087$ north and $0.070$ south
(open issue #24).

## Continuing Periodic Force

To represent repeated passages past spiral arms, both models were also forced
continuously (with no kick) by an antisymmetric breathing force of amplitude
10% of the asymptotic disc pull ($0.135$ km/s/Myr at $400$ pc) and period $P$
from $100$ to $600$ Myr. For `least_squares` in the fixed potential over $300$
to $600$ Myr (initial phase $0^\circ$), Table 3 shows two
contrasting error definitions: error against the *total* acceleration (including
the spiral force) and error against the *smooth* acceleration (excluding it).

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
km/s/Myr convergence check up to $600$ Myr. A planned comparison against an
earlier lost-script reference table matched 8 of 24 figures; a post-hoc search
with a $600$ Myr ramp matched all 16 figures at $150$ and $300$ Myr, while
the $100$ Myr discrepancy remains unexplained.

## Late-Time Phase Mixing (Fixed Potential)

Running the fixed potential to $1{,}500$ Myr with converged settings
($\Delta t = 0.5$ Myr, $\Delta z = 0.5$ pc, $n_v = 9{,}601$) quantifies how
rapidly breathing errors fade through phase mixing. For `jeans_central` after
a $5$ km/s breathing kick, the cold RMS error drops at $400$ pc from $0.023$
($600$--$900$ Myr) to $0.013$ ($900$--$1{,}200$ Myr) and $0.009$ km/s/Myr
($1{,}200$--$1{,}500$ Myr), while the hot error drops from $0.003$ to $0.001$
km/s/Myr. At $800$ pc, cold errors remain larger: $0.104$, $0.059$, and
$0.039$ km/s/Myr across the same three windows.

Hot stars mix sooner in this potential. Locally, their vertical orbital
frequency spread $\sigma_\Omega$ is $2.6$ to $2.9$ times wider than that of
cold stars ($0.00636$ vs $0.00242$ rad/Myr at $400$ pc; $0.00330$ vs
$0.00115$ rad/Myr at $800$ pc), and their 50 Myr sliding-RMS error envelope
crosses the 50%, 25%, and 10% peak thresholds $2$ to $4$ times earlier.

These fixed-potential late-time results must **not** be read as predictions
for a uniform kick with self-gravity. In a uniform halo, the rigid-body
oscillation has no damping mechanism and keeps an RMS error of $0.077$
km/s/Myr over a full cycle at every height, exceeding the fixed-potential
$400$ pc values throughout $600$ to $1{,}500$ Myr. Self-gravity convergence
from $600$ to $1{,}500$ Myr remains open (issue #93).

## Full-Height Fits and Sample-Size Requirements

Using heights from $200$ to $1{,}200$ pc simultaneously was tested in
idealised one-dimensional mocks (400 repeats, seed 1, commit `5e76a22`) to see
whether a global fit could reach a 1% precision target on the low-$\alpha$ minus
high-$\alpha$ acceleration difference. Four estimators were compared against
pre-set pass marks (Table 4): a one-scale isothermal fit, a
two-parameter disc-plus-halo isothermal fit, a wide-height Jeans estimator, and
the standard windowed `jeans_central` estimator averaged over north and south.

: Table 4. Summary of pre-set pass marks and precision for full-height estimators (200--1,200 pc) on idealised 1D mocks. All percentages are relative to the true acceleration. {#tab:fullheight}

| Metric | Limit | Fit, 1 scale | Fit, disc+halo | Wide Jeans | Windowed Jeans |
|---|---|---|---|---|---|
| Largest false diff., steady | $1\%$ | **9.5%** | **23%** | **4.9%** | 0.02% |
| Diff. error, $5\times$ first-pass stars | $1\%$ | **2.1%** | **4.7%** | **3.2%** | **12.6%** |
| Smallest breathing signal kept | $50\%$ | **47%** | 76% | **32%** | 100% |
| High-$\alpha$ stars needed for $1\%$ | --- | 111,000 | 571,000 | 268,000 | 3,600,000 |

No estimator passes all marks, so `jeans_central` remains the primary
estimator. Although the one-scale isothermal fit achieves the smallest possible
random error under its assumptions, it still requires roughly $111{,}000$
high-$\alpha$ stars (at the first-pass abundance ratio) to reach 1% precision.
Scaling from the $5{,}114$ high-$\alpha$ stars in the development slice yields
only $25{,}600$ to $30{,}000$ expected high-$\alpha$ stars in the remaining
$300^\circ$ of longitude (before accounting for heavier dust towards the
Galactic centre). Moreover, the isothermal fits suffer severe steady-state
biases when populations depart from a single isothermal component: $-7.5\%$ for
a rising velocity dispersion and $-9.5\%$ for cross-population contamination,
comparable in size to the breathing signals sought. Under a uniform kick with
self-gravity, the full-height estimators also report a spurious $7.6$ to $8.6\%$
difference because the disc's rigid-body shift (up to $\sim 235$ pc) violates
their fixed $z = 0$ symmetry assumption.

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

The sample passes the basic kinematic sanity checks: measured vertical
dispersions at $\pm 400$ pc are $18.5$ km/s (low-$\alpha$) and $38$ km/s
(high-$\alpha$), close to the thin- and thick-disc values of $19.2$ and
$37.0$ km/s reported by @arXiv:2504.18014. Across 400 steady-state mocks
matching the real star counts and measurement errors, the pipeline met all 16
pre-set pass marks, with 65 to 75% of estimates falling within one standard
error of the truth (largest average error $0.008$ km/s/Myr low-$\alpha$,
$0.065$ km/s/Myr high-$\alpha$).

## Windowed Jeans Estimates

Figure 3 and Table 5 show the Tier 2
`jeans_central` pulls towards the plane (a negative value points away from the
plane). The table lists the original run (commit `5b937b8`) alongside the
values after fixing a $0.15^\circ$ coordinate-frame tilt between $b = 0^\circ$
and the Galactic plane.

![Figure 3. Estimated vertical pull towards the plane from low-$\alpha$ and high-$\alpha$ Tier 2 red clump stars in the $l = 60^\circ$--$120^\circ$ development slice using `jeans_central`, beside their difference. Error bars show sampling noise only; counts are not corrected for dust or selection effects.](figures/explain_first_pass.png){#fig:first-pass width=95%}

: Table 5. Exploratory Tier 2 `jeans_central` pull towards the plane (km/s/Myr) in the development slice ($l = 60^\circ$--$120^\circ$), before and after the $0.15^\circ$ plane-tilt fix. Uncertainties are sampling noise only. **Not a measurement of Milky Way gravity.** {#tab:first-pass}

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
($-1.39$, $0.25$, $1.95$, and $0.18$ km/s/Myr). The purer Tier 1 subset shows
the same anomaly at $+400$ pc ($2.67 \pm 0.77$ km/s/Myr difference).

Two structural weaknesses dominate. First, there are 8 to 12 times fewer
high-$\alpha$ stars than planned, producing difference uncertainties of $0.61$
to $0.80$ km/s/Myr (40 to 50% of the pull)—far too large to detect the
few-per-cent disequilibrium signals expected. Second, the counts are not
corrected for completeness or dust.

## Exploratory Count Audit: Dust and Missing Spectra

An exploratory audit (`scripts/audit_counts.py`, performed after seeing the
first-pass results) traced the unphysical $+400$ pc high-$\alpha$ pull to flat
star counts: in $100$ pc bins moving away from the plane, Tier 2 high-$\alpha$
counts are $313$, $323$, $293$, and $354$. Figure 4 shows
the two largest selection effects uncovered in the slice.

![Figure 4. Left: fraction of parent red clump-region giants possessing a Gaia XP spectrum against height, dropping to 70% in the south while staying at 100% in the north. Right: high-$\alpha$ fraction of Tier 2 stars against local median extinction $A_{K_s}$ in northern and southern height bins.](images/count_audit.png){#fig:count-audit width=95%}

* **Dust-dependent high-$\alpha$ loss in the north.** At $200$ to $500$ pc
  north of the plane, high-$\alpha$ stars comprise $4.9$ to $11.2\%$ of Tier 2
  behind little dust ($A_{K_s} < 0.04$ mag), but only $0.3$ to $1.8\%$ behind
  heavy dust ($A_{K_s} > 0.08$ mag). Both AspGap chemistry labels and the Tier
  2 red clump selection contribute. Because dust is thickest near the plane in
  the north, it flattens the observed high-$\alpha$ density profile.
  Reweighting dusty cells to the high-$\alpha$ share of clean cells shifts the
  Tier 2 $+400$ pc high-$\alpha$ pull from $-0.46$ to between $+0.64$ and
  $+1.38$ km/s/Myr (reducing the gap from $1.9$ to $0.1$--$0.8$ km/s/Myr, with
  $\sim 0.6$ km/s/Myr noise). These reweighted values are diagnostic only;
  moreover, Tier 1 remains negative ($-0.60$ to $-1.27$ km/s/Myr) under the same
  reweighting.
* **Missing Gaia XP spectra in the south.** Up to $30\%$ of parent giants south
  of the plane (and $65$ to $75\%$ in the worst cells at $b < -20^\circ$,
  $l = 60^\circ$--$100^\circ$) lack a Gaia XP spectrum, which both AspGap and
  the red clump catalogue require. The raw north-to-south count ratio is
  $1.35$ (low-$\alpha$) and $1.14$ (high-$\alpha$) in Tier 2, compared to
  $1.08$ in the parent sample; weighting for pre-chemistry losses lowers these
  to $1.21$ and $0.94$. A single mid-plane offset does not fit all samples
  simultaneously.

## Omitted Three-Dimensional Effects

Measurements of the two leading omitted three-dimensional terms in the same
Tier 2 stars (prior to the $0.15^\circ$ plane-tilt fix, which shifts tilt
values by at most $0.0035$ km/s/Myr and radius offsets by at most $3$ pc) show
that both are well below the current sampling noise but as large as the target
few-per-cent disequilibrium signals:

* **Velocity-ellipsoid tilt.** Adding the tilt term raises the low-$\alpha$
  pull by $0.8$ to $2.8\%$ ($0.012$ to $0.050$ km/s/Myr). For high-$\alpha$
  stars, the shift ranges from $-1.6\%$ to $+9.5\%$ with uncertainties near
  $3\%$.
* **Differing mean Galactocentric radii.** Low-$\alpha$ stars in the slice sit
  $88$ to $251$ pc farther from the Galactic centre than high-$\alpha$ stars.
  Because vertical gravity weakens with radius, this offset alone produces a
  low-$\alpha$ minus high-$\alpha$ difference of $-0.049$ to $-0.140$ km/s/Myr
  ($-3.3\%$ to $-9.2\%$ of the pull). It has the opposite sign to the $+400$ pc
  anomaly and therefore does not explain it.

Neither parallax-inversion bias [@arXiv:1804.09376] nor Gaia DR3 selection
modelling [@arXiv:2208.09335] has yet been incorporated into the real-star
analysis, although correlated astrometric errors were tested and changed no
estimate by more than $0.0001$ km/s/Myr.

# Limitations, Transparency, and Next Steps

This first draft does **not** establish any measurement of the Milky Way's
vertical gravity, dark matter density, or disequilibrium amplitude. Its main
limitations are:

* **One-dimensional idealised models.** The simulations omit radial-vertical
  coupling (tilt), azimuthal structure, spiral-arm gravity in 3D, a responsive
  dark matter halo, and star formation after a disturbance. Exact rigid-body
  cancellation of uniform kicks requires one dimension and a uniform halo.
* **Open simulation checks.** The mixed-kick difference discrepancy against an
  earlier script remains unresolved (issue #24). Self-gravity numerical
  convergence beyond $600$ Myr is still open (issue #93), and the
  single-population velocity test (issue #91) and held-out 3D Stage 1
  calibration have not yet been run.
* **Incomplete verification review.** Formal Lean 4 proofs and SymPy checks
  have not yet been reviewed by an independent domain specialist (issues #96
  and #139).
* **Real-star systematics.** Selection and dust effects dominate the
  development slice, cross-population contamination is unmeasured (issue #18),
  and high-$\alpha$ counts are too small to resolve few-per-cent signals even
  in full-height fits across the sky.

Next steps tracked in the repository's GitHub issues include extending
self-gravity convergence to $1.5$ Gyr, adding continuing spiral forcing and the
single-population velocity test, fixing Stage 1 decision thresholds prior to
held-out 3D simulation runs, testing parallax-error height smearing, and
controlling for differing mean radii and dust selection.

## Use of AI and Reproducibility

AI tools, mainly Anthropic's Claude (with Google Antigravity assisting with
this working draft), helped with writing code, tests, documentation, and this
manuscript. AI tools are not listed as authors. The maintainer, Joe Salvador
Thornhill Heffer, is responsible for all content in the repository and
manuscript. AI assistance is not independent review, and these results have not
been peer reviewed.

All source code, tests, formal proofs, documentation, and the build scripts for
this manuscript are available at `https://github.com/Joe-Heffer/dualgrav`. From
the repository root, `./paper/build.sh` regenerates the simulated figures and
compiles standalone HTML, EPUB 3, and XeLaTeX PDF outputs from this Markdown
source and `docs/references.json`.

# References
