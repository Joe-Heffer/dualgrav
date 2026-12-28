# Lanyon: formally verified solvers

An evaluation of [Lanyon](https://lanyon.ai/) for this project, made on 28 December 2026. Claude Code wrote and ran the tests, and nobody has checked them independently.

## Verdict

**Do not adopt it now.** The agent cannot be obtained, and the closest published solver is less accurate and much slower than `dualgrav` on this project’s own benchmark. [Lean 4 with Mathlib](../../methods/formal-verification.md) remains the choice for proofs.

Look again if Lanyon releases the agent, or publishes a solver for the Vlasov–Poisson system, in which the field follows the particles. That is the closest match to a [self-gravitating disc](../../methods/toy-models.md#model-2-self-gravity).

## What it is

Lanyon AI describes an agent that writes a specification in its own language. A compiler then turns that into C code and proofs together. On the test date the site offered no download, API, price or terms, only an email address.

The company publishes generated solvers on GitHub under the MIT licence. This evaluation covers one of them, [ElectrostaticVlasov](https://github.com/lanyonai/ElectrostaticVlasov), at commit `e19cbec`. Its one-dimensional case solves

$$\frac{\partial f}{\partial t} + v\frac{\partial f}{\partial z} + a(z)\frac{\partial f}{\partial v} = 0,$$

which is the equation behind the [fixed-potential toy model](../../methods/toy-models.md). It comes in three forms: second-order finite volume, and discontinuous Galerkin (DG) with p = 1 and p = 2. **The agent itself was not tested**, and neither were the other published solvers.

## The proofs

* **They compile.** All 472 theorems and lemmas in the eight Lean files pass on this project’s pinned Lean and Mathlib v4.37.1. They use only `propext`, `Classical.choice` and `Quot.sound`, the axioms that this project’s CI allows. The Rocq versions were not compiled
* **They cover algebra at one point or interface.** Examples are flux conservation across an interface and exact reconstruction of linear data. In the one-dimensional files, no theorem covers convergence, stability of the whole scheme, positivity or a complete time step
* **Some say very little.** `xHyperbolicity` states that a real number exists which equals the eigenvalue. That is true of any real expression
* **They use exact real numbers.** The file headers mention IEEE-754 floating-point arithmetic, but the published statements are about `Real`
* **Nothing published links the C code to the proofs.** The Lean files define their own versions of the formulae, and the C is a separate file

## Problems in the code

| Finding | How it was checked |
|---|---|
| `main()` is an empty stub. The grid, boundaries, time loop and output must be written by the user | Read the source |
| At `v = 0`, or at zero acceleration, the wave kernels divide zero by zero and return NaN. The theorem `xWaveConsistency` says that the result is 0 for equal states, because Lean defines x/0 as 0 | Ran the kernels |
| In both DG versions, `evaluate_reference` swaps the position and velocity modes used by the reconstruction kernels. With only mode 1 set, at ξ = 1 and η = 0.5, one gives 1 and the other 0.5. No published theorem mentions this function | Ran both kernels |
| The p = 2 volume kernel uses one velocity for a whole cell. The scheme is then second order for this equation, not the claimed third order | Order test below |

The order test follows a Gaussian in the field a = -z, where the exact solution is a rotation. The control replaces only the velocity inside each cell, in the volume and surface terms. Errors are the mean absolute error over the mean density.

| Scheme | Cells per unit length | Errors | Observed order |
|---|---|---|---|
| Finite volume | 10, 20, 40 | 2.9e-2, 7.6e-3, 2.0e-3 | 1.90, 1.97 |
| DG p = 2, as shipped | 5, 10, 20 | 1.0e-2, 2.5e-3, 6.1e-4 | 1.98, 2.05 |
| DG p = 2, control | 5, 10, 20 | 7.3e-4, 9.3e-5, 1.2e-5 | 2.97, 3.00 |

## The kicked-disc benchmark

The test uses the [measure of change and the limit](../../methods/convergence.md) already fixed for this project, **0.002 km/s/Myr**. The solver’s estimator error is compared with that from `simulate`, at the same heights, velocities and times.

* **Model:** the default `DiscHaloPotential`, a kick of 5 km/s, a cold population of 12 km/s, and heights of 400 and 800 pc
* **Grid:** velocity step in pc/Myr equal to a tenth of the height step in pc. Heights reach 1,800 pc and velocities 80 pc/Myr
* **Time:** 600 Myr, with output every 4 Myr. The Courant numbers were 0.9 for finite volume and 0.17 for DG
* **Driver:** written for this test. It calls the shipped kernels for reconstruction, fluxes, volume terms and time stages. It skips interfaces that would give NaN, and uses its own evaluation in place of the transposed one

Largest change over the two heights after a breathing kick, for the Jeans estimator with the mean subtracted, in km/s/Myr:

| Scheme | Height step (pc) | 0 to 100 Myr | 100 to 300 Myr | 300 to 600 Myr | Wall time, one core |
|---|---|---|---|---|---|
| Finite volume | 20 | 0.139 | 0.400 | 0.255 | 11 s |
| Finite volume | 10 | 0.048 | 0.234 | 0.223 | 83 s |
| Finite volume | 5 | 0.014 | 0.088 | 0.141 | 729 s |
| DG p = 2, as shipped | 20 | **0.0001** | **0.0018** | 0.026 | 206 s |
| DG p = 2, control | 20 | **0.0002** | **0.0017** | 0.025 | 223 s |
| DG p = 2, as shipped | 10 | **0.0001** | **0.0002** | 0.0020 | 1,670 s |
| `simulate` defaults, against a finer run | 2 | **0.0002** | **0.0002** | **0.0003** | 1.2 s |

Bold values are within the limit. For scale, the RMS steady-state error that the project studies is about 0.49, 0.50 and 0.25 in the three windows.

* **Finite volume fails at every grid tried**, in every window
* **DG at 20 pc passes to 300 Myr for the Jeans estimators, then fails.** Correcting the velocity barely changes this, so resolution sets the error here
* **DG at 10 pc is close to the limit after 300 Myr.** With the mean subtracted, the change of 0.00203 is just over it. The other Jeans form, at 0.0027, is over. This took 28 minutes, and only the breathing kick was run
* **DG fails with least squares.** At 20 pc its changes are 0.86, 0.84 and 0.54, and at 10 pc 1.52, 0.19 and 0.09. That fit divides by f, and the scheme lets f go slightly negative in the tails. At 40 pc, leaving out velocities where f is below 10⁻⁴ of its peak cut the change from 1.20 to 0.0008 in the first window and from 0.85 to 0.027 in the second. It did not help after 300 Myr
* **Other cases:** a uniform kick gives the same verdicts at 20 pc for DG, and at 20 and 10 pc for finite volume. The hot population was run with finite volume only, at 40 and 20 pc, and failed

**Why tracing wins.** In a collisionless disc the density wraps into ever finer stripes. A grid must resolve them or smear them out. [Tracing orbits backwards](../../methods/toy-models.md) finds f at any point without a grid, so it has no such smearing.

## What this does not show

* It says nothing about how well the unreleased agent works, or about its other solvers
* `simulate` only calculates the heights asked for, while the solvers fill the whole plane. The wall times compare the cost of this project’s task, not the speed of equal work
* The driver was not tuned, and a better one could be faster. A mistake in it could affect the benchmark, although the order tests reached the expected orders
* No self-gravitating disc was run
* The first DG order runs used the transposed function and were discarded after it was found. The grids and domain of the order test were also reduced after a first attempt was too slow. The limit did not change
* The driver is not in this repository, so these figures cannot be reproduced from it alone
