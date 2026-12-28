# H3 disturbance classes and the joint uniqueness test

Under Theorem 1 of [Uniqueness proofs](uniqueness.md), a linear disturbance class $G$ allows a false acceleration $b(z)$ on populations $(f_1, \dots, f_K)$ if and only if

$$
(b\,\partial_v f_1, \dots, b\,\partial_v f_K) \in G.
$$

If the tuple lies outside $G$, the joint test passes algebraically. In practice, with finite data and noisy snapshots, what also matters is the **false-acceleration absorption fraction**:

$$
A(b; G) = \frac{\lVert \Pi_G y \rVert_W^2}{\lVert y \rVert_W^2} \in [0, 1], \qquad y = (b\,\partial_v f_1, \dots, b\,\partial_v f_K),
$$

where $\Pi_G$ is the weighted orthogonal projection onto $G$. An absorption of 100% means a disturbance in $G$ can mimic $b$ exactly; a small absorption means $b$ leaves a clear residual.

The calculations live in `src/dualgrav/jointtest.py` and run from `scripts/h3_joint_test.py`.

## Five candidate disturbance classes

### C1: Shared-contour class

Each population has rate $g_k = F_k'(Q)\,h(z, v)$ for a free function $h(z, v)$. By Theorem 2 of [Uniqueness proofs](uniqueness.md), this absorbs 100% of any false acceleration $b(z)$, regardless of how many populations are added.

### C2: Parity-restricted class under $(z, v) \mapsto (-z, -v)$

For even steady-state densities $f_k(-z, -v) = f_k(z, v)$:

* A midplane-odd false acceleration $b(-z) = -b(z)$ (such as a halo-density or disc-surface-density error) produces an **inversion-even** vector $b\,\partial_v f_k$.
* A constant (midplane-even) false acceleration $b(z) = \text{const}$ (a bending offset) produces an **inversion-odd** vector $b\,\partial_v f_k$.

| False acceleration | Even-class absorption (breathing) | Odd-class absorption (bending) |
|---|---|---|
| Linear halo $b(z) \propto z$ | 100.00% | 0.00% |
| Disc sheet $b(z) \propto \tanh(z/h)$ | 100.00% | 0.00% |
| Constant bend $b(z) = \text{const}$ | 0.00% | 100.00% |

Pure bending ($G_\text{odd}$) passes Theorem 1 exactly against symmetric potential errors, explaining why averaging the two sides of the plane removes bending. Parity alone gives no uniqueness against breathing ($G_\text{even}$).

### C3a: Polynomial-Hermite velocity basis

Using probabilists’ Hermite polynomials $z^p\,\mathrm{He}_n(v/\sigma_k)\,f_k(z, v)$ on a Gaussian pair ($\sigma = 12, 25$ km/s, $b(z) \propto z$):

| Variant | Dimension | Unweighted $L^2$ absorption | Principal angle |
|---|---|---|---|
| $n \in \{1,2,3\}$, $p \in \{0,1\}$, free per population | 12 | 100.00% | 0.00° |
| $n \in \{1,2,3\}$, $p \in \{0,1\}$, shared coefficient | 6 | 96.56% | 10.70° |
| $n \in \{2,3,4\}$, $p \in \{0,1\}$, free per population | 12 | 59.79% | 39.35° |

Because $\partial_v f_k = -(1/\sigma_k)\,\mathrm{He}_1(v/\sigma_k)\,f_k$, allowing $n = 1$ freely per population fails completely. Restricting to $n \ge 2$ passes Theorem 1 algebraically (linearly independent of $\mathrm{He}_1 f_k$ and orthogonal under Poisson $1/f$ weighting), though it still overlaps with $\mathrm{He}_1 f_k$ under unweighted $L^2$ because $\mathrm{He}_3$ is odd in $v$. Every mode with $n \ge 2$ also has $\int v g_k\,dv = 0$, so it cannot represent the main Jeans disequilibrium error $-\partial u_k/\partial t$.

### C3b: Shared-parameter linearised response subspace (adopted H3 class)

Let $G = \operatorname{span}\{\Phi_1, \dots, \Phi_M\}$, where each basis element $\Phi_m = (\partial_t f_1^{(m)}, \dots, \partial_t f_K^{(m)})$ is a multi-population rate field from a small-amplitude kick or forcing response (or a singular value decomposition (SVD) mode of a training bank of such responses), with coefficients **shared** across populations.

On a fixed `DiscHaloPotential` grid ($n_z = 33$, $n_v = 121$, $|z| \le 800$ pc, $|v| \le 130$ pc/Myr), using 18 response snapshots from uniform, breathing and mixed kicks (1 km/s) at $t \in \{100, 150, 200, 300, 400, 600\}$ Myr:

| Populations | Modes $M$ | $b(z) \propto z$ absorption | Angle | $b(z) \propto \tanh(z/h)$ absorption | Angle |
|---|---|---|---|---|---|
| Cold only (12 km/s) | 1 | 0.00% | 89.73° | 0.00% | 89.71° |
| Cold only | 2 | 0.05% | 88.75° | 0.06% | 88.65° |
| Cold only | 4 | 2.55% | 80.80° | 1.68% | 82.55° |
| Cold only | 8 | 40.24% | 50.63° | 42.19% | 49.49° |
| Cold only | 12 | 65.40% | 36.03° | 68.98% | 33.85° |
| Cold + hot (12, 25 km/s) | 1 | 0.01% | 89.59° | 0.00% | 89.79° |
| Cold + hot | 2 | 0.01% | 89.59° | 0.00% | 89.77° |
| Cold + hot | 4 | 0.10% | 88.16° | 0.00% | 89.60° |
| Cold + hot | 8 | 0.53% | 85.84° | 0.02% | 89.16° |
| Cold + hot | 12 | 4.15% | 78.24° | 1.38% | 83.26° |

In the fixed potential, adding the hot population reduces false-acceleration absorption sharply. At $M = 12$, it drops from 65.40% to 4.15% for $b(z) \propto z$ and from 68.98% to 1.38% for $b(z) \propto \tanh(z/h)$.

#### Combinations of trial errors

Screening each trial error alone is not enough. Two false accelerations can each lie mostly outside $G$ while their sum lies inside it. The table compares the largest absorption of any one of three trial errors with the largest over all their linear combinations. The three are $b \propto z$, $b \propto \tanh(z/h)$ and a small change in scale height, $b \propto z\,\mathrm{sech}^2(z/h)$. The bank is the fixed-potential one above, with both populations.

| Weighting | Modes $M$ | Largest, each alone | Largest, any combination |
|---|---|---|---|
| Unweighted $L^2$ | 4 | 0.23% | 1.19% |
| Unweighted $L^2$ | 8 | 1.99% | 7.45% |
| Unweighted $L^2$ | 12 | 7.96% | 29.20% |
| Poisson $1/f$ | 4 | 0.78% | 1.75% |
| Poisson $1/f$ | 8 | 1.48% | 4.63% |
| Poisson $1/f$ | 12 | 5.78% | 13.23% |

At $M = 12$ the combined figure is 2 to 4 times the largest single one. These figures had been seen when the [50% ceiling](#stage-4-protocol) was set.

#### Self-gravitating check

On a smaller six-sample self-gravitating bank (breathing and mixed 2 km/s kicks at $t \in \{100, 200, 300\}$ Myr, without uniform kicks, $n_\text{particles} = 40{,}000$):

| Populations | Modes $M$ | $b(z) \propto z$ absorption | Angle |
|---|---|---|---|
| Cold only | 1 | 0.33% | 86.69° |
| Cold only | 2 | 0.34% | 86.66° |
| Cold only | 4 | 0.96% | 84.36° |
| Cold only | 6 | 2.19% | 81.49° |
| Cold + hot | 1 | 1.77% | 82.36° |
| Cold + hot | 2 | 1.90% | 82.08° |
| Cold + hot | 4 | 18.87% | 64.25° |
| Cold + hot | 6 | 18.91% | 64.23° |

With only breathing and mixed kicks over 100 to 300 Myr, two-population absorption rises to 18.91% (still well below 100%, so Theorem 1 still passes). It exceeds the single-population value for this small bank because the hot population’s smoother response aligns more closely with $b(z)\,\partial_v f_\text{hot}$. Stage 4 should therefore measure absorption on the exact target simulation family and weighting used for inference.

### C4: Nonlinear winding phase spiral

A spiral family parametrised freely by age $\tau$ and phase $\phi_0$ is **nonlinear**, so Theorem 1 does not apply directly. As an illustrative local check, the 2D tangent space of a 2 km/s breathing kick at $t = 200$ Myr (rate and derivative with respect to age) absorbs only 0.15% of $b(z) \propto z$. Global uniqueness would require checking pairwise differences across the whole $(\tau, \phi_0)$ manifold.

## Decision: adopting C3b for H3

**C3b** is adopted as the H3 disturbance class for model 5 in Stage 4 ([#90](https://github.com/Joe-Heffer/dualgrav/issues/90)).

### Why C3b

* **Linearity.** C3b is a finite-dimensional linear space $G$, so Theorem 1 of [Uniqueness proofs](uniqueness.md) applies directly. C4 would need nonlinear checks, as would other fits of a spiral’s shape, such as [Widmark et al. (2021)](https://arxiv.org/abs/2102.08955)
* **Physical coverage.** Unlike C3a with $n \ge 2$ (where $\int v g_k\,dv = 0$), C3b represents the mean-velocity rate $-\partial u_k/\partial t$ that drives the main Jeans disequilibrium error, and covers both bending and breathing modes
* **Uniqueness under shared parameters.** Unlike C1 (100% absorption by Theorem 2) and C2 (100% absorption for breathing), linking populations with shared mode amplitudes gives low absorption of halo, disc and scale-height trial errors in the fixed potential. With self-gravity, only the halo error has been tested

### Literature context

* [An et al. (2021)](https://arxiv.org/abs/2106.05981) show when a steady distribution fixes the acceleration. They treat one population. Theorem 1 covers several populations with rates of change in a linear class $G$
* [Kipper et al. (2021)](https://arxiv.org/abs/2106.07076) fit a local acceleration field with a term for change with time. This project’s reading is that any such term needs a check that it cannot absorb a false acceleration
* [Widrow et al. (2014)](https://arxiv.org/abs/1404.4069) show that a passing satellite can excite bending and breathing. [Banik, Widrow and Dodelson (2017)](../literature/banik-widrow-dodelson-2017.md) give tracer populations of different dispersions the same form of perturbation. Sharing amplitudes across populations is this project’s assumption, and neither paper tests it
* [Asano and Antoja (2026)](https://arxiv.org/abs/2510.11801) find that self-gravity delays the winding of the phase spiral. C3b must therefore be built and screened on the target self-gravitating model, and not in a fixed potential alone

### Stage 4 protocol

* **Subspace construction.** Build $G = \operatorname{span}\{\Phi_1, \dots, \Phi_M\}$ via SVD of a training bank of multi-population rate fields $\partial_t f_k$ from kick and forcing responses, with amplitudes shared across populations. Keep the training bank strictly separate from held-out test runs
* **Pre-inference uniqueness screen.** Before any held-out Stage 4 run, report both the Theorem 1 rank check and the weighted absorption fraction $A(b; G)$ (with principal angle) under the exact inference weighting (such as Poisson $1/f$ or fixed quadrature), separately for one population and for all populations combined
* **Trial errors and ceiling.** Screen against physically relevant trial errors $b(z)$: linear halo density ($b \propto z$), disc surface density ($b \propto \tanh(z/h)$) and disc scale height ($b \propto z\,\mathrm{sech}^2(z/h)$). Reject any basis size $M$ or training bank that absorbs more than 50% of any linear combination of them, with all populations combined. This covers each trial error alone. Report the figures for each alone beside it. The single-population figures are for comparison only. If no basis passes, report a range only
* **Why combinations.** The fit can vary the trial errors together, so the largest absorption over their combinations is the one that limits it
* **What the ceiling allows.** At 50%, half of the squared signal is left. If the weights match the noise, the uncertainty on the size of $b$ is $1/\sqrt{1 - A} \approx 1.4$ times what it would be without the disequilibrium term. At 90% it would be 3.2 times. Passing the screen does not show that model 5 is precise
* **What had been seen.** The ceiling is a judgement. It was first proposed at 90%, for each trial error alone, with the single-error tables on this page already calculated. The project owner set it at 50%, for any combination, on 28 December 2026, after the table of combinations had been seen. The largest figure there with both populations is 29.2%, so no basis tested so far with both populations changes from pass to fail. No Stage 4 run had been made
* **Sensitivity and out-of-class tests.** Repeat model 5 with at least two distinct training banks and report how the inferred acceleration changes. Test model 5 on disturbances outside the training bank (such as held-out forcing periods or larger nonlinear amplitudes) to measure model-mismatch bias
* **Still to fix.** The class is named, but its parameters are not. Before any held-out Stage 4 run, record the kicks, forcing periods, strengths and ages in each training bank, the basis size $M$ or the rule for choosing it, and the inference weighting

## What this does not show

* These tests use noiseless 1D phase-space densities on a moderate grid ($33 \times 121$). Finite Gaia star counts and measurement errors will broaden the effective principal angles.
* C3b assumes real disturbances are well approximated by a linear combination of the training bank’s modes. A perturbation outside that span causes model-mismatch bias rather than subspace degeneracy.
* Except in the table of combinations, the unweighted $L^2$ inner product used here differs from the Poisson $1/f$ weighting of likelihood fits. Absorption fractions depend on the chosen weight.
* The self-gravity check uses only six snapshots over 100 to 300 Myr and 40,000 particles per population, so it is illustrative rather than converged. It tests only $b \propto z$.
* No bank here includes a continuing force, although the Stage 4 protocol requires forcing responses.
