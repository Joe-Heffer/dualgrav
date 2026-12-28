# Rigid motion after a uniform kick

This page proves that, with self-gravity, a uniformly kicked disc in a uniform halo moves as a rigid body, and gives the error of each [estimator](estimators.md) while it does. It is the reason that [the population difference misses a uniform kick completely](../results/toy-models.md#averaging-the-two-sides-of-the-plane).

**Status:** written with AI help, and not yet checked by a person. A [Lean proof](#the-lean-proof) covers most of it.

## Setting

Motion is in one dimension, along height. The symbols are those of the [theory page](../project/theory.md), with these additions:

| Symbol | Meaning |
|---|---|
| $F_k(x, w)$ | Density of population $k$ in height and velocity before the kick, weighted by mass |
| $\rho(x) = \sum_k \int F_k\,dw$ | Mass density of the disc before the kick |
| $a_\text{disc}(x)$ | The disc’s own pull before the kick |
| $h(z)$ | The halo’s pull |
| $\rho_h$ | Density of the halo |
| $\omega^2 = 4\pi G\rho_h$ | Square of the halo frequency, for a uniform halo |
| $a_0(x) = a_\text{disc}(x) + h(x)$ | Total acceleration before the kick |
| $Z(t)$ | Height of the disc’s centre after the kick |
| $x = z - Z$, $w = v - \dot Z$ | Height and velocity relative to the moving centre |

In one dimension, the disc’s pull is $2\pi G$ times the mass above minus the mass below:

$$
a_\text{disc}(z) = 2\pi G\left(\int_z^\infty \rho\,dy - \int_{-\infty}^z \rho\,dy\right)
$$

### Assumptions

1. **One dimension.** Vertical motion does not depend on the other directions
2. **Only gravity.** Stars do not collide, and none are born or lost. Every population feels the same acceleration
3. **Self-gravity.** The disc’s pull comes from its own stars, through the formula above. The populations together supply all of it
4. **A uniform halo that stays still.** $h(z) = -\omega^2 z$ at every height, and the halo does not respond to the disc. Theorem 1 only needs this at the heights that the disc reaches; Theorem 2 and the evenness lemma need it everywhere
5. **Equilibrium before the kick.** Each $F_k$ is steady in the acceleration $a_0$:

    $$
    w\,\frac{\partial F_k}{\partial x} + a_0(x)\,\frac{\partial F_k}{\partial w} = 0
    $$

6. **A uniform kick.** Every star’s velocity changes by the same $V_0$ at $t = 0$
7. **Smoothness and non-negativity.** Each $F_k \ge 0$ (so $\rho \ge 0$), each $F_k$ has continuous first derivatives, and $\rho$ is bounded and continuous, with a finite total mass
8. **Even in velocity.** $F_k(x, -w) = F_k(x, w)$. This follows from the others when $\omega > 0$, as [shown below](#why-the-distributions-are-even)

The populations need not be isothermal or start as functions of the same energy. The kick can have any size.

## The disc moves as a rigid body

**Theorem 1.** Use assumptions 1 to 7, with $\omega > 0$. Let

$$
Z(t) = \frac{V_0}{\omega}\sin\omega t, \qquad \text{so that } \ddot Z = -\omega^2 Z
$$

Then $f_k(z, v, t) = F_k(z - Z,\ v - \dot Z)$ solves the equations for every population, and starts as the kicked disc. When $\omega = 0$ (no halo), the same holds with $Z(t) = V_0 t$ and $\ddot Z = 0$.

**Proof.** At $t = 0$, $Z = 0$ and $\dot Z = V_0$, so $f_k = F_k(z, v - V_0)$. This is the kicked disc.

*Gravity.* Integrating $f_k$ over velocity gives a mass density of $\rho(z - Z)$. Moving the mass moves its pull, so the disc’s pull is $a_\text{disc}(z - Z)$. The total acceleration is

$$
a(z, t) = a_\text{disc}(x) - \omega^2(x + Z) = a_0(x) - \omega^2 Z \qquad (1)
$$

*Boltzmann equation.* By the chain rule, $\partial f_k/\partial t = -\dot Z\,\partial F_k/\partial x - \ddot Z\,\partial F_k/\partial w$. With $v = w + \dot Z$,

$$
\frac{\partial f_k}{\partial t} + v\,\frac{\partial f_k}{\partial z} + a\,\frac{\partial f_k}{\partial v}
= \left[w\,\frac{\partial F_k}{\partial x} + a_0(x)\,\frac{\partial F_k}{\partial w}\right]
- \left(\ddot Z + \omega^2 Z\right)\frac{\partial F_k}{\partial w}
$$

The square bracket is zero by assumption 5. The last bracket is zero because the centre oscillates at the halo frequency. ∎

### No other solution has the same start

**Theorem 2.** Use assumptions 1 to 7. Consider any solution that starts as the kicked disc, in which every star follows the equations of motion. It is the one in Theorem 1.

**Proof.** Label each star by $i$, with mass element $dm_i \ge 0$. Take $t \ge 0$ (the same argument runs backwards for $t < 0$). Let $\delta_i = |z_i^{(1)} - z_i^{(2)}|$ be the gap in height between star $i$ in the two solutions, and $\epsilon_i = |v_i^{(1)} - v_i^{(2)}|$ the gap in velocity. Both start at zero.

The disc’s pull is never larger in size than $2\pi G M$, where $M$ is the total mass, so the difference $\Delta a_\text{disc}$ between the two solutions is bounded by $4\pi G M$. Because the halo’s pull is linear, the signed gap $z_i^{(1)} - z_i^{(2)}$ obeys a harmonic oscillator forced by $\Delta a_\text{disc}$, so $\delta_i$ and $\epsilon_i$ stay bounded uniformly over all stars at any finite time. The integral $D(t) = \int(\delta_i + \epsilon_i)\,dm_i$ is therefore finite.

The disc’s pull on star $i$ is $-2\pi G\int \text{sgn}(z_i - z_j)\,dm_j$. It differs between the solutions only through stars $j$ whose order with star $i$ differs. For these, the distance $|z_i - z_j|$ in the rigid solution is at most $\delta_i + \delta_j$, so it is at most $2\delta_i$ or at most $2\delta_j$. The density in the rigid solution is at most $\rho_\text{max}$, so the mass within $2\delta_i$ of star $i$ is at most $4\rho_\text{max}\delta_i$. Integrating over both stars, and swapping their labels for the second case,

$$
\int \left|\Delta a_\text{disc}\right| dm_i \le 2\pi G \times 2 \times 8\rho_\text{max}\int\delta_i\,dm_i
$$

The halo’s pull differs by $\omega^2\delta_i$. So $D(t) \le C\int_0^t D\,ds$ with $C = 1 + \omega^2 + 32\pi G\rho_\text{max}$ in fixed units. Grönwall’s inequality then gives $D = 0$. Therefore $\delta_i = \epsilon_i = 0$ for almost every star, so the mass distribution agrees as a measure (giving the same cumulative mass and total acceleration everywhere, and the same density wherever it is continuous), and every star then follows the same orbit. ∎

### Why the distributions are even

**Lemma.** Under assumptions 1 to 5 and 7, with $\omega > 0$, each $F_k$ is even in $w$.

**Proof.** The disc’s pull does not increase with height, because $\rho \ge 0$, and the halo’s pull falls at the rate $\omega^2$. So $a_0$ falls steadily, and passes through zero at one height $x_0$. The potential of $a_0$ has a single minimum there and rises without limit on both sides. The minimum $(x_0, 0)$ is a fixed point (where $(x_0, -0) = (x_0, 0)$ trivially), and every other orbit is a closed curve of constant energy $w^2/2 + \Phi_0(x)$. The energy does not depend on the sign of $w$, so the orbit through $(x, w)$ also passes through $(x, -w)$. A steady $F_k$ is constant along each orbit. ∎

## The error of each estimator

Each estimator uses one snapshot and assumes a steady state. Take a snapshot at time $t$ and a height with stars. By equation (1), the true acceleration there is $a_0(x) - \omega^2 Z$.

### Least squares

**Theorem 3.** Use assumptions 1 to 8. Let the weight be any function of $f_k$ that is not negative, such as $1/f_k$ with a limit where $f_k$ is small. The limit may depend on height and time. Suppose that $W\,\partial F_k/\partial x\,\partial F_k/\partial w$ and $W(\partial F_k/\partial w)^2$ are finite in the Lebesgue sense (absolutely integrable) and that $\int W(\partial F_k/\partial w)^2\,dw > 0$. Then the estimate is $a_0(x)$, and

$$
\text{error} = \omega^2 Z = -\frac{d^2 Z}{dt^2}
$$

This is the same for every population, height and weight.

**Proof.** The estimate is

$$
a_\text{est} = -\frac{\int W\,v\,\frac{\partial f_k}{\partial z}\,\frac{\partial f_k}{\partial v}\,dv}{\int W\left(\frac{\partial f_k}{\partial v}\right)^2 dv}
$$

Change the variable to $w$, and put $v = w + \dot Z$ in the top integral:

$$
\int W\,w\,\frac{\partial F_k}{\partial x}\,\frac{\partial F_k}{\partial w}\,dw
+ \dot Z\int W\,\frac{\partial F_k}{\partial x}\,\frac{\partial F_k}{\partial w}\,dw
$$

$F_k$ is even in $w$, so $W$ and $\partial F_k/\partial x$ are even and $\partial F_k/\partial w$ is odd. The second integral is zero. In the first, assumption 5 gives $w\,\partial F_k/\partial x = -a_0\,\partial F_k/\partial w$, so it is $-a_0$ times the bottom integral. Hence $a_\text{est} = a_0(x)$. Subtracting the true acceleration gives $\omega^2 Z$. ∎

The estimator returns the gravity that the disc had before it was moved. What it misses is the halo’s pull on the displaced centre, which every star shares.

### Jeans

**Theorem 4.** Use assumptions 1 to 8. Suppose also that $F_k$, $wF_k$, $w^2F_k$ and $w\,\partial F_k/\partial w$ have finite integrals over velocity, that the mass density $\nu_k(x) = \int F_k\,dw$ can be differentiated, and that $\int w^2F_k\,dw$ can be differentiated under the integral. (If all stars in population $k$ share a mass, $\nu_k$ is proportional to their number density and the constant cancels in the Jeans ratios.) Where there are stars ($\nu_k > 0$), the error of `jeans_central` is $\omega^2 Z$, and the error of `jeans_raw` is

$$
\omega^2 Z + \dot Z^2\,\frac{\partial \ln\nu_k}{\partial x}
$$

**Proof.** Multiply the equation in assumption 5 by $w$ and integrate over $w$, by parts in the second term. Before the kick,

$$
\frac{\partial P_k}{\partial x} = a_0\,\nu_k, \qquad P_k = \int w^2 F_k\,dw \qquad (2)
$$

After it, the number density is $\nu_k(x)$. The mean velocity is $\dot Z$ at every height, because $F_k$ is even. For the same reason,

$$
\nu_k\langle v^2\rangle = \int (w + \dot Z)^2 F_k\,dw = P_k + \dot Z^2\nu_k
$$

Subtracting the square of the mean leaves $P_k$. By (2), `jeans_central` returns $a_0(x)$, and `jeans_raw` returns $a_0(x) + \dot Z^2\,\partial\ln\nu_k/\partial x$. Subtract the true acceleration from each. ∎

**Corollary.** At one height and time, the `jeans_raw` errors of populations 1 and 2 differ by

$$
\dot Z^2\left(\frac{\partial\ln\nu_1}{\partial x} - \frac{\partial\ln\nu_2}{\partial x}\right)
$$

They differ if and only if the disc is moving and the density gradients differ. For isothermal populations, $\partial\ln\nu_k/\partial x = a_0/\sigma_k^2$. The difference is then $a_0\,\dot Z^2\,(1/\sigma_1^2 - 1/\sigma_2^2)$. When $\sigma_1 \ne \sigma_2$ and $\omega > 0$ (so $a_0$ vanishes at one height), this is zero only at the disc’s centre and at the moments when the disc stops. The project’s [choice of Jeans form](estimators.md#the-two-jeans-forms) rests on this.

## If the halo is not uniform

**Theorem 5.** Use assumptions 1 to 3, 5 and 7, with any halo pull $h(z)$ that stays still and any centre motion $Z(t)$ that can be differentiated twice. The displaced disc $F_k(z - Z, v - \dot Z)$ is a solution if and only if

$$
\ddot Z = h(x + Z) - h(x) \qquad (3)
$$

at every time, at every $x$ where some $\partial F_k/\partial w$ is not zero.

**Proof.** Equation (1) becomes $a = a_0(x) + h(x + Z) - h(x)$. The rest of the proof of Theorem 1 leaves $\left(h(x + Z) - h(x) - \ddot Z\right)\partial F_k/\partial w$, which must be zero for every $k$, $x$, $w$ and $t$. ∎

**Corollary: only a uniform halo allows it.** Suppose $h$ can be differentiated and the disc starts at $Z = 0$ with $\dot Z = V_0 \ne 0$. If the disc moves rigidly, the halo’s density is the same at every height where the disc has stars.

**Proof.** At a height where some $F_k(x, w) \ne 0$, the integral $\int F_k(x, w)\,dw$ is finite (since $F_k \ge 0$ and $\rho$ is bounded), so $F_k(x, w)$ cannot be constant in $w$. Hence some $\partial F_k/\partial w$ is not zero, and (3) holds there. Its right side can be differentiated in time, and at $t = 0$ this gives $\dddot Z = V_0\,h'(x)$. The left side does not depend on $x$, so neither does $h'(x) = -4\pi G\rho_h(x)$. ∎

### What fails

To first order in $Z$, a halo that varies with height leaves a pull relative to the disc’s centre of mass of

$$
-4\pi G\,Z\left[\rho_h(x) - \bar\rho_h\right]
$$

where $\bar\rho_h$ is the halo’s density averaged over the mass of the disc. This changes with height, so it stretches or squeezes the disc. These steps then fail:

| Step | With a uniform halo | With a halo that varies with height |
|---|---|---|
| Halo’s pull on the moving disc | Adds the same $-\omega^2 Z$ at every height | Adds an amount that depends on height |
| Shape | Fixed, so the disc’s pull moves with it unchanged | Changes, so the disc’s own pull changes too |
| Motion of the centre | Oscillates at $\omega$, for any size of kick | Follows the average halo pull over the disc. This depends on its shape and on the size of the kick |
| Mean velocity | $\dot Z$ at every height and in every population | Can vary with height and between populations |
| Velocities | Even about the mean | Need not be even, so the second integral in Theorem 3 need not be zero |
| Least-squares and `jeans_central` errors | Equal for every population | Can differ between populations |
| Error across the plane | Same at every height, so averaging the two sides removes it | Can vary with height, so averaging can leave some |

Some things do not depend on the halo. The disc’s stars exert no net force on each other, so the centre of mass still moves with the average halo pull. The [error formulae](error-formulae.md) also hold, because they make no assumption about the halo.

This says which steps fail. It does not say how large the population difference becomes.

### Other assumptions that can fail

* **The disc’s potential is held fixed.** Assumption 3 fails, and the disc oscillates through its own gravity. The [toy models](toy-models.md) show large population differences in this case
* **The halo responds to the disc.** Its pull is then not $-\omega^2 z$
* **More than one dimension.** A real bend varies across the disc, so $Z$ depends on position. Where a bending wave varies with azimuth ($\partial u_z/\partial\phi \neq 0$), asymmetric drift gives cold and hot populations different mean rotation speeds $u_\phi$, so they advect through the wave at different rates. Even for a shared rigid bending wave, the azimuthal advection term in the [3D vertical Jeans equation](error-formulae.md#three-dimensional-terms-left-out) breaks the 1D cancellation by roughly $-(\Delta u_\phi/R)\,\partial u_z/\partial\phi$
* **The kick depends on height or on population.** The disc does not start as a displaced equilibrium

## The Lean proof

`lean/Dualgrav/RigidMotion.lean` proves these statements for any finite number of populations. Self-gravity is written out as the integrals above, and is not assumed to move with the disc.

| Written claim | Lean |
|---|---|
| Theorem 1 | `rigid_isSolution`, `uniform_kick`, and `uniform_kick_zero` ($\omega = 0$) |
| Theorem 2 | `lagrangian_unique`, `lagrangian_unique_all` (all $t \in \mathbb{R}$), `discForce_eq_discPull`, and `measure_ball_le_of_density`, using `gronwall_linear`, `gronwall_zero`, and `discForce_L1_le` |
| Lemma on evenness | `steady_even` (also shows evenness need not be assumed in Theorems 3 and 4 when $c \ge 0$, $q > 0$, $F_k \ge 0$ and total mass is finite) |
| Theorem 3 | `leastSquares_error` |
| Theorem 4 and its corollary | `jeansCentral_error`, `jeansRaw_error` and `jeansRaw_differs_iff` |
| Theorem 5 and its corollary | `rigid_isSolution_iff` and `rigid_halo_deriv_const` |
| The first-order pull and the table | Not covered |

* **Time limit.** Two hours, set before work on the first Lean proof began. It compiled within the limit. `steady_even`, `lagrangian_unique`, `lagrangian_unique_all`, `uniform_kick_zero`, `discForce_eq_discPull`, and `measure_ball_le_of_density` were added later
* **Integrals.** Lean gives an integral the value zero if it is not finite. The statements therefore match the written ones only when each population’s velocity integral $\int F_k\,dw$ is finite at every height and the total mass $\int \rho\,dx$ is finite
* **Hypotheses that differ from the written statement.** `leastSquares_error` does not require $W \ge 0$ (only evenness, non-zero denominator — which rules out a non-integrable denominator — and integrability of the cross term). `steady_even` does not require $\rho$ to be bounded or continuous, and avoids ODE orbit existence by differentiating along the energy-level branches $\pm\sqrt{2(E - \Phi(y))}$. `Moments` requires `number_diff` globally rather than only at $z - Z(t)$, and `steady_jeans` proves vanishing boundary terms from integrability of $F_k$, $wF_k$, and $w\,\partial F_k/\partial w$
* **What Lean does not cover for Theorem 2.** `lagrangian_unique` and `lagrangian_unique_all` prove uniqueness of measurable particle trajectories solving the 1D equations of motion for all $t \in \mathbb{R}$, assuming `HasDerivAt` for all real $t$. They show that `discForce` agrees everywhere (matching the constant $16|c|\rho_\text{max} = 32\pi G\rho_\text{max}$), rather than pointwise equality of $\rho$. `discForce_eq_discPull` and `measure_ball_le_of_density` connect the star measure to an integrable Lebesgue density `n` with upper bound $\rho_\text{max}$. Lean does not prove that every weak or distributional Eulerian solution to the Boltzmann equation is represented by such trajectories
* **Checking the statements.** Lean shows that each theorem follows from its assumptions. A person still has to compare the statements with this page

## What else checks this

* **Computer algebra.** `tests/test_symbolic.py` checks the algebra of Theorems 1, 3 and 4, that the disc’s pull moves with it, and that a cubic term in the halo’s pull breaks the motion
* **Simulation.** `tests/test_selfgravity.py` compares the simulated disc with Theorem 1, and all three errors with Theorems 3 and 4

## What this does not show

* **It does not show that real disturbances behave this way.** The halo is not exactly uniform, and the disc is not one-dimensional
* **A zero difference is not a small error.** The shared error $\omega^2 Z$ is what the comparison misses
* **It covers one kind of disturbance.** Nothing here applies to breathing or mixed kicks
* **It uses perfect data.** There is no noise, measurement error or selection effect
