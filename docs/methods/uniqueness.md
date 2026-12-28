# When one snapshot fixes the acceleration

This page proves the results stated on the theory page under [What a second population adds](../project/theory.md#what-a-second-population-adds) and [When one snapshot fixes the acceleration](../project/theory.md#when-one-snapshot-fixes-the-acceleration), and lists every assumption.

**Status:** written with AI help, and not yet checked by a person. A [Lean proof](#the-lean-proof) covers most of it. Do not claim that the argument is new until the [literature checks](https://github.com/Joe-Heffer/dualgrav/issues/1) are done.

## Setting

Positions $x$ lie in an open region $\Omega$ of $\mathbb{R}^d$, and velocities $v$ in all of $\mathbb{R}^d$. The toy models have $d = 1$, with $x = z$. There are $K$ populations. The snapshot is taken at one time, and everything below refers to that time unless it says otherwise.

| Symbol | Meaning |
|---|---|
| $f_k(x, v)$ | Density of population $k$, known from the snapshot |
| $g_k(x, v)$ | Its rate of change $\partial f_k/\partial t$, unknown |
| $a(x)$ | Acceleration, unknown |
| $A$ | The set of accelerations that are allowed |
| $B$ | The set of differences between allowed accelerations |
| $G$ | The set of rates $(g_1, \ldots, g_K)$ that are allowed |

An acceleration $a$ in $A$ **fits the snapshot** if there are rates in $G$ with

$$
g_k + v\cdot\nabla_x f_k + a\cdot\nabla_v f_k = 0 \qquad \text{for every } k
$$

### Assumptions

1. **Same field.** Every population feels the same $a$, which depends on position and not on velocity. Stars do not collide, and none are born or lost at the time of the snapshot
2. **Perfect data.** Each $f_k$ is known exactly at every velocity and at every position in $\Omega$, with selection already corrected
3. **Smoothness.** Each $f_k$ has continuous first derivatives. Accelerations and rates are continuous
4. **Linear classes.** $G$ is a linear space, so it includes zero rates. $A$ is a fixed acceleration plus a linear space $B$
5. **At least one fit.** Some acceleration in $A$ fits the snapshot. This holds if the true acceleration is in $A$ and the true rates are in $G$

Each result says which of these it uses. The classes $A$ and $G$ must be chosen without using the unknown rates. $G$ may depend on the snapshot.

### Which changes in acceleration are allowed

* **One dimension.** On an interval, $B$ is every continuous $b(z)$. Each one is the gradient of a potential, so requiring a potential adds nothing
* **Three dimensions.** Gravity comes from a potential, so $B$ is every $b = -\nabla\psi$, where $\psi$ has continuous first derivatives. If the test passes for every continuous vector field, it also passes for these. The reverse can fail
* **Symmetry.** Assuming a symmetry, such as an axisymmetric potential, makes $B$ smaller. The test is then easier to pass, and the answer depends on that assumption

## The joint test

**Theorem 1.** Use assumptions 1 to 4. Let $N$ be the set of $b$ in $B$ with

$$
\left(b\cdot\nabla_v f_1, \ldots, b\cdot\nabla_v f_K\right) \in G
$$

1. If $N$ contains only zero, at most one acceleration fits the snapshot.
2. If $a^*$ fits, the accelerations that fit are exactly $a^* + b$ for $b$ in $N$.

With assumption 5 as well, the acceleration is therefore unique if and only if $N$ contains only zero.

**Proof.** Suppose $a^*$ fits with rates $g^*$, and $a$ fits with rates $g$. Let $b = a - a^*$, which is in $B$. Subtracting the two equations gives

$$
b\cdot\nabla_v f_k = g^*_k - g_k \qquad \text{for every } k
$$

The right side is in $G$ because $G$ is linear, so $b$ is in $N$. If $N$ contains only zero, then $a = a^*$. This proves part 1 and half of part 2.

For the other half, take any $b$ in $N$. The acceleration $a^* + b$ is in $A$. It fits with rates $g^*_k - b\cdot\nabla_v f_k$, which are in $G$ because $G$ is linear. ∎

### Why a fit must exist

Without assumption 5, the test can pass when no acceleration fits. Take one population in one dimension, with $f = n(z)\,e^{-(v - u_0)^2/2}$, constant $u_0 \neq 0$, $n(z) > 0$ everywhere in $\Omega$, and $n' \neq 0$ at some height. Allow only zero rates. Then $b\,\partial f/\partial v = 0$ forces $b = 0$, so the test passes. At that height, a fit would need

$$
a = \frac{v}{v - u_0}\,\frac{n'}{n}
$$

at every $v \neq u_0$. This depends on $v$, so there is none. A pass therefore means ‘at most one’. Data that no allowed acceleration fits show that an assumption is wrong.

### If the classes are not linear

For any sets $A$ and $G$, if $a^*$ fits with rates $g^*$, then $a^* + b$ also fits exactly when it is in $A$ and some allowed rates equal $g^*_k - b\cdot\nabla_v f_k$. In the linear case, this does not depend on $a^*$ or $g^*$. In general it does, so the test must be repeated for each candidate.

* **A fixed form with a few parameters**, such as a winding spiral, is usually not linear in its parameters. Theorem 1 does not cover it directly. If the differences between allowed rates all lie in a linear space, and the test passes for that space, there is still at most one answer
* **A limit on the size of the rates** gives a convex $G$. If $A$ is convex too, so is the set of accelerations that fit. It is a range, and in general not a single value
* **A positive mass density** makes $A$ convex but not linear. Part 1 still holds, with $B$ taken as the linear space spanned by the differences. A failed test then does not prove that a second acceleration is allowed

### Special cases

**Free rates.** If $G$ is every set of continuous rates, every acceleration in $A$ fits. Choose $g_k = -v\cdot\nabla_x f_k - a\cdot\nabla_v f_k$. More populations do not help.

**Steady state.** Use assumptions 1 to 4, and let $G$ contain only zero. Suppose also that:

* Each $f_k(x, v) \ge 0$, and its integral over velocity is finite at each position
* The positions where at least one population has stars are dense in $\Omega$. Population $k$ **has stars** at $x$ if $\int f_k(x, v)\,d^dv > 0$. Because $f_k$ is continuous and not negative, this is the same as $f_k(x, v) > 0$ at some $v$

Then at most one acceleration fits.

*Proof.* Suppose $b\cdot\nabla_v f_k = 0$ for every $k$, and $b(x) \neq 0$ at some $x$. By continuity $b$ is non-zero nearby, so we can choose $x$ where some population $k$ has stars. At that $x$, $f_k$ is constant along every line in velocity parallel to $b(x)$. It is positive at some velocity, and so throughout a small ball around it, because it is continuous. It is then positive, with a fixed lower limit, along a tube of infinite length. Since $f_k \ge 0$ elsewhere, its integral is infinite, which contradicts the assumption that it is finite. So $N$ contains only zero, and Theorem 1 gives the result. ∎

**An unknown shared acceleration.** If $G$ contains $(c\cdot\nabla_v f_1, \ldots, c\cdot\nabla_v f_K)$ for some non-zero $c$ in $B$, the test fails with $b = c$. This is true for any velocity distributions. The isothermal example on the theory page is one case.

**Classes that link populations.** Let $G_k$ be the rates that $G$ allows for population $k$ alone. If $b$ is in $N$, it also fails the test for each population alone. If any single population passes with its $G_k$, the joint test therefore passes. The reverse is false. As an artificial example, let $G$ be every $(h\,\partial f_1/\partial v,\, -h\,\partial f_2/\partial v)$ with $h(z)$ continuous. Each population fails alone. Together they need $b = h$ and $b = -h$ wherever both velocity gradients are non-zero, so $b = 0$ if such velocities exist at every height.

## Populations that share contours

The next results need one more assumption:

6. **Shared contours.** At the snapshot, $f_k = F_k(Q)$ for every $k$. The same $Q(x, v)$ serves every population. $Q$ and each $F_k$ have continuous first derivatives

**Theorem 2.** Use assumptions 1 to 3 and 6. Let $G$ be every set of rates $(F_1'(Q)\,h, \ldots, F_K'(Q)\,h)$, where $h(x, v)$ is continuous. This is a free $\partial Q/\partial t = h$. Then every acceleration in $A$ fits the snapshot, for any number of populations.

**Proof.** By the chain rule, the equation for population $k$ is

$$
F_k'(Q)\left(h + v\cdot\nabla_x Q + a\cdot\nabla_v Q\right) = 0
$$

For any $a$, the choice $h = -v\cdot\nabla_x Q - a\cdot\nabla_v Q$ is continuous and solves it for every $k$ at once. ∎

**Corollary: extra populations do not help, even if $h$ is limited.** Use assumptions 1 to 4 and 6. Suppose $h$ must lie in a linear space $H$ of continuous functions, and one population has $F_j'(Q) \neq 0$ at every point. $G$ is every $(F_1'(Q)\,h, \ldots, F_K'(Q)\,h)$ with $h$ in $H$. It is a linear space because $H$ is, as assumption 4 requires. The rest of assumption 4, that $A$ is a fixed acceleration plus a linear space $B$, has to be assumed separately. Theorem 1 then applies.

For $b$ in $B$, $b$ is in $N$ if and only if $b\cdot\nabla_v Q$ is in $H$. This does not involve the other populations, so the test on population $j$ alone gives the same result as the joint test.

**Proof.** A member $b$ of $B$ is in $N$ if and only if some $h$ in $H$ has $F_k'(Q)\,(b\cdot\nabla_v Q - h) = 0$ for every $k$. For population $j$ this forces $h = b\cdot\nabla_v Q$, which then solves the equation for all the others. ∎

An isothermal population has $F = C\,e^{-Q/\sigma^2}$, whose derivative is never zero. In such a class, the limit on $h$ has to fix the acceleration. A second population can still reduce noise.

**Theorem 3: pointwise estimates agree.** Use assumptions 1 to 3 and 6, with $d = 1$. Wherever $\partial f_k/\partial v \neq 0$,

$$
-v\,\frac{\partial f_k/\partial z}{\partial f_k/\partial v} = -v\,\frac{\partial Q/\partial z}{\partial Q/\partial v}
$$

so all populations for which this holds at a point give the same estimate there. If contours are shared over a time interval with fixed $F_k$ and a differentiable $Q$, they also share the error

$$
a_\text{estimated} - a_\text{true} = \frac{\partial Q/\partial t}{\partial Q/\partial v}
$$

**Proof.** $\partial f_k/\partial v = F_k'(Q)\,\partial Q/\partial v$ is non-zero, so both factors are. $F_k'(Q)$ cancels from the ratio. For the error, divide the Boltzmann equation by $\partial f_k/\partial v$, which gives an error of $(\partial f_k/\partial t)/(\partial f_k/\partial v)$. The same factor cancels. ∎

In three dimensions, one point in position and velocity gives one equation for the three components of $a$, namely $a\cdot\nabla_v Q = -v\cdot\nabla_x Q$ in a steady state. Every population with $F_k'(Q) \neq 0$ there gives the same equation.

### When contours are shared

The populations must have moved in the same way since the starting time. This is a condition on where the stars seen in the snapshot came from. Velocities have no upper limit, so if $\Omega$ has an edge, some of the fast stars now inside it were outside it earlier. The acceleration must therefore be defined on a larger region.

**Lemma.** Let the starting time be $t_0$ and the snapshot time be $t_1$. Let $D$ be an open region of $\mathbb{R}^d$ that contains $\Omega$, and let $U$ be an open set of positions and velocities in $\Omega \times \mathbb{R}^d$. Suppose that:

* **Same motion.** Between $t_0$ and $t_1$, every population moves in the same acceleration $a(x, t)$, with no births or losses. On $D$, $a$ and its first derivatives in $x$ are continuous in $x$ and $t$
* **Orbits can be traced back.** From every point of $U$ at $t_1$, the orbit traced backwards exists until $t_0$, and its position stays in $D$
* **Same starting quantity.** At $t_0$, $f_k = F_k(E)$ for every $k$ on $D \times \mathbb{R}^d$, with the same $E(x, v)$. $E$ and each $F_k$ have continuous first derivatives
* **Smooth solution.** Each $f_k(x, v, t)$ has continuous first derivatives and obeys the collisionless Boltzmann equation on $D \times \mathbb{R}^d$ from $t_0$ to $t_1$

Then there is one $Q(x, v)$ on $U$, with continuous first derivatives, such that $f_k = F_k(Q)$ on $U$ at the snapshot for every $k$, with the same $F_k$. If $U = \Omega \times \mathbb{R}^d$, this is assumption 6.

**Proof.** Let $\psi$ carry each point of $U$ back along its orbit to its position and velocity at $t_0$. By the second condition, $\psi$ is defined on all of $U$ and its values lie in $D \times \mathbb{R}^d$. It is the same for every population. It has continuous first derivatives, because $a$ has them in $x$. The Boltzmann equation keeps $f_k$ constant along each orbit, so $f_k = F_k(E\circ\psi)$ on $U$ at $t_1$. Take $Q = E\circ\psi$. ∎

* **When all velocities are covered.** $U = \Omega \times \mathbb{R}^d$ is allowed if $D = \mathbb{R}^d$ and $a$ grows no faster than in proportion to distance, so that $|a(x, t)| \le \alpha + \beta|x|$ for fixed $\alpha$ and $\beta$. No orbit then reaches infinity in a finite time. A disc of finite surface density in a uniform halo meets this limit in one dimension
* **When only some are covered.** If $U$ is smaller, contours are shared on $U$ only. Theorem 3 holds at each point of $U$. Theorem 2 and its corollary hold if the equations, the rates and $h$ are all restricted to $U$. Nothing is shown about the rest of the snapshot
* **Self-gravity is covered.** The proof uses only that all populations feel the same $a(x, t)$, whatever produces it
* **Sudden kicks are covered** if every star at a position gets the same change of velocity, and that change has continuous first derivatives in $x$ on $D$. The ‘smooth solution’ condition then applies between kicks, and each kick carries $f_k$ with the stars. Undoing the kick is one more map in $\psi$
* **It can fail** if populations start as functions of different quantities, or if stars are born or enter after the disturbance

## The Lean proof

`lean/Dualgrav/Uniqueness.lean` proves these statements for any set of populations. Positions and velocities can have any number of dimensions, except in Theorem 3.

| Written claim | Lean |
|---|---|
| Theorem 1, part 1 | `at_most_one` |
| Theorem 1, part 2 | `fits_iff` |
| Theorem 1 with assumption 5 | `unique_iff` |
| Steady state | `steady_passes` |
| An unknown shared acceleration | `fails_of_shared_acceleration` |
| A single population that passes makes the joint test pass | `joint_passes_of_single` |
| Theorem 2 | `free_contours_fit` |
| Corollary to Theorem 2 | `extra_populations_do_not_help` |
| Theorem 3 | `pointwise_eq` and `pointwise_error` |
| The lemma on when contours are shared, classes that are not linear, and the two examples | Not covered |

* **Time limit.** One hour, set before work on the Lean proof began. It compiled within the limit
* **Densities that are not negative.** `steady_passes` does not assume $f_k \ge 0$, because in Lean a finite integral means that $|f_k|$ has one. It takes ‘has stars’ to mean that $f_k \neq 0$ at some velocity. For $f_k \ge 0$ this is the definition above
* **Smoothness.** The Lean proof of Theorem 1 does not use smoothness. Smoothness gives the equation its meaning, because Lean gives a slope the value zero where there is none
* **What a class is.** $B$ and $G$ are any linear spaces of functions. Lean does not require their members to be continuous, or $b$ to be the gradient of a potential, except where a theorem says so
* **Checking the statements.** Lean shows that each theorem follows from its assumptions. A person still has to compare the statements with this page

## What this does not show

* **Unique does not mean well measured.** The results use perfect data. With noise, a class that passes can still allow a wide range of accelerations. That needs a separate test
* **It does not show that any class is right.** If the true rates are not in $G$, the one acceleration that fits can be wrong
* **It covers one snapshot in one region.** Nothing is shown about positions with no data. Where velocities are missing, $N$ must be found with the equations at the observed velocities only
* **The one-dimensional case leaves out coupling** between vertical and other motion. In the Galaxy, that would act as an extra term

`tests/test_symbolic.py` checks the two examples and the algebra of Theorems 2 and 3 and the corollary to Theorem 2. It does not check the logic of the proofs. The [Lean proof](#the-lean-proof) does, for the results listed there.

## Proposed change to the theory page

The theory page defines the research, so it has not been edited. The proposal is to replace its statement of the joint test, from ‘**The joint test.**’ to the displayed condition, with this:

> **The joint test.** Suppose the allowed sets $(g_1, \ldots, g_K)$ form a linear space $G$, and the allowed changes in acceleration form a linear space $B$. In one dimension $B$ is every continuous $b(z)$. In three it is every gradient of a potential. Suppose also that at least one allowed acceleration fits the snapshot. It is unique if and only if no non-zero $b$ in $B$ has
>
> $$
> \left(b\cdot\nabla_v f_1, \ldots, b\cdot\nabla_v f_K\right) \in G
> $$
>
> If the test passes but the existence of a fit is not assumed, there is at most one.

Two further changes go with it:

* Replace the last sentence of that section, which says that a full proof is needed, with a link to this page
* Add to the first bullet: ‘If the change in $Q$ is limited instead of free, one population whose density always varies with $Q$ gives the same result as several.’
