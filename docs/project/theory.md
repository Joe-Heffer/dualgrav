# Theory

This page covers motion perpendicular to the plane, in one dimension.

| Symbol | Meaning |
|---|---|
| $z$, $v$ | Height and vertical velocity |
| $f(z, v, t)$ | Density of stars in height and velocity |
| $\nu$ | Number density of stars at a height |
| $u$ | Mean vertical velocity |
| $\sigma$ | Velocity dispersion |
| $a$ | Vertical acceleration |

## The steady-state estimate

Stars rarely collide, so $f$ follows the collisionless Boltzmann equation ([Read (2014)](https://arxiv.org/abs/1404.1938)):

$$
\frac{\partial f}{\partial t} + v\,\frac{\partial f}{\partial z} + a\,\frac{\partial f}{\partial v} = 0
$$

A snapshot gives the last two gradients, but not $\partial f/\partial t$. Setting $\partial f/\partial t = 0$ gives an estimate at each height and velocity:

$$
a_\text{estimated} = -v\,\frac{\partial f/\partial z}{\partial f/\partial v}
$$

In a steady state this is the same at every velocity. Any variation with velocity is a sign of disequilibrium, selection or method error.

## The size of the error

Averaging over velocity gives one acceleration for each height. The error then depends on how the average is made.

For a least-squares fit to a roughly Gaussian velocity distribution:

$$
a_\text{estimated} = a_\text{true} - \frac{\partial u}{\partial t}
$$

After a breathing kick the velocities can be far from Gaussian, and this formula can be wrong by as much as the error itself. The [general formula](../methods/error-formulae.md#least-squares) still holds.

For the Jeans equation with the mean velocity subtracted, which is the main form used here:

$$
a_\text{estimated} = a_\text{true} - \frac{\partial u}{\partial t} - u\,\frac{\partial u}{\partial z}
$$

For the Jeans equation using $\langle v^2\rangle$, without subtracting the mean:

$$
a_\text{estimated} = a_\text{true} - \frac{\partial u}{\partial t} - u\,\frac{\partial \ln\nu}{\partial t}
$$

The error depends on both the method and the population. Populations must be compared using the same method.

The first formula assumes a least-squares fit. Deep Potential penalises the arcsinh of the absolute rate of change, which can give a different error. For a disc that moves as a rigid body, $\partial u/\partial z$ is zero. The first Jeans form then has the same error in every population, and the second does not.

## What a second population adds

The [steady-state estimate](#the-steady-state-estimate) can be made at a single point in height and velocity. Suppose each population starts as a function of the same vertical energy. All stars feel the same field, so each population remains a function of the same distorted quantity after the disturbance. The pointwise estimates are then identical, with or without self-gravity. The same applies to mean abundance.

In this case, the difference between populations comes only from how each one weights velocity. Two consequences follow:

* **One population could supply the same test.** In a steady state, the pointwise estimate does not depend on velocity at fixed height. Any dependence is a sign of disequilibrium, selection or method error.
* **A second population adds coverage and precision.** It adds no new contour shape.

The argument fails if the populations do not start as functions of the same energy. In 3D, coupling between radial and vertical motion, different birth radii and stars born after the disturbance could all cause this. The size of these effects is unknown, and Stage 1 tests it.

A [pointwise check](../results/early-checks.md#pointwise-and-abundance-check) on the toy model agrees with this argument.

## Errors that both populations share

If the whole disc is pushed one way inside a halo of uniform density, it moves as a rigid body. Every population has the same $\partial u/\partial t$. With least squares, or the Jeans equation with the mean subtracted, the errors are equal and the difference is zero.

True gravity reverses sign across the plane, and this error does not. Averaging the two sides therefore removes it. A breathing error reverses sign like gravity, so averaging does not help.

## When one snapshot fixes the acceleration

An et al. (2021) show that a known, steady distribution fixes the acceleration. If the rate of change is unknown, they find that the problem cannot be solved without further assumptions. They treat one population.

The same holds for several populations. Let $g_k = \partial f_k/\partial t$ for population $k$. If the $g_k$ are free, any acceleration fits the snapshot.

**The joint test.** Suppose the allowed sets $(g_1, \ldots, g_K)$ form a linear space $G$, and the allowed changes in acceleration form a linear space $B$. In one dimension $B$ is every continuous $b(z)$. In three it is every gradient of a potential. Suppose also that at least one allowed acceleration fits the snapshot. It is unique if and only if no non-zero $b$ in $B$ has

$$
\left(b\cdot\nabla_v f_1, \ldots, b\cdot\nabla_v f_K\right) \in G
$$

In one dimension, $b\cdot\nabla_v f_k$ is $b\,\partial f_k/\partial v$. If the test passes but the existence of a fit is not assumed, there is at most one.

Testing each population separately is not enough when the constraint links them.

* **One common disturbance does not pass** when every population is a function of the same distorted quantity $Q$. Changing $\partial Q/\partial t$ absorbs any change in acceleration, for any number of populations. If the change in $Q$ is limited instead of free, one population whose density always varies with $Q$ gives the same result as several.
* **Agreement does not limit the shared error.** Isothermal populations that all start to accelerate together look the same as a steady state in a different potential. The uniform kick with self-gravity is an example.
* **A limit on the size of $g_k$ gives a range.** It does not give a single answer, and the limit must come from outside the snapshot.

No paper found treats several populations with unknown rates of change. The search was targeted, and two likely sources have not been read.

The [full proofs](../methods/uniqueness.md) state every assumption, including smoothness. They have [not yet been checked by a person](https://github.com/Joe-Heffer/dualgrav/issues/32).

## Selection errors

If a survey misses stars in a way that varies with height, and the model does not allow for it, it creates a false acceleration:

$$
\text{false acceleration} \approx \sigma^2\,\frac{\partial}{\partial z}\ln\frac{S_\text{true}}{S_\text{model}}
$$

Here $S$ is the fraction of stars observed. The same mistake affects a hot population more than a cold one, so it can look like disequilibrium.
