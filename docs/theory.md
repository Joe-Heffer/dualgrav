# Theory

This page covers motion perpendicular to the plane, in one dimension. It summarises the theory section of the [plan](plan/theory.md), which has the details and further cases.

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

For the Jeans equation with the mean velocity subtracted, which is the main form used here:

$$
a_\text{estimated} = a_\text{true} - \frac{\partial u}{\partial t} - u\,\frac{\partial u}{\partial z}
$$

For the Jeans equation using $\langle v^2\rangle$, without subtracting the mean:

$$
a_\text{estimated} = a_\text{true} - \frac{\partial u}{\partial t} - u\,\frac{\partial \ln\nu}{\partial t}
$$

The error depends on both the method and the population. Populations must be compared using the same method.

## When two populations differ

Suppose each population starts as a function of the same vertical energy. All stars then follow the same orbits, so the estimates at each point in height and velocity are identical after the disturbance. The populations differ only in how they weight velocity.

In this case, a second population adds coverage and precision, but no new kind of information. In three dimensions the argument may fail. That has not been tested yet.

## Errors that both populations share

If the whole disc is pushed one way inside a halo of uniform density, it moves as a rigid body. Every population has the same $\partial u/\partial t$. With least squares, or the Jeans equation with the mean subtracted, the errors are equal and the difference is zero.

True gravity reverses sign across the plane, and this error does not. Averaging the two sides therefore removes it. A breathing error reverses sign like gravity, so averaging does not help.

## Why extra assumptions are needed

If the rate of change of each population is unknown, any acceleration fits a single snapshot. Adding more populations does not change this. A unique answer needs a limit on how the stars may be changing, and that limit must come from outside the snapshot.

[An et al. (2021)](https://arxiv.org/abs/2106.05981) show when a steady distribution fixes the acceleration. The extension to several populations is this project’s own argument, set out in the [plan](plan/theory.md#when-one-snapshot-fixes-the-acceleration). It still needs a [full proof](https://github.com/Joe-Heffer/dualgrav/issues/32).

## Selection errors

If a survey misses stars in a way that varies with height, and the model does not allow for it, it creates a false acceleration:

$$
\text{false acceleration} \approx \sigma^2\,\frac{\partial}{\partial z}\ln\frac{S_\text{true}}{S_\text{model}}
$$

Here $S$ is the fraction of stars observed. The same mistake affects a hot population more than a cold one, so it can look like disequilibrium.
