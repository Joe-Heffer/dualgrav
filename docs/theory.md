# Theory

This page covers motion perpendicular to the plane, in one dimension. It summarises the theory section of the [plan](plan/theory.md), which has the details and further cases.

| Symbol | Meaning |
|---|---|
| z, v | Height and vertical velocity |
| f(z, v, t) | Density of stars in height and velocity |
| ν | Number density of stars at a height |
| u | Mean vertical velocity |
| σ | Velocity dispersion |
| a | Vertical acceleration |

## The steady-state estimate

Stars rarely collide, so f follows the collisionless Boltzmann equation:

    ∂f/∂t + v ∂f/∂z + a ∂f/∂v = 0

A snapshot gives the last two gradients, but not ∂f/∂t. Setting ∂f/∂t = 0 gives an estimate at each height and velocity:

    a_estimated = −v (∂f/∂z) / (∂f/∂v)

In a steady state this is the same at every velocity. Any variation with velocity is a sign of disequilibrium, selection or method error.

## The size of the error

Averaging over velocity gives one acceleration for each height. The error then depends on how the average is made.

For a least-squares fit to a roughly Gaussian velocity distribution:

    a_estimated = a_true − ∂u/∂t

For the Jeans equation with the mean velocity subtracted, which is the main form used here:

    a_estimated = a_true − ∂u/∂t − u ∂u/∂z

For the Jeans equation using ⟨v²⟩, without subtracting the mean:

    a_estimated = a_true − ∂u/∂t − u ∂(ln ν)/∂t

The error depends on both the method and the population. Populations must be compared using the same method.

## When two populations differ

Suppose each population starts as a function of the same vertical energy. All stars then follow the same orbits, so the estimates at each point in height and velocity are identical after the disturbance. The populations differ only in how they weight velocity.

In this case, a second population adds coverage and precision, but no new kind of information. In three dimensions the argument may fail. That has not been tested yet.

## Errors that both populations share

If the whole disc is pushed one way inside a halo of uniform density, it moves as a rigid body. Every population has the same ∂u/∂t. With least squares, or the Jeans equation with the mean subtracted, the errors are equal and the difference is zero.

True gravity reverses sign across the plane, and this error does not. Averaging the two sides therefore removes it. A breathing error reverses sign like gravity, so averaging does not help.

## Why extra assumptions are needed

If the rate of change of each population is unknown, any acceleration fits a single snapshot. Adding more populations does not change this. A unique answer needs a limit on how the stars may be changing, and that limit must come from outside the snapshot.

## Selection errors

If a survey misses stars in a way that varies with height, and the model does not allow for it, it creates a false acceleration:

    false acceleration ≈ σ² ∂/∂z ln(S_true / S_model)

Here S is the fraction of stars observed. The same mistake affects a hot population more than a cold one, so it can look like disequilibrium.
