# Theory

## Error in a steady-state estimate

For a population with mean velocity $u$, the steady-state estimate at a fixed point is

$$
a_\text{estimated} = a_\text{true} - \frac{\partial u}{\partial t}
$$

This holds for a roughly Gaussian velocity distribution. An estimate from the vertical Jeans equation has one more term, which depends on the form used. With the mean velocity subtracted, so that the equation uses the variance of velocity:

$$
a_\text{estimated} = a_\text{true} - \frac{\partial u}{\partial t} - u\,\frac{\partial u}{\partial z}
$$

Using $\langle v^2\rangle$ without subtracting the mean, where $\nu$ is the number density:

$$
a_\text{estimated} = a_\text{true} - \frac{\partial u}{\partial t} - u\,\frac{\partial \ln\nu}{\partial t}
$$

For a disc that moves as a rigid body, $\partial u/\partial z$ is zero. The first form then has the same error in every population, and the second does not.

The error therefore depends on the method as well as the population. Compare populations using the same method.

The first formula also assumes a least-squares fit. Deep Potential penalises the arcsinh of the absolute rate of change, which can give a different error.

## What a second population adds

At a single point in height and velocity, the steady-state estimate is

$$
a_\text{estimated} = -v\,\frac{\partial f/\partial z}{\partial f/\partial v}
$$

Suppose each population starts as a function of the same vertical energy. All stars feel the same field, so each population remains a function of the same distorted quantity after the disturbance. The pointwise estimates are then identical, with or without self-gravity. The same applies to mean abundance.

In this case, the difference between populations comes only from how each one weights velocity. Two consequences follow:

* **One population could supply the same test.** In a steady state, the pointwise estimate does not depend on velocity at fixed height. Any dependence is a sign of disequilibrium, selection or method error.
* **A second population adds coverage and precision.** It adds no new contour shape.

The argument fails if the populations do not start as functions of the same energy. In 3D, coupling between radial and vertical motion, different birth radii and stars born after the disturbance could all cause this. The size of these effects is unknown, and Stage 1 tests it.

## When one snapshot fixes the acceleration

An et al. (2021) show that a known, steady distribution fixes the acceleration. If the rate of change is unknown, they find that the problem cannot be solved without further assumptions. They treat one population.

The same holds for several populations. Let $g_k = \partial f_k/\partial t$ for population $k$. If the $g_k$ are free, any acceleration fits the snapshot.

**The joint test.** Suppose the allowed sets $(g_1, \ldots, g_K)$ form a linear class $G$. The acceleration is unique if and only if no non-zero $b(x)$ has

$$
\left(b\,\frac{\partial f_1}{\partial v}, \ldots, b\,\frac{\partial f_K}{\partial v}\right) \in G
$$

Testing each population separately is not enough when the constraint links them.

* **One common disturbance does not pass** when every population is a function of the same distorted quantity $Q$. Changing $\partial Q/\partial t$ absorbs any change in acceleration, for any number of populations.
* **Agreement does not limit the shared error.** Isothermal populations that all start to accelerate together look the same as a steady state in a different potential. The uniform kick with self-gravity is an example.
* **A limit on the size of $g_k$ gives a range.** It does not give a single answer, and the limit must come from outside the snapshot.

No paper found treats several populations with unknown rates of change. The search was targeted, and two likely sources have not been read.

The argument still needs a [full proof with every assumption stated](https://github.com/Joe-Heffer/dualgrav/issues/32).
