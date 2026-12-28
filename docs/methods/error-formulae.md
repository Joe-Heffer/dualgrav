# Error formulae

This page derives the error of each [estimator](estimators.md) from the rate of change of the distribution, and says how the formulae are checked against the simulations.

## Assumptions

1. **Motion is one-dimensional.** Vertical motion does not depend on the other directions
2. **Stars do not collide, appear or disappear.** The density $f(z, v, t)$ then follows the [collisionless Boltzmann equation](../project/theory.md#the-steady-state-estimate)
3. **The acceleration $a(z, t)$ is the same at every velocity.** It may change with time, so the results hold with or without self-gravity
4. **$f$ falls to zero at high velocity,** fast enough that $v f$, $v^2 f$ and $v^3 f$ do too
5. **$f$ is smooth and is known exactly.** There is no sampling noise, measurement error or selection effect

No assumption is made about the size of the disturbance, or about the shape of the velocity distribution. Error means the estimate minus the true acceleration.

## Derivations

### Moments

Integrating the Boltzmann equation over velocity gives the continuity equation. Multiplying it by $v$ first gives the momentum equation. The terms in $\partial f/\partial v$ are integrated by parts, using assumption 4:

$$
\frac{\partial \nu}{\partial t} + \frac{\partial(\nu u)}{\partial z} = 0,
\qquad
\frac{\partial(\nu u)}{\partial t} + \frac{\partial(\nu\langle v^2\rangle)}{\partial z} = a\,\nu
$$

### Jeans, mean not subtracted

The estimate is $\frac{1}{\nu}\frac{\partial(\nu\langle v^2\rangle)}{\partial z}$. The momentum equation gives

$$
\text{error} = -\frac{1}{\nu}\frac{\partial(\nu u)}{\partial t}
= -\frac{\partial u}{\partial t} - u\,\frac{\partial \ln\nu}{\partial t}
$$

### Jeans, mean subtracted

Since $\sigma^2 = \langle v^2\rangle - u^2$, this estimate is the previous one minus $\frac{1}{\nu}\frac{\partial(\nu u^2)}{\partial z}$. The continuity equation turns that term into

$$
\frac{1}{\nu}\frac{\partial(\nu u^2)}{\partial z}
= \frac{u}{\nu}\frac{\partial(\nu u)}{\partial z} + u\,\frac{\partial u}{\partial z}
= -u\,\frac{\partial \ln\nu}{\partial t} + u\,\frac{\partial u}{\partial z}
$$

Subtracting it cancels the term in $\partial \ln\nu/\partial t$:

$$
\text{error} = -\frac{\partial u}{\partial t} - u\,\frac{\partial u}{\partial z}
$$

### Three-dimensional terms left out

The derivations above are one-dimensional. In cylindrical coordinates $(R, \phi, z)$, with $\sigma_{ij}^2 = \langle(v_i - u_i)(v_j - u_j)\rangle$, the full vertical Jeans equation is

$$
\frac{1}{\nu}\frac{\partial(\nu \sigma_z^2)}{\partial z}
= a_z
- \frac{\partial u_z}{\partial t}
- u_z\,\frac{\partial u_z}{\partial z}
- u_R\,\frac{\partial u_z}{\partial R}
- \frac{u_\phi}{R}\,\frac{\partial u_z}{\partial \phi}
- \frac{1}{R\nu}\,\frac{\partial(R\nu\sigma_{Rz}^2)}{\partial R}
- \frac{1}{R\nu}\,\frac{\partial(\nu\sigma_{\phi z}^2)}{\partial \phi}
$$

The axisymmetric [tilt formula](first-pass-jeans.md#tilt) in `src/dualgrav/tilt.py` keeps the radial cross-covariance term $-(R\nu)^{-1}\partial(R\nu\sigma_{Rz}^2)/\partial R$, but assumes $u_R = u_z = 0$ and axisymmetry ($\partial/\partial\phi = 0$). Three terms are therefore left out of both the 1D error formulae and the tilt estimate:

* **Radial advection:** $-u_R\,\partial u_z/\partial R$
* **Azimuthal advection:** $-(u_\phi/R)\,\partial u_z/\partial \phi$
* **Azimuthal cross-covariance:** $-(R\nu)^{-1}\partial(\nu\sigma_{\phi z}^2)/\partial \phi$

In a real 3D disc, asymmetric drift gives colder (thin-disc) and hotter (thick-disc) populations different mean rotation speeds $u_\phi$, typically by 20 to 40 km/s. If a bending wave varies with azimuth ($\partial u_z/\partial \phi \neq 0$), the two populations advect through it at different rates even when they share the same $\partial u_z/\partial \phi$. Their `jeans_central` errors then differ by

$$
\Delta\text{error} \approx -\frac{\Delta u_\phi}{R}\,\frac{\partial u_z}{\partial \phi}
$$

For a vertical velocity gradient of 1 km/s per kpc along azimuth and $\Delta u_\phi = 30$ km/s, this is about 0.03 km/s/Myr (roughly 2% of the vertical pull at 400 pc), which is comparable to the signals this study looks for. In Stage 1 (3D simulations), all three omitted terms should be measured separately per population to separate asymmetric-drift advection from other bending-mode differences. In Stage 2, published disagreements should be checked for asymmetric drift across any known warp or bending wave.

### Least squares

The fit chooses the $a_\text{est}$ that minimises $\sum \frac{1}{f}\left(v\,\frac{\partial f}{\partial z} + a_\text{est}\frac{\partial f}{\partial v}\right)^2$ over velocity, so

$$
a_\text{est} = -\,\frac{\sum v\,\frac{\partial f}{\partial z}\,\frac{\partial f}{\partial v}\big/f}{\sum \left(\frac{\partial f}{\partial v}\right)^2\big/f}
$$

The Boltzmann equation gives $v\,\frac{\partial f}{\partial z} = -\frac{\partial f}{\partial t} - a\,\frac{\partial f}{\partial v}$. The second term returns $a$, and the first is the error:

$$
\text{error} = \frac{\sum \frac{\partial f}{\partial t}\,\frac{\partial f}{\partial v}\big/f}{\sum \left(\frac{\partial f}{\partial v}\right)^2\big/f}
$$

This holds for any weight $w$ in place of $1/f$, if the same weight is used in both sums. It needs three things:

* **No weight is negative.** Otherwise the fit may have no minimum
* **The bottom sum is positive,** $\sum w\,(\partial f/\partial v)^2 > 0$. Otherwise every acceleration fits equally well
* **Both sums are finite**

It does not need assumption 4. The code limits the weight where $f$ is very small, and the check uses the same limit.

If the velocity distribution is exactly Gaussian at that height and time, this becomes $-\partial u/\partial t$. The gradient is then $\partial f/\partial v = -(v - u)f/\sigma^2$. With the sums as integrals over all velocities and weight exactly $1/f$, the top is

$$
-\frac{1}{\sigma^2}\int (v - u)\,\frac{\partial f}{\partial t}\,dv = -\frac{\nu}{\sigma^2}\,\frac{\partial u}{\partial t}
$$

and the bottom is $\nu/\sigma^2$. This holds for any $\partial f/\partial t$, so the distribution does not have to stay Gaussian. The limit on the weight and the finite sums in the code make it approximate. After a kick the distribution is often far from Gaussian, and [the short form then fails](#the-short-form-for-least-squares).

## The Lean proof

`lean/Dualgrav/ErrorFormulae.lean` proves the formulae from the Boltzmann equation, for the continuous equations.

| Written claim | Lean |
|---|---|
| Continuity and momentum equations | `continuity` and `momentum` |
| Error of `jeans_raw` | `jeansRaw_error` |
| Error of `jeans_central` | `jeansCentral_error` |
| Error of `least_squares` | `leastSquares_error`. `weightedFit_error` covers any weight, and a sum or an integral over velocity |
| The short form for a Gaussian | Not covered. `tests/test_symbolic.py` checks it |

**The assumptions are stated differently.** Assumption 4 above does not say when a derivative can be moved inside an integral. For the Jeans formulae, Lean assumes that:

* $f$ has continuous first derivatives
* Near each height and time, $f$, $\partial f/\partial z$ and $\partial f/\partial t$, each multiplied by $1 + v^2$, stay below one function of velocity that has a finite integral
* There are stars at that height

The least-squares formula needs none of these. It needs the fit to fix the acceleration, and the integral at the top of the formula to be finite.

* **The assumptions can be met.** `swinging_regular` and `swinging_error` show that a Gaussian disc swinging through the plane satisfies them, with an error that is not zero
* **Time limit.** Two hours, set before work on the Lean proof began. It compiled within the limit
* **What it leaves out.** It says nothing about the finite differences and velocity sums in `estimators.py`. [The check](#the-check) below tests those
* **Checking the statements.** This was written with AI help. A person still has to compare the statements with this page

## The check

The error is found in two ways, and the two are compared at each time:

* **Measured:** the estimate minus the true acceleration in the simulation. This uses one snapshot and the gravity
* **Predicted:** the formula above. This uses the change between snapshots, and not the gravity

The time derivative at each snapshot comes from the two snapshots before it and the two after it. Differences over five points have an error that falls as the fourth power of the time between snapshots.

| | Fixed potential | Self-gravity |
|---|---|---|
| Kicks | uniform and breathing, 5 km/s | the same |
| Populations | 12 and 25 km/s | the same |
| Heights | 400 and 800 pc | the same |
| Times | up to 600 Myr | up to 300 Myr, where the defaults [are converged](convergence.md#results) |
| Time between snapshots | 1 Myr | 1 Myr |
| Other settings | defaults | defaults |

### The tolerance

**The RMS mismatch must be below 0.002 km/s/Myr in every time window.** This was set before the first comparison was run. Do not loosen it.

* It is the project’s [limit on numerical error](convergence.md#the-limit). The [convergence results](convergence.md#results) show changes of up to 0.0018 from a single setting in the runs used here
* The time between snapshots should add much less. The fastest expected oscillation at 400 pc is about 0.24 radians per Myr, which is three times the frequency of a star’s orbit near the plane. Five-point differences 1 Myr apart then have a relative error of about 0.24⁴/30, or 0.01%
* The first two and last two snapshots are left out, because they lack neighbours

The check is in `tests/test_error_formulae.py`.

### Results

**The formulae match the simulations for all three estimators,** in every case and time window. The table gives the largest RMS mismatch in km/s/Myr over both kicks, populations and heights.

| Estimator | Fixed, 0 to 300 Myr | Fixed, 300 to 600 Myr | Self-gravity, 0 to 300 Myr |
|---|---|---|---|
| Least squares | 0.0003 | 0.0014 | 0.0010 |
| `jeans_central` | 0.0003 | 0.0004 | 0.0010 |
| `jeans_raw` | 0.0003 | 0.0004 | 0.0012 |

The RMS errors themselves are up to 0.5 km/s/Myr. The largest mismatch, 0.0014, is for the hot population at 400 pc after a breathing kick, where the RMS error is only 0.014. It comes from the finite velocity and height steps, and builds up at late times as the phase spiral winds up. In later runs of that case at 300 to 600 Myr, changing one setting at a time:

| Change | RMS mismatch |
|---|---|
| None | 0.0014 |
| Half the time between snapshots | 0.0014 |
| Half the time step | 0.0015 |
| Half the height step | 0.0017 |
| Half the velocity step | 0.0001 |
| A quarter of the velocity step | 0.0004 |

The errors from the two steps have opposite signs and partly cancel. This is why the mismatch grows when only the height step is halved, and does not fall steadily with the velocity step.

*Run at commit `a11c824` with the settings above, and no random numbers. The tolerance was fixed in that commit, and nothing was changed after the first run.*

### The short form for least squares

For a Gaussian, the least-squares error is $-\partial u/\partial t$. This table compares that short form with the measured error, as RMS values in km/s/Myr at 100 to 300 Myr, for the cold population.

| Potential | Kick | Height (pc) | Measured error | Mismatch with $-\partial u/\partial t$ |
|---|---|---|---|---|
| Self-gravity | Uniform | 400 | 0.071 | 0.001 |
| Self-gravity | Breathing | 400 | 0.155 | 0.048 |
| Self-gravity | Breathing | 800 | 0.336 | 0.212 |
| Fixed | Uniform | 400 | 0.181 | 0.117 |
| Fixed | Breathing | 800 | 0.310 | 0.318 |

**Do not use the short form for a breathing mode.** The mismatch can be as large as the error itself. It works after a uniform kick with self-gravity, where the disc moves as a rigid body and the velocities stay Gaussian. Use the general formula otherwise.

This comparison was added after the main one had been seen. A test checks that the short form fails after a breathing kick, by more than five times the tolerance. That factor was chosen after seeing these values. The measured errors do not use either formula, so no reported result changes.

### What this does not show

* It tests the formulae in one dimension, for the kicks and populations listed. It does not show that the assumptions hold in the Galaxy
* The formulae cannot correct an estimate from real stars, because one snapshot does not give the time derivatives
* Self-gravity was not compared after 300 Myr, and the mixed kick was not tested
