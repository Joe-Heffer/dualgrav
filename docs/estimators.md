# Estimators and error measures

We measure the Milky Way’s vertical gravity from where stars are and how fast they move. Observations give this at one moment only. An **estimator** is a formula that turns such a snapshot into an acceleration. It assumes a steady state, and finds the gravity that would hold the stars as they are.

The Galaxy has been disturbed, so this assumption can give the wrong answer. The [theory page](theory.md) explains why. This page lists our estimators, how we measure their errors, how we compare them and how we check the code.

## Estimators

We work with two kinds of data. A smooth model gives the density of stars at every height and velocity. A list gives the height and velocity of each star.

| Estimator | What it does | Used on |
|---|---|---|
| Least squares | Finds the acceleration at each height that best fits the steady-state Boltzmann equation. Squared residuals are weighted by $1/f$, where $f$ is the density of stars in height and velocity. This suits star counts | Smooth models |
| Jeans, mean subtracted (`jeans_central`) | $a = \frac{1}{\nu}\frac{\partial(\nu\sigma^2)}{\partial z}$ | Smooth models. The main Jeans form |
| Jeans, mean not subtracted (`jeans_raw`) | $a = \frac{1}{\nu}\frac{\partial(\nu\langle v^2\rangle)}{\partial z}$ | Smooth models |
| Jeans from stars | Averages either Jeans form over a window in height, which avoids taking a noisy gradient. Also gives a standard error for sampling noise | Lists of stars |
| Pointwise | $-v\,\frac{\partial f/\partial z}{\partial f/\partial v}$, at each velocity | Checks of the theory |

In the formulae:

* $a$ is the vertical acceleration
* $z$ is height and $v$ is vertical velocity
* $\nu$ is the number density of stars at a height
* $u$ is their mean vertical velocity
* $\sigma^2 = \langle v^2\rangle - u^2$ is the variance of velocity about that mean

### The two Jeans forms

The two forms differ when the stars have a mean velocity $u$. We use `jeans_central` as the main result and report `jeans_raw` beside it.

Suppose the whole disc is moving up or down. `jeans_raw` then has an extra error of about $(u/\sigma)^2$ times the acceleration. This error is larger for “cold” stars, which have a small velocity dispersion $\sigma$, than for “hot” stars. It therefore creates a difference between the two populations.

For lists of stars, $u$ is fitted as a straight line in height across the window. The standard error does not cover disequilibrium.

The [specification](specs/jeans-estimator.md) gives the reasons for these choices. [Read (2014)](https://arxiv.org/abs/1404.1938) and [de Salas and Widmark (2021)](https://arxiv.org/abs/2012.11477) review how the Jeans equation is used to measure local dark matter.

## Measuring the error

* **Error** is the estimated acceleration minus the true acceleration, in km/s/Myr.
* **RMS error** is the root-mean-square error over a window of time after the kick. The windows are 0 to 100, 100 to 300 and 300 to 600 Myr. Errors swing between positive and negative, so a single moment can mislead.
* **Population difference** is the cold population’s estimate minus the hot population’s estimate. Both feel the same gravity, so the true acceleration cancels. What remains is the difference between their errors. A small difference does not mean that either error is small.
* **Two-sided average** combines the estimates from the two sides of the Galactic plane. The sign on the south side is reversed first.

## Rules for comparing

* **Use the same estimator** for both populations, and report which one it was.
* **Do not use the correlation** between the population difference and the cold population’s error as evidence. The difference contains the cold error, so the correlation is high by construction.
* **Fix decision thresholds before runs.** Do not change them after seeing a result.
* **Keep training and held-out simulation runs separate.**

## Checks

The tests compare the code with known answers. For example:

* In a steady state, an estimator should return the true acceleration.
* A uniform kick with self-gravity has an exact solution, which the code should reproduce.

The tests also compare the errors for model 1 with reference values that were calculated separately.
