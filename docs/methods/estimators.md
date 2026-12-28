# Estimators and error measures

We measure the Milky Way’s vertical gravity from where stars are and how fast they move. Observations give this at one moment only. An **estimator** is a formula that turns such a snapshot into an acceleration. It assumes a steady state, and finds the gravity that would hold the stars as they are.

The Galaxy has been disturbed, so this assumption can give the wrong answer. The [theory page](../project/theory.md) explains why. This page lists our estimators, how we measure their errors, how we compare them and how we check the code.

## Estimators

We work with two kinds of data. A smooth model gives the density of stars at every height and velocity. A list gives the height and velocity of each star.

| Estimator | What it does | Used on |
|---|---|---|
| Least squares | Finds the acceleration at each height that best fits the steady-state Boltzmann equation. Squared residuals are weighted by $1/f$, where $f$ is the density of stars in height and velocity. This suits star counts | Smooth models |
| Jeans, mean subtracted (`jeans_central`) | $a = \frac{1}{\nu}\frac{\partial(\nu\sigma^2)}{\partial z}$ | Smooth models. The main Jeans form |
| Jeans, mean not subtracted (`jeans_raw`) | $a = \frac{1}{\nu}\frac{\partial(\nu\langle v^2\rangle)}{\partial z}$ | Smooth models |
| Jeans from stars | Averages either Jeans form over a window in height, which avoids taking a noisy gradient. Also gives a standard error for sampling noise | Lists of stars |
| Pointwise | $-v\,\frac{\partial f/\partial z}{\partial f/\partial v}$, at each velocity | Checks of the theory |

Estimates that use all heights at once were [tested](full-height-fit.md) and [did not reach the target precision](../results/full-height-fit.md). They are not used on real stars.

In the formulae:

* $a$ is the vertical acceleration
* $z$ is height and $v$ is vertical velocity
* $\nu$ is the number density of stars at a height
* $u$ is their mean vertical velocity
* $\sigma^2 = \langle v^2\rangle - u^2$ is the variance of velocity about that mean

## The two Jeans forms

The two forms differ when the stars have a mean velocity $u$. `jeans_central` is the main result and `jeans_raw` is reported beside it.

* **Decisions use the main form.** Thresholds are judged on `jeans_central`. Do not switch to `jeans_raw` after seeing a result
* **Compare like with like.** Use the same form for both populations

[Read (2014)](https://arxiv.org/abs/1404.1938) and [de Salas and Widmark (2021)](https://arxiv.org/abs/2012.11477) review how the Jeans equation is used to measure local dark matter.

### Errors after a disturbance

Both follow from the 1D Jeans equations. The [error formulae](error-formulae.md) page has the derivations, and the one for least squares:

* **`jeans_central`:** $-\frac{\partial u}{\partial t} - u\,\frac{\partial u}{\partial z}$
* **`jeans_raw`:** $-\frac{\partial u}{\partial t} - u\,\frac{\partial \ln\nu}{\partial t}$

When the disc moves as a rigid body, $\partial u/\partial z$ is zero. The first form then has the same error for every population. The second has an extra error of about $(u/\sigma)^2$ times the acceleration, which is larger for cold stars.

### Reasons

RMS cold–hot differences in km/s/Myr with self-gravity, at 400 pc and 100 to 300 Myr after a 5 km/s kick:

| Kick | `jeans_central` (south, north) | `jeans_raw` (south, north) |
|---|---|---|
| Uniform | under 0.001 | 0.113, 0.120 |
| Breathing | 0.155, 0.155 | 0.158, 0.158 |
| Mixed | 0.068, 0.092 | 0.081, 0.104 |

* **The main form responds mainly to breathing.** The project [uses the comparison](../project/question.md#what-the-test-is-for) to detect breathing. The response of `jeans_raw` to a uniform kick reflects the disc’s motion, and not a change in the shape of the distribution
* **It does not depend on the Sun’s vertical velocity.** An error in that velocity adds a constant to every star, which cancels. With `jeans_raw`, an error of 1 km/s gives a steady disc a false difference of 0.007
* **It agrees with least squares after a uniform kick with self-gravity,** so results from the two can be compared
* **`jeans_raw` is kept** because the gap between the two forms shows how much of a difference comes from bulk motion

### What it does not do

* **A small difference does not mean a small error.** After the uniform kick, `jeans_central` has an error of 0.071 in both populations. Their difference misses it
* **It is not always less sensitive to a uniform kick.** In the fixed potential, where the disc does not move as a rigid body, the difference is 0.262 with `jeans_central` and 0.219 with `jeans_raw`

### Lists of stars

`jeans_from_stars` fits $u$ as a straight line in height to the stars in the window, then subtracts it. A constant would leave part of a breathing flow behind. A line removes any flow that is constant or proportional to height. Curvature of $u$ within the window is not removed. The function needs at least three stars.

### What had been seen

The form was fixed on 27 December 2026, after seeing the simulated results above and the [star counts](sample.md#star-counts) of the first-pass sample. No velocities of real stars had been downloaded, and no gravity had been estimated from them. Earlier simulated results used only the $\langle v^2\rangle$ form, under the name `jeans`. Their values are unchanged.

*Self-gravity values run at commit `0670dc5` with the default settings of `scripts/self_gravity_table.py`. The fixed-potential and 1 km/s values came from a one-off check that is not in the package.*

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

## Other fits

`src/dualgrav/losses.py` has four fits that each change one thing about least squares. They show how much the error depends on the method. They are not used on real stars, and they are not in the standard set of estimators.

| Fit | What changes |
|---|---|
| `least_absolute` | The loss is $\sum f\,\lvert\partial f/\partial t\rvert$. The answer is a weighted median of the pointwise estimates |
| `least_arcsinh` | The loss is the first term of Deep Potential’s loss, $\sum f\,\text{arcsinh}(\alpha\,\lvert\partial f/\partial t\rvert)$ |
| `least_squares_free_density` | The number of stars at each height is not used. The density gradient is a second unknown |
| `abundance_least_squares` | The mean abundance of two populations replaces their star counts |

### Deep Potential’s loss

[Green et al. (2023)](https://arxiv.org/abs/2205.02244) and [Kalda et al. (2025)](https://arxiv.org/abs/2507.03742) use $\partial f/\partial t$. The two versions of [Kalda and Green (2026)](https://arxiv.org/abs/2512.02115) that allow for selection use $\partial(\ln f)/\partial t$. Both forms are tried. A second term penalises negative mass and does not apply at a single height. These forms were read from the LaTeX source on arXiv.

The published values of $\alpha$ depend on units and on the scale of $f$, which were not found in the papers. The weights are therefore calculated for a wide range of $\alpha$.

**The loss picks one answer, and does not average.** Between two neighbouring pointwise estimates every term is concave in the trial acceleration, so the minimum is always at one of those estimates. If each population gives one answer at all velocities, a joint fit returns the cold answer or the hot answer, and nothing between.

### Fixed before the first run

`scripts/diagnostic_checks.py` compares the fits with figures from the [early checks](../results/early-checks.md).

* **Tolerance:** 0.002 km/s/Myr, the [limit on numerical error](convergence.md#the-limit), plus the rounding of the early figure
* **Cases:** 5 km/s kicks, at 400 pc and 100 to 300 Myr
* **Two assumptions,** because the original scripts were not found. The conditional fit uses least squares with weight $1/f$. The abundance check uses equal total numbers of 12 and 25 km/s stars, with one abundance each
* **Joint fits:** equal local numbers of both populations, uniform and breathing kicks in the fixed potential, at 400 and 800 pc, every 10 Myr from 100 to 290 Myr. $\alpha$ times the cold population’s peak density is 1, 100 and 10,000 Myr

What had been seen: the early figures, and the output of the archived diagnostic script when it was run again.

The [results](../results/estimator-checks.md#the-early-figures) are on their own page. Two early figures missed the tolerance, which has not been changed.

## Pointwise agreement

The [theory](../project/theory.md#what-a-second-population-adds) says that pointwise estimates are the same for populations that start as functions of the same energy. `test_physics.py` checks this in the fixed potential, and `test_selfgravity.py` checks it in the self-gravitating disc.

These rules for the self-gravitating disc were set before its first run:

* **Tolerance:** the cold and hot estimates differ by at most 0.002 km/s/Myr at every well-resolved point. This is the project’s [limit on numerical error](convergence.md#the-limit)
* **Well-resolved points:** $|\partial f/\partial v|$ exceeds 10% of its largest value at that height and time, in both populations. The fixed-potential test uses the same rule. Each height and time must have at least one such point
* **Runs:** uniform and breathing kicks of 5 km/s, at 400 pc on both sides of the plane, every 20 Myr from 0 to 300 Myr
* **Settings:** the default time step, height table and particle number. The height step is 0.5 pc and the velocity step 0.1 pc/Myr, as in the fixed-potential test. These are finer than the defaults, because the estimate is not averaged over velocity
* **Agreement is not accuracy:** the RMS error of the shared estimate must exceed 0.02 km/s/Myr on each side, over well-resolved points from 100 to 300 Myr. This is ten times the tolerance

What had been seen: the fixed-potential test passes with a tolerance of 0.001. The RMS errors of the other estimators with self-gravity were known. No pointwise estimate from this package had been compared between populations with self-gravity.

### Result

Both kicks passed on the first run, and no rule was changed. Values are in km/s/Myr.

| Kick | Largest cold–hot difference | Shared RMS error (south, north) |
|---|---|---|
| Uniform | 0.0006 | 0.67, 0.72 |
| Breathing | 0.0006 | 0.43, 0.43 |

As a control, the hot population was given a kick 1% stronger than the cold one. The largest difference rose to 0.17 (uniform) and 0.11 (breathing), so the test can detect populations that do not share contours.

* **The agreement comes from the starting state.** Both populations start as functions of the same energy, are kicked alike and feel the same gravity. The test does not show that real populations meet these conditions
* **The errors depend on which velocities count.** They cover all well-resolved points equally, so do not compare them with errors from the other estimators

*Rules committed at `19f5e86`, before the first run. The control and the values in the table came from a one-off script that is not in the package.*

## Checks

The tests compare the code with known answers. For example:

* In a steady state, an estimator should return the true acceleration.
* A uniform kick with self-gravity has an exact solution, which the code should reproduce.
* The error of each estimator should match the [formula](error-formulae.md#the-check) for it, calculated from the change between snapshots.

The tests also compare the errors for model 1 with reference values that were calculated separately. [Claims and checks](claims.md) lists what is checked and what is not.
