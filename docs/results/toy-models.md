# Toy model results

All results on this page are simulated. The sizes of the errors are not predictions for the Milky Way. Errors are in km/s/Myr, for a 5 km/s kick and populations of 12 km/s (cold) and 25 km/s (hot).

## A kick winds up the stars and biases the estimate

<div data-player="spiral" markdown>
![Simulated cold stars winding up in height and velocity after a breathing kick, above the error in the Jeans estimate over time for the cold and hot populations](../figures/explain_toy.png)
</div>

*Simulated. Fixed potential, no self-gravity, 5 km/s kick. Jeans estimator with the mean velocity subtracted, at 400 pc. Cold stars 12 km/s, hot stars 25 km/s. Darker means more stars, on a square-root scale. [Parameters and commit](../figures/animation.json).*

Stars that travel further from the plane take longer to return, so a plot of height against vertical velocity winds into a phase spiral. [Antoja et al. (2018)](https://arxiv.org/abs/1804.10196) found one in Gaia data. This is not a spiral arm. The model has no horizontal dimensions, so it cannot form arms. While it winds, the steady-state estimate swings above and below the truth. The swings fade sooner for the hot population.

## Errors in the fixed potential

![Error against time in the cold and hot populations at 400 pc, for least squares and two Jeans estimators after uniform and breathing kicks](../figures/toy_reference.png)

*[Full table](../figures/toy_reference.csv), including 800 pc. [Parameters and commit](../figures/toy_reference.json).*

“Jeans” is the main form, with the mean velocity subtracted. “Jeans $\langle v^2\rangle$” does not subtract it. The [estimators page](../methods/estimators.md#the-two-jeans-forms) explains both.

RMS errors at 400 pc, where the true acceleration is 1.54 towards the plane:

| Kick | Time (Myr) | Least squares, cold | Least squares, hot | Jeans, cold | Jeans, hot | Jeans $\langle v^2\rangle$, cold | Jeans $\langle v^2\rangle$, hot |
|---|---|---|---|---|---|---|---|
| Uniform | 0 to 100 | 0.236 | 0.177 | 0.254 | 0.188 | 0.293 | 0.176 |
| Uniform | 100 to 300 | 0.181 | 0.074 | 0.266 | 0.068 | 0.215 | 0.071 |
| Uniform | 300 to 600 | 0.083 | 0.020 | 0.130 | 0.012 | 0.091 | 0.012 |
| Breathing | 0 to 100 | 0.257 | 0.154 | 0.287 | 0.156 | 0.282 | 0.158 |
| Breathing | 100 to 300 | 0.144 | 0.034 | 0.162 | 0.028 | 0.154 | 0.028 |
| Breathing | 300 to 600 | 0.057 | 0.014 | 0.052 | 0.006 | 0.051 | 0.006 |

* The cold error is larger than the hot error in every row.
* The halo supplies about 0.19 of the acceleration at this height. For the first 300 Myr, the cold error is of similar size.
* These models leave out tilt ([Büdenbender et al. (2015)](https://arxiv.org/abs/1407.4808)) and selection effects, which affect hot stars more. They do not show that hot stars are the better choice in practice.

## Errors with self-gravity

RMS values at 400 pc north of the plane, 100 to 300 Myr after the kick. The last column averages the two sides.

| Estimator | Kick | Cold error | Hot error | Cold–hot difference | Hot error, two-sided |
|---|---|---|---|---|---|
| Least squares | Uniform | 0.071 | 0.071 | under 0.001 | under 0.001 |
| Least squares | Breathing | 0.156 | 0.048 | 0.136 | 0.048 |
| Least squares | Mixed | 0.096 | 0.035 | 0.087 | 0.024 |
| Jeans | Uniform | 0.071 | 0.071 | under 0.001 | under 0.001 |
| Jeans | Breathing | 0.171 | 0.053 | 0.155 | 0.053 |
| Jeans | Mixed | 0.105 | 0.041 | 0.092 | 0.025 |
| Jeans $\langle v^2\rangle$ | Uniform | 0.187 | 0.087 | 0.120 | 0.034 |
| Jeans $\langle v^2\rangle$ | Breathing | 0.175 | 0.052 | 0.158 | 0.052 |
| Jeans $\langle v^2\rangle$ | Mixed | 0.120 | 0.043 | 0.104 | 0.028 |

![Error against time with self-gravity after uniform, breathing and mixed kicks. After the uniform kick the cold and hot errors coincide and their difference stays at zero](../figures/self_gravity_errors.png)

*The main Jeans form only, 400 pc north of the plane, up to 300 Myr. [Parameters and commit](../figures/self_gravity_errors.json).*

* **The comparison can miss an error completely.** After a uniform kick, least squares and the main Jeans form give both populations the same error of 0.071 and almost no difference.
* **Averaging the two sides removes that error.** It does nothing for a breathing kick.
* **The $\langle v^2\rangle$ form behaves differently.** It shows a difference after a uniform kick, because the disc’s own motion adds to $\langle v^2\rangle$. That term is an effect of the method.
* **The breathing kick gives a clear difference.** Its size is close to the cold error and well above the hot error, so it is not a direct measure of either.

With no kick, every value is below 0.001. After a uniform, breathing or mixed kick, finer settings change the errors by less than 0.002 up to 300 Myr (and up to 600 Myr with `n_v` = 2,401). See [numerical convergence](../methods/convergence.md#proposed-settings-for-300-to-600-myr).

*Run at commit `2a261f4` with the default settings of `scripts/self_gravity_table.py`: 400,000 particles per population, and no random numbers. The script also writes the south side, the 0 to 100 Myr window and the full parameters.*

## Continuing force

A [repeating force](../methods/toy-models.md#continuing-force) with 10% of the disc’s pull acts from t = 0, with no kick. Values are RMS errors in the fixed potential, least squares, 300 to 600 Myr, with a phase of 0°. “Smooth” leaves the spiral’s own pull out of the true acceleration.

| Period (Myr) | Height (pc) | Cold error | Hot error | Cold–hot difference | Cold error, smooth | Hot error, smooth |
|---|---|---|---|---|---|---|
| 100 | 400 | 0.077 | 0.051 | 0.050 | 0.151 | 0.143 |
| 100 | 800 | 0.118 | 0.114 | 0.069 | 0.206 | 0.215 |
| 150 | 400 | 0.015 | 0.016 | 0.007 | 0.109 | 0.110 |
| 150 | 800 | 0.049 | 0.037 | 0.040 | 0.137 | 0.135 |
| 200 | 400 | 0.009 | 0.008 | 0.004 | 0.103 | 0.103 |
| 200 | 800 | 0.027 | 0.017 | 0.018 | 0.123 | 0.119 |
| 300 | 400 | 0.005 | 0.003 | 0.003 | 0.099 | 0.099 |
| 300 | 800 | 0.017 | 0.007 | 0.014 | 0.111 | 0.109 |
| 600 | 400 | 0.002 | 0.001 | 0.001 | 0.096 | 0.097 |
| 600 | 800 | 0.007 | 0.002 | 0.006 | 0.105 | 0.105 |

* **Slow forcing gives small errors against the total acceleration.** The stars nearly keep up with the changing gravity
* **Against the smooth acceleration, both populations are wrong by about 0.1 and agree.** The estimate includes the spiral’s own pull, and the population difference misses it
* **How the force starts matters.** At a phase of 90° it starts suddenly, which acts like a kick. At 300 Myr and 800 pc, the cold error is then 0.071 and not 0.017
* **Self-gravity gives errors of similar or larger size.** At 150 Myr and 800 pc, the cold error is 0.078 and the hot error 0.051
* **All runs pass the numerical check** up to 600 Myr. The largest change is 0.0016 in the fixed potential and 0.0008 with self-gravity, against the [limit](../methods/convergence.md#the-limit) of 0.002. With an [earlier placement of particles](../methods/convergence.md#how-the-particles-are-placed), the self-gravity runs failed after 300 Myr

### Against the early table

**The planned comparison failed.** It matched 8 of the 24 figures in the [early table](early-checks.md#continuing-disturbance-check).

A search for the cause came afterwards, so its matches are not independent evidence. It tried other time windows, and gradual starts over 300 and 600 Myr. The best case has a 600 Myr ramp and a window from 600 to 900 Myr:

* **All 16 figures at 150 and 300 Myr match.** The early script probably let the motion from the start of the force die away
* **At 100 Myr, only 1 of 8 matches,** the cold error at 800 pc. The hot errors are 0.051 and 0.117, against 0.084 and 0.232 in the early table. Later windows up to 1,500 Myr, a 1,000 Myr ramp and both Jeans forms gave much the same hot errors
* **The cause at 100 Myr is unknown.** So the early finding that the hot error is over twice the cold one at 800 pc is not confirmed
* One more run, from 1,700 to 2,000 Myr with no ramp, gave hot errors above 1. Its resolution was not checked, so it shows nothing

*Planned runs at commit `59f9154` with `scripts/forcing_table.py --check`. The self-gravity values and all numerical checks were rerun at commit `2a261f4`. The best case is reproduced by `scripts/forcing_search.py`. The other cases in the search were run once, by hand, with a coarser time step. No random numbers.*

## Weak breathing and close populations

A 2 km/s breathing kick, with self-gravity, against the [early table](early-checks.md#realistic-breathing-strengths-and-dispersions). The [method](../methods/toy-models.md#realistic-breathing) lists the assumptions, which were fixed before the run. Values are the RMS cold–hot difference as a share of the true acceleration, with least squares. The early figure is in brackets.

| Height (pc) | Time (Myr) | 12 and 25 km/s | 16 and 21 km/s | 19 and 37 km/s |
|---|---|---|---|---|
| 400 | 100 to 300 | 4.6% (4.8%) | 1.8% (1.9%) | 2.5% (2.6%) |
| 400 | 300 to 600 | 1.6% (1.7%) | 0.5% (0.5%) | 0.4% (0.5%) |
| 800 | 100 to 300 | 7.0% (7.0%) | 2.8% (2.8%) | 4.7% (4.6%) |
| 800 | 300 to 600 | 4.6% (4.5%) | 1.6% (1.5%) | 1.6% (1.5%) |

* **All 12 figures match,** within about 0.2 percentage points. That is a weak test for the smallest figures, which are only 0.5%
* **The breathing gradients match too.** They run from 0.50 km/s/kpc (25 km/s, 400 pc) to 2.00 (12 km/s, 800 pc), against 0.5 to 2.0
* **Each 1 km/s/kpc goes with an error of 3 to 4%** of the true acceleration, for 12 to 25 km/s at 100 to 300 Myr. The early check said 3 to 5%
* **Who supplies the gravity matters.** If each pair supplies its own, the 19 and 37 km/s differences do not match at any height or time. So the early script probably used one disc of 12 and 25 km/s stars, with the others as tracers
* **The numerical error with no kick is at most 0.0006 km/s/Myr,** for every population at 400 and 800 pc, up to 600 Myr. In the differences it is under 0.03% of the true acceleration

The [numerical settings](../methods/convergence.md#proposed-settings-for-300-to-600-myr) were checked for 12 and 25 km/s stars and a stronger kick, and not again for the other dispersions.

*Run at commit `f51d20d` with the default settings of `scripts/realistic_breathing.py`. No random numbers.*

## Repeating Banik et al.

[Banik, Widrow and Dodelson (2017)](../literature/banik-widrow-dodelson-2017.md) simulated a breathing mode and fitted several populations as if each were steady. The [method](../methods/toy-models.md#reproducing-banik-et-al) sets out how this was repeated, with rules fixed before the first run. $K_{1.1}$ is the size of the pull 1.1 kpc from the plane.

**The paper’s figures are only partly reproduced.**

| Comparison | Strength as stated, ε = 0.2 | Strength fitted to Figure 3, ε = 0.051 |
|---|---|---|
| Spread in height and velocity (Figure 3) | 2 of 48 match | 34 of 48 |
| $K_{1.1}$ for eight populations (Figure 11) | 0 of 32 | 21 of 32 |
| Pull at four heights (Figure 9) | 4 of 12 | 9 of 12 |
| All three populations about 10% high at 150 Myr | No | No |

* **The stated strength is about four times too large** for the paper’s own figures. With ε = 0.2 the errors in $K_{1.1}$ run from 31% low to 46% high, against 11% low to 12% high in Figure 11. In a uniform halo the swing in $\langle z^2\rangle$ equals ε, so the 5 to 9% swings of Figure 3 do not fit ε = 0.2. The cause is not known. The paper may define ε differently, or have a slip in the code or text
* **The hot populations match once ε is fitted.** All 16 values of Figure 3 match at 50 km/s, and 14 of 16 at 35 km/s
* **The coldest population does not.** Only 4 of 16 match at 20 km/s. Its oscillation fades faster here than in the paper. This is why the main claim fails, and the cause is not known

Errors in $K_{1.1}$ with the fitted strength, in per cent:

| Time (Myr) | 20 | 25 | 30 | 35 | 40 | 45 | 50 | 55 km/s | Range in the paper |
|---|---|---|---|---|---|---|---|---|---|
| 50 | 9.4 | 8.6 | 7.7 | 6.8 | 5.9 | 5.2 | 4.6 | 4.0 | 2 to 8 |
| 100 | −7.5 | −8.8 | −9.5 | −9.5 | −9.1 | −8.5 | −7.8 | −7.1 | −11 to −6 |
| 150 | 0.7 | 2.5 | 5.2 | 8.2 | 9.3 | 9.3 | 8.6 | 7.8 | 7 to 12 |
| 200 | 6.0 | 5.0 | 1.6 | −1.9 | −4.4 | −6.0 | −7.0 | −7.4 | −7 to 12 |

* **The signs agree with the paper.** All populations are high at 50 and 150 Myr and low at 100 Myr. At 200 Myr the cold ones are high and the hot ones low
* **Populations can agree and all be wrong.** At 100 Myr, all eight are 7 to 10% low and lie within 2.4% of each other. This supports the paper’s point at a different time. It was noticed after the run, and was not one of the planned tests
* **The true pull barely changes.** It stays within 0.3% of its starting value for the fitted strength. The errors come from the tracers
* **Two signs in section 2.2 of the paper appear to be swapped.** Its $f_1$ gives $\langle v^2\rangle = \sigma^2(1+\epsilon\cos\gamma)$ and $\langle z^2\rangle = \sigma^2(1-\epsilon\cos\gamma)/\omega^2$ in a uniform halo. `test_symbolic.py` and a [Lean proof](../methods/claims.md#code-and-results) check this. It has no effect at γ = π/2, the case simulated

**Numerical checks.** With no perturbation, the error in $K_{1.1}$ is under 0.1%. Finer settings change $K_{1.1}/2\pi G$ by at most 0.05 M⊙/pc² for the fitted strength, which passes the limit of 0.1. For ε = 0.2 two values at 20 km/s move by 0.20, which **fails** it. The limit has not been changed. Those two values miss the paper by 13 and 28 M⊙/pc², so the conclusion does not depend on them.

ε was fitted to part of Figure 3, so matches there are not independent. Figures 9 and 11 test it.

*Run at commit `ce03248` with the default settings of `scripts/banik_figures.py`. No random numbers.*

## Recovering gravity from mock stars

The mocks test whether the star-based Jeans estimators agree with the smooth model. There are 48 comparisons: two forms, three cases (steady, uniform and breathing), two populations and four heights (±400 and ±800 pc), 200 Myr after the kick.

* With 1,000,000 stars per population, every estimate is within two standard errors of the noise-free value.
* At 800 pc, the cold population has only 160 to 1,374 stars in the 200 pc window. Its standard errors are 0.10 to 0.49, against 0.08 to 0.12 for the hot population.

This shows that each estimator recovers what the smooth model gives. After a kick, that value still contains the disequilibrium error.

*Run at commit `0670dc5` with the default settings of `scripts/make_mock.py` and random seed 1.*

## Averaging the two sides of the plane

True vertical gravity reverses sign across the plane. If the whole disc is kicked in one direction, the error is mostly the same on both sides, so averaging cancels most of it. A breathing error reverses sign like gravity, so averaging does nothing.

This was tested with the noise-free method, in the fixed potential and in a self-gravitating 1D disc. That disc has equal surface densities of 12 and 25 km/s stars in a halo of uniform density. Its true acceleration at 400 pc starts at 1.31 km/s/Myr. Values are RMS errors at 400 pc, 100 to 300 Myr after a 5 km/s kick. “Mixed” is half uniform and half breathing.

| Potential | Kick | Hot error, one side | Hot error, averaged | Cold–hot difference, one side |
|---|---|---|---|---|
| Fixed | Uniform | 0.075 | 0.032 | 0.157 |
| Fixed | Breathing | 0.034 | 0.034 | 0.121 |
| Self-gravitating | Uniform | 0.071 | 0.001 | 0.002 |
| Self-gravitating | Breathing | 0.048 | 0.048 | 0.137 |
| Self-gravitating | Mixed | 0.035 (north), 0.051 (south) | 0.025 | 0.074 |

With no kick, the numerical error is about 0.002.

The self-gravitating model in this repository reproduces the self-gravitating rows, except the [mixed-kick difference of 0.074](#the-mixed-kick-figure).

* **With self-gravity, the population difference misses a uniform kick completely.** The disc bobs through the halo as a rigid body, so both populations have the same error. There is a [proof](../methods/rigid-motion.md), not yet checked by a person. The large differences after uniform kicks in the earlier tables come from leaving out self-gravity.
* **This error does not affect density.** It is the same at every height, so it drops out of the gradient of the acceleration.
* **In the fixed potential, the error left after averaging grows roughly as the square of the kick.** Halving the kick cuts it from 0.032 to 0.009.
* **The difference detects a breathing mode but barely corrects it.** The best single scaling reduces the hot error by 4% with self-gravity and 21% without. This was fitted to the same data, so it is optimistic.
* **The loss still matters.** With an absolute-value loss, the averaged hot error is 0.068 for the fixed uniform kick and 0.162 for the self-gravitating breathing kick.

Limits:

* Exact cancellation needs a uniform halo and one dimension. Real bends vary across the disc, so some population difference could return
* Averaging discards any true north–south difference in gravity. Donlon, Widrow and Chakrabarti (2026) report a possible one, with large uncertainties
* Selection errors that are the same on both sides do not cancel. Incompleteness with distance is an example

### The mixed-kick figure

The table gives a cold–hot difference of 0.074 after a mixed kick. The model gives 0.087 north and 0.070 south, with least squares. The script behind the table, `north-south-averaging-checks.py`, was not found, so the cause cannot be checked.

**The figure probably shows the cold error averaged over the two sides.** That is 0.074 in this model, to the nearest 0.001 or so. Every other figure in the row matches, so the kick is probably the same. This is a guess, made after seeing the values.

Other versions of the difference do not give 0.074:

| Quantity, least squares | RMS |
|---|---|
| Difference, north | 0.087 |
| Difference, south | 0.069 to 0.070 |
| Difference, both sides together | 0.078 |
| Difference, two-sided average | 0.066 |
| Difference between the cold and hot RMS errors | 0.061 (north), 0.040 (south) |
| **Cold error, two-sided average** | **0.074** |

Use 0.087 north and 0.070 south. The old figure stays in the table above as a record of the early check.

## How far the spiral winds

`winding_turns` in `src/dualgrav/mixing.py` estimates how tightly the phase spiral has wound up. Stars with low energy go round faster. The number of turns is how far a fast star has pulled ahead of a slow one, in full cycles. The two stars mark the edges of the central 68% of the population, ranked by frequency.

In the fixed potential:

| Dispersion (km/s) | Turns after 500 Myr | Early figure |
|---|---|---|
| 12 | 0.82 | 0.8 |
| 18 | 1.51 | 1.5 |
| 25 | 2.04 | 2.0 |

* **The definition was found by search.** The early figures, used [in the study design](../study/comparisons.md#model-7-the-phase-spiral-fit), came from `phase-winding-check.py`, which is lost. About 30 definitions were tried, and this was the only one to match all three figures to one decimal place
* **It is not the same as the turns [below](#frequency-spread-and-envelope-decay).** Those use the standard deviation of the frequency, which gives 0.4 and 0.9 turns after 500 Myr for the whole cold and hot populations
* **It ignores self-gravity,** which delays winding in other work ([Asano and Antoja (2026)](https://arxiv.org/abs/2510.11801))

## Late times and phase mixing (fixed potential)

The fixed potential was run to 1,500 Myr at the converged all-estimator settings (`dt` = 0.5 Myr, `dz` = 0.5 pc, `n_v` = 9,601; see [late-time convergence](../methods/convergence.md#late-times-600-to-1500-myr-fixed-potential)). RMS errors and cold–hot differences for the main Jeans estimator (`jeans_central`), in km/s/Myr:

| Kick | Height (pc) | Time (Myr) | Cold error | Hot error | Cold–hot difference |
|---|---|---|---|---|---|
| Breathing | 400 | 600 to 900 | 0.023 | 0.003 | 0.020 |
| Breathing | 400 | 900 to 1,200 | 0.013 | 0.002 | 0.012 |
| Breathing | 400 | 1,200 to 1,500 | 0.009 | 0.001 | 0.008 |
| Breathing | 800 | 600 to 900 | 0.104 | 0.012 | 0.094 |
| Breathing | 800 | 900 to 1,200 | 0.059 | 0.007 | 0.053 |
| Breathing | 800 | 1,200 to 1,500 | 0.039 | 0.005 | 0.035 |
| Uniform | 400 | 600 to 900 | 0.051 | 0.005 | 0.046 |
| Uniform | 400 | 900 to 1,200 | 0.029 | 0.003 | 0.026 |
| Uniform | 400 | 1,200 to 1,500 | 0.019 | 0.002 | 0.017 |
| Uniform | 800 | 600 to 900 | 0.215 | 0.015 | 0.207 |
| Uniform | 800 | 900 to 1,200 | 0.128 | 0.008 | 0.122 |
| Uniform | 800 | 1,200 to 1,500 | 0.073 | 0.006 | 0.069 |

**Do not read the uniform-kick rows as late-time predictions.** This model omits self-gravity, which changes them in two ways:

* The cold–hot difference is exaggerated. With self-gravity it [disappears](#averaging-the-two-sides-of-the-plane)
* The error does not fade with self-gravity. In a uniform halo the disc [bobs as a rigid body](../methods/rigid-motion.md), with nothing to damp it. For a 5 km/s kick and this halo, the formula gives an RMS error of 0.077 over a full cycle, at every height. That is larger than every 400 pc value in the table

### Frequency spread and envelope decay

In `src/dualgrav/mixing.py`, the spread in vertical orbital frequency $\sigma_\Omega$ is a rough measure of how fast the phase spiral winds. Globally over the isothermal population, cold stars (12 km/s) have $\sigma_\Omega = 0.00532$ rad/Myr ($1/\sigma_\Omega = 188$ Myr) and hot stars (25 km/s) have $\sigma_\Omega = 0.01126$ rad/Myr ($1/\sigma_\Omega = 89$ Myr). Turns are $\sigma_\Omega t/2\pi$, the spread in phase after a time $t$. Locally, at fixed height:

| Population | Height (pc) | $\sigma_\Omega$ (rad/Myr) | $1/\sigma_\Omega$ (Myr) | Turns at 600 Myr | Turns at 1,500 Myr |
|---|---|---|---|---|---|
| Cold (12 km/s) | 400 | 0.00242 | 413 | 0.23 | 0.58 |
| Cold (12 km/s) | 800 | 0.00115 | 872 | 0.11 | 0.27 |
| Hot (25 km/s) | 400 | 0.00636 | 157 | 0.61 | 1.52 |
| Hot (25 km/s) | 800 | 0.00330 | 303 | 0.32 | 0.79 |

Using a 50 Myr sliding RMS envelope of the `jeans_central` error, the last times it falls below 50%, 25% and 10% of its own peak are:

| Kick | Height (pc) | Population | $t_{50}$ (Myr) | $t_{25}$ (Myr) | $t_{10}$ (Myr) | $2t_{50} - t_{25}$ (Myr) |
|---|---|---|---|---|---|---|
| Breathing | 400 | Cold | 199 | 336 | 623 | 62 |
| Breathing | 400 | Hot | 99 | 133 | 203 | 64 |
| Breathing | 800 | Cold | 391 | 628 | 1,105 | 154 |
| Breathing | 800 | Hot | 161 | 237 | 414 | 85 |
| Uniform | 400 | Cold | 425 | 622 | 1,065 | 228 |
| Uniform | 400 | Hot | 144 | 237 | 264 | 50 |
| Uniform | 800 | Cold | 842 | 1,127 | not reached | 556 |
| Uniform | 800 | Hot | 282 | 411 | 591 | 153 |

* **Hot stars decay sooner in this fixed potential.** Their local frequency spread is 2.6 to 2.9 times wider than the cold stars’ spread, and their error envelope drops below each threshold 2 to 4 times earlier. These are two populations in one potential, so this does not show that decay time scales with the spread
* **The `2t50 - t25` measure is rough.** For a delayed pure exponential it recovers the delay, but real envelopes are smoothed over 50 Myr and are not pure exponentials. For `least_squares` after a breathing kick, it is −7 Myr (cold, 400 pc) and −38 Myr (hot, 800 pc)
* **This does not test self-gravity.** The [next section](#when-mixing-starts-with-self-gravity) does

*Run with `scripts/late_convergence.py --workers 2` from base commit `9c1e035` (script uncommitted at run time), with no random numbers. A second run, at commit `63d6acd`, gave the same figures.*

## When mixing starts, with self-gravity

How long has the phase spiral been winding, judged by its shape? The [method](../methods/convergence.md#when-mixing-starts) fits a straight line to this age from 300 to 1,500 Myr, and takes the start as the time when the line crosses zero. “Frozen” is the same disc and kick, with the gravity held at its steady state.

| Kick | Gravity | Population | Growth of the age (Myr per Myr) | Start (Myr) |
|---|---|---|---|---|
| Breathing | Frozen | Cold | 1.000 | 0 |
| Breathing | Frozen | Hot | 1.000 | 0 |
| Breathing | Moving | Cold | 0.997 | −31 |
| Breathing | Moving | Hot | 0.998 | 27 |
| Uniform | Frozen | Cold | 1.000 | 0 |
| Uniform | Frozen | Hot | 1.000 | 0 |
| Uniform | Moving | Cold | 0.000 | None |
| Uniform | Moving | Hot | 0.000 | None |

* **After a breathing kick, the starts differ by 58 Myr with self-gravity,** and by under 1 Myr without. By the rule fixed beforehand, the two populations start at different times
* **The cause is the energies of the stars, and not which population they belong to.** At the energies of the cold population, both start at −31 Myr. At those of the hot population, the starts are 25 and 27 Myr. Theory [predicts this](../methods/uniqueness.md#when-contours-are-shared)
* **A negative start does not mean winding before the kick.** Self-gravity changes the spiral mostly in the first 300 Myr. Afterwards it winds at almost the same rate as in fixed gravity, but with a lasting offset. The start describes that offset. Dating a spiral from its shape would make this disturbance look 31 Myr too old in cold stars and 27 Myr too young in hot stars
* **After a uniform kick, nothing winds.** The disc [bobs as a rigid body](../methods/rigid-motion.md), so the age stays near zero
* **After a mixed kick, the method does not work with self-gravity.** The one-armed pattern does not wind, as for a uniform kick. The two-armed pattern gives no usable age, with phases up to 3.7 radians from a straight line. Orbits are measured about a plane that does not move, so the bobbing probably swamps the winding. This was not tested
* **Settings twice as fine** move each breathing start by under 0.1 Myr

The error of `jeans_central` also fades a little later at first. Times when its envelope last falls below a share of its peak after a breathing kick, with moving gravity and with frozen gravity in brackets, in Myr:

| Population | Height (pc) | $t_{50}$ | $t_{25}$ | $t_{10}$ |
|---|---|---|---|---|
| Cold | 400 | 264 (244) | 401 (396) | 642 (715) |
| Cold | 800 | 530 (483) | 812 (781) | not reached (1,346) |
| Hot | 400 | 135 (129) | 190 (165) | 277 (227) |
| Hot | 800 | 212 (179) | 284 (274) | 474 (465) |

The cold values at 800 pc are not all converged. With the coarser settings $t_{25}$ is 842, and $t_{10}$ is reached at 1,443. The others move by under 1 Myr.

This covers one disc, one kick strength and a halo of uniform density. It does not say how large the offset is in the Galaxy.

*Run with `scripts/self_gravity_late.py --stage mixing` at commit `0912ba9`, using the finer settings. No random numbers.*

## Not done yet

* No estimate from real stars can be trusted yet. A [first pass](first-pass.md) and audits of [counts](count-audit.md) and [errors and selection](errors-and-selection.md) have been run in the development slice only.
* The population difference has not yet been tested on held-out runs. The locked 1D training and held-out catalog is set out in [Stage 1 design](../methods/stage1-design.md), and the [study design](../study/stages.md#stage-1-decision) sets the decision structure.

[Early checks](early-checks.md) records the pre-package results and which ones are now reproduced by the package.
