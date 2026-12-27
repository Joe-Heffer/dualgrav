# Toy model results

All results on this page are simulated. The sizes of the errors are not predictions for the Milky Way. Errors are in km/s/Myr, for a 5 km/s kick and populations of 12 km/s (cold) and 25 km/s (hot).

## A kick winds up the stars and biases the estimate

<div data-player="spiral" markdown>
![Simulated cold stars winding up in height and velocity after a breathing kick, above the error in the Jeans estimate over time for the cold and hot populations](figures/explain_toy.png)
</div>

*Simulated. Fixed potential, no self-gravity, 5 km/s kick. Jeans estimator with the mean velocity subtracted, at 400 pc. Cold stars 12 km/s, hot stars 25 km/s. Darker means more stars, on a square-root scale. [Parameters and commit](figures/animation.json).*

Stars that travel further from the plane take longer to return, so a plot of height against vertical velocity winds into a phase spiral. [Antoja et al. (2018)](https://arxiv.org/abs/1804.10196) found one in Gaia data. This is not a spiral arm. The model has no horizontal dimensions, so it cannot form arms. While it winds, the steady-state estimate swings above and below the truth. The swings fade sooner for the hot population.

## Errors in the fixed potential

![Error against time in the cold and hot populations at 400 pc, for least squares and two Jeans estimators after uniform and breathing kicks](figures/toy_reference.png)

*[Full table](figures/toy_reference.csv), including 800 pc. [Parameters and commit](figures/toy_reference.json).*

“Jeans” is the main form, with the mean velocity subtracted. “Jeans $\langle v^2\rangle$” does not subtract it. The [specification](specs/jeans-estimator.md) explains both.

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
| Least squares | Uniform | 0.071 | 0.071 | 0.001 | under 0.001 |
| Least squares | Breathing | 0.156 | 0.048 | 0.136 | 0.048 |
| Least squares | Mixed | 0.096 | 0.035 | 0.087 | 0.024 |
| Jeans | Uniform | 0.071 | 0.071 | 0.001 | under 0.001 |
| Jeans | Breathing | 0.171 | 0.053 | 0.155 | 0.053 |
| Jeans | Mixed | 0.105 | 0.042 | 0.092 | 0.025 |
| Jeans $\langle v^2\rangle$ | Uniform | 0.188 | 0.088 | 0.120 | 0.034 |
| Jeans $\langle v^2\rangle$ | Breathing | 0.175 | 0.052 | 0.158 | 0.052 |
| Jeans $\langle v^2\rangle$ | Mixed | 0.121 | 0.043 | 0.104 | 0.028 |

![Error against time with self-gravity after uniform, breathing and mixed kicks. After the uniform kick the cold and hot errors coincide and their difference stays at zero](figures/self_gravity_errors.png)

*The main Jeans form only, 400 pc north of the plane, up to 300 Myr. [Parameters and commit](figures/self_gravity_errors.json).*

* **The comparison can miss an error completely.** After a uniform kick, least squares and the main Jeans form give both populations the same error of 0.071 and almost no difference.
* **Averaging the two sides removes that error.** It does nothing for a breathing kick.
* **The $\langle v^2\rangle$ form behaves differently.** It shows a difference after a uniform kick, because the disc’s own motion adds to $\langle v^2\rangle$. That term is an effect of the method.
* **The breathing kick gives a clear difference.** Its size is close to the cold error and well above the hot error, so it is not a direct measure of either.

With no kick, every value is below 0.001. After a uniform or breathing kick, finer settings change the errors by less than 0.002 up to 300 Myr. The mixed kick was not checked. See [numerical convergence](specs/convergence.md#results).

*Run at commit `0670dc5` with the default settings of `scripts/self_gravity_table.py`: 400,000 particles per population, and no random numbers. The script also writes the south side, the 0 to 100 Myr window and the full parameters.*

## Recovering gravity from mock stars

The mocks test whether the star-based Jeans estimators agree with the smooth model. There are 48 comparisons: two forms, three cases (steady, uniform and breathing), two populations and four heights (±400 and ±800 pc), 200 Myr after the kick.

* With 1,000,000 stars per population, every estimate is within two standard errors of the noise-free value.
* At 800 pc, the cold population has only 160 to 1,374 stars in the 200 pc window. Its standard errors are 0.10 to 0.49, against 0.08 to 0.12 for the hot population.

This shows that each estimator recovers what the smooth model gives. After a kick, that value still contains the disequilibrium error.

*Run at commit `0670dc5` with the default settings of `scripts/make_mock.py` and random seed 1.*

## Not done yet

* No estimate from real stars can be trusted yet. A [first pass](first-pass.md) has been run, without allowing for missing stars.
* The population difference has not been tested as a predictor of the error on held-out runs. The [plan](plan/stages.md) sets the thresholds for that test.

The [plan](plan/toy-results.md) also reports earlier checks, such as slow forcing, weaker breathing and velocity errors. This package does not yet reproduce them.
