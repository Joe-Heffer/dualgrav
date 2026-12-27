# False signals

Several effects can make two populations disagree when the Galaxy is in a steady state. The sizes below are estimates from the 1D toy model, for populations of 12 km/s (cold) and 25 km/s (hot) unless stated. Accelerations are in km/s/Myr. The tests for these effects are under [Null and selection tests](tests.md).

## Selection and smoothing

* **Selection.** An unmodelled selection gradient adds a false acceleration of about $\sigma^2\,\nabla\ln(S_\text{true}/S_\text{model})$. A gradient of 10% per kpc adds 0.064 to the hot population and 0.015 to the cold one. The same mistake affects the hot baseline more. It would take about 30% per kpc to imitate the whole difference at 100 to 300 Myr after a uniform kick.
* **Smoothing.** Smoothing a steady-state distribution by 100 pc and 4 km/s shifts the cold and hot results by 3.6% and 2.2% at 400 pc, and by 7.0% and 1.6% at 800 pc. The amount of smoothing in a trained flow is unknown.

## Velocity errors in Gaia DR3

An uncorrected error of 6.4 km/s, the median for Gaia radial velocities at G_RVS = 14, raises $\sigma^2$ by 28% for the cold population and 7% for the hot one. At G_RVS = 12 the error is 1.3 km/s, giving 1.2% and 0.3%. The effect on vertical velocity depends on direction.

## Gaia DR4 velocity errors

Median errors for stars of 3,500 to 6,500 K were read from Figure 6 of [arXiv:2612.05093](https://arxiv.org/abs/2612.05093), to about 10%. The last three columns give the false difference between two populations, as a share of the true acceleration, if the errors are not corrected. They use the root mean square error, which is larger than the median, and assume a vertical line of sight, which is the worst case.

| G_RVS | Median error (km/s) | 12 and 25 km/s | 16 and 21 km/s | 19 and 37 km/s |
|---|---|---|---|---|
| 11 | 0.37 | 0.1% | 0.03% | 0.04% |
| 12 | 0.75 | 0.4% | 0.1% | 0.2% |
| 13 | 1.7 | 2.1% | 0.6% | 0.8% |
| 14 | 4.0 | 11% | 3.5% | 4.4% |
| 15 | 9.1 | 56% | 17% | 21% |

* **The error rises quickly beyond magnitude 12.** To keep the false difference below 0.4%, the uncorrected limits are 12.0, 12.7 and 12.5 for the three pairs. If the squared error can be corrected to 10%, they become 13.4, 14.1 and 13.9.
* **Hotter stars are worse.** From 6,500 to 8,500 K, the median is about 2.4 km/s at magnitude 12 and 5.5 km/s at 13.
* **The magnitude limit depends on temperature.** Valid velocities stop at 14 for 6,500 to 8,500 K and for the coolest stars, at 12 above 8,500 K, and at 16 for the rest. This changes the mix of stars with distance.
* **Red clump stars are little affected nearby.** With an assumed absolute magnitude of −0.4 and no dust, they reach magnitude 11.1 at 2 kpc.

This assumes that both populations have the same errors at each height. Proper motion and distance errors are not included, and they matter most near the plane.
