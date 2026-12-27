# Estimators and error measures

Each estimator takes a snapshot and returns the acceleration that would hold it steady. The [theory page](theory.md) explains why the answer is wrong after a disturbance.

## Estimators

| Name | Method | Used on |
|---|---|---|
| Least squares | Finds the acceleration at each height that best satisfies the steady-state Boltzmann equation. Squared residuals are weighted by 1/f, which suits star counts | Smooth models |
| Jeans | $a = \frac{1}{\nu}\frac{\partial(\nu\langle v^2\rangle)}{\partial z}$ | Smooth models |
| Jeans from stars | The same equation averaged over a window in height, so that no noisy gradient is needed. Also gives a standard error for sampling noise | Lists of stars |
| Pointwise | $-v\,\frac{\partial f/\partial z}{\partial f/\partial v}$ at each velocity | Checks of the theory |

!!! note "An open choice"

    The Jeans estimators use $\langle v^2\rangle$ without subtracting the mean velocity. When the whole disc moves, this adds an error of about $(u/\sigma)^2$ times the acceleration, which is larger for cold stars. It creates a difference between populations. Whether to subtract the mean [has not been decided](https://github.com/Joe-Heffer/dualgrav/issues/25).

## Measuring the error

* **Error** is the estimate minus the true acceleration, in km/s/Myr.
* **RMS error** is taken over a window of time after the kick: 0 to 100, 100 to 300 or 300 to 600 Myr. Errors swing between positive and negative, so a single moment can mislead.
* **Population difference** is the cold estimate minus the hot estimate. The true acceleration cancels.
* **Two-sided average** combines the two sides of the plane, after reversing the sign on the south side.

## Rules for comparing

* Compare populations using the same estimator, and report which one was used.
* Do not use the correlation between the population difference and the cold population’s error as evidence. The difference contains the cold error, so the correlation is high by construction.
* Fix decision thresholds before runs, and do not change them after seeing a result.
* Keep training and held-out simulation runs separate.

## Checks

The tests compare the code with known answers. Examples are a steady state, which should give the true acceleration, and a uniform kick with self-gravity, which has an exact solution. Reference errors for model 1 were calculated separately.
