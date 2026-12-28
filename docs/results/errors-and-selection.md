# Errors and selection

Results of the checks set out under [methods](../methods/errors-and-selection.md), where every choice was fixed before the first run.

## Which population is best

This repeats the lost script `baseline-population-check.py` in the fixed potential, with [assumed selection and tilt errors](../methods/errors-and-selection.md#error-against-dispersion). Total errors are in km/s/Myr, with `jeans_central`, at 400 pc and 600 to 1,000 Myr after a uniform kick:

| Dispersion (km/s) | Disturbance | Selection and tilt | Star numbers | Total |
|---|---|---|---|---|
| 12 | 0.047 | 0.017 | 0.004 | 0.050 |
| 16 | 0.018 | 0.030 | 0.005 | **0.035** |
| 20 | 0.009 | 0.046 | 0.008 | 0.048 |
| 25 | 0.005 | 0.073 | 0.012 | 0.074 |
| 37 | 0.002 | 0.159 | 0.030 | 0.162 |

* **The early figures are reproduced.** They were 0.035 at 16 km/s and 0.073 at 25 km/s
* **The best dispersion falls as the disturbance ages.** Over two kicks and three heights it is 25 to 30 km/s in the first 100 Myr, and 12 to 20 km/s at 600 to 1,000 Myr
* **The hottest populations are never best.** This holds for 37 and 45 km/s in all 24 cases, with both estimators
* **The count of best cases differs from the early one.** For `jeans_central`, 25 km/s is best in 6 of 24 cases, a cooler population in 13 and a hotter one in 5. For least squares the numbers are 9, 14 and 1. The early count was 13, 8 and 3, for heights that were not recorded

The assumed selection and tilt errors decide where the balance falls. They are not measurements, so this does not choose a population for real data.

## The early figures for selection and smoothing

All 11 figures from checks 4 to 6 of the diagnostic script are reproduced within the tolerance fixed first.

| Quantity | Early | Package |
|---|---|---|
| False pull from 10% per kpc of selection, 12 km/s | 0.015 | 0.0147 |
| The same, 25 km/s | 0.064 | 0.0639 |
| Smoothing by 100 pc and 4 km/s, 12 km/s, at 400 and 800 pc | −3.6%, +7.0% | −3.59%, +7.00% |
| The same, 25 km/s | −2.2%, +1.6% | −2.21%, +1.63% |
| $\sigma^2$ fit to four populations, uniform kick | 0.17 | 0.173 |
| 25 km/s alone, uniform kick | 0.07 | 0.074 |
| False selection gradient from disequilibrium, per kpc | 14% | 14.3% |
| $\sigma^2$ fit to two populations, breathing kick | 0.180 | 0.180 |
| 25 km/s alone, breathing kick | 0.034 | 0.034 |
