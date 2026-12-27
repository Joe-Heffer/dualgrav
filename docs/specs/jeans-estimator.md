# Jeans estimator

The population comparison uses two forms of the vertical Jeans equation. Both are reported, by name, with every result.

| Name | Formula | Role |
|---|---|---|
| `jeans_central` | $a = \frac{1}{\nu}\frac{\partial(\nu\sigma^2)}{\partial z}$, with $\sigma^2 = \langle v^2\rangle - u^2$ | Main result |
| `jeans_raw` | $a = \frac{1}{\nu}\frac{\partial(\nu\langle v^2\rangle)}{\partial z}$ | Reported beside it |

Here $\nu$ is the number density and $u$ the mean vertical velocity at each height.

* **Decisions use the main form.** Thresholds are judged on `jeans_central`. Do not switch to `jeans_raw` after seeing a result
* **Compare like with like.** Use the same form for both populations

## Errors after a disturbance

Both follow from the 1D Jeans equations:

* **`jeans_central`:** $-\frac{\partial u}{\partial t} - u\,\frac{\partial u}{\partial z}$
* **`jeans_raw`:** $-\frac{\partial u}{\partial t} - u\,\frac{\partial \ln\nu}{\partial t}$

When the disc moves as a rigid body, $\partial u/\partial z$ is zero. The first form then has the same error for every population. The second has an extra error of about $(u/\sigma)^2$ times the acceleration, which is larger for cold stars.

## Reasons

RMS cold–hot differences in km/s/Myr with self-gravity, at 400 pc and 100 to 300 Myr after a 5 km/s kick:

| Kick | `jeans_central` (south, north) | `jeans_raw` (south, north) |
|---|---|---|
| Uniform | 0.001, 0.001 | 0.113, 0.120 |
| Breathing | 0.155, 0.155 | 0.158, 0.158 |
| Mixed | 0.068, 0.092 | 0.081, 0.104 |

* **The main form responds mainly to breathing.** The [plan](../plan.md#what-the-test-is-for) uses the comparison to detect breathing. The response of `jeans_raw` to a uniform kick reflects the disc’s motion, and not a change in the shape of the distribution
* **It does not depend on the Sun’s vertical velocity.** An error in that velocity adds a constant to every star, which cancels. With `jeans_raw`, an error of 1 km/s gives a steady disc a false difference of 0.007
* **It agrees with least squares after a uniform kick with self-gravity,** so results from the two can be compared
* **`jeans_raw` is kept** because the gap between the two forms shows how much of a difference comes from bulk motion

## What it does not do

* **A small difference does not mean a small error.** After the uniform kick, `jeans_central` has an error of 0.071 in both populations. Their difference misses it
* **It is not always less sensitive to a uniform kick.** In the fixed potential, where the disc does not move as a rigid body, the difference is 0.262 with `jeans_central` and 0.219 with `jeans_raw`

## Lists of stars

`jeans_from_stars` fits $u$ as a straight line in height to the stars in the window, then subtracts it. A constant would leave part of a breathing flow behind. A line removes any flow that is constant or proportional to height. Curvature of $u$ within the window is not removed. The function needs at least three stars.

## What had been seen

The form was fixed on 27 December 2026, after seeing the simulated results above and the [star counts](first-pass-sample.md#star-counts) of the first-pass sample. No velocities of real stars had been downloaded, and no gravity had been estimated from them. Earlier simulated results used only the $\langle v^2\rangle$ form, under the name `jeans`. Their values are unchanged.

*Self-gravity values run at commit `0670dc5` with the default settings of `scripts/self_gravity_table.py`. The fixed-potential and 1 km/s values came from a one-off check that is not in the package.*
