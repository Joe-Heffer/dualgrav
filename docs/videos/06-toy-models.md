# Episode 6: What the 1D toy models show

| Field | Value |
|---|---|
| Source page | [Toy model results](../results/toy-models.md) |
| Target duration | 2 min 45 s (about 360 words) |
| Audience | Scientifically curious viewers; physicists outside Galactic dynamics |
| Key takeaway | With self-gravity, a uniform kick hides completely in the population difference, a breathing kick stands out, and slow spiral forcing fools both populations against the smooth field |
| What this video does not claim | All numbers are simulated 1D toy models; they are not predictions for the Milky Way |

## Visual assets

* Existing animation: phase spiral from `../figures/explain_toy.png`.
* Existing figure: self-gravity error curves from `../figures/self_gravity_errors.png`.
* Existing figure: fixed-potential reference errors from `../figures/toy_reference.png`.
* Simple table overlay comparing `Uniform kick` vs. `Breathing kick` (100–300 Myr, 400 pc north, main Jeans form).

![Error against time with self-gravity after uniform, breathing and mixed kicks](../figures/self_gravity_errors.png)

## Scene-by-scene script

| Time | Visual | Narration |
|---|---|---|
| 0:00–0:25 | Corner tag locks on: `SIMULATED — 1D TOY MODEL`. Show `explain_toy.png` winding into a phase spiral. Labels: `Cold: 12 km/s`, `Hot: 25 km/s`, `Kick: 5 km/s`. | Before touching real stars, we test the idea on a simulated one-dimensional disc where we know the true gravity. We take a cold group at twelve kilometres per second and a hot group at twenty-five, and hit them with a five kilometre per second kick. These are toy models, not predictions for the Milky Way. |
| 0:25–0:55 | Watch the spiral tighten in height-velocity space while the error curves swing above and below zero. Label: `Phase spiral (not a spiral arm)`. | Stars that travel further from the plane take longer to return. So in height and velocity, the population winds up into a phase spiral—like the one Gaia found in 2018. This is not a spiral arm; the model has no horizontal directions. While it winds, the steady-state gravity estimate swings above and below the truth. The swings fade faster for the hotter stars. |
| 0:55–1:35 | Transition to `self_gravity_errors.png`. Highlight the `Uniform` panel first: cold and hot curves lie right on top of each other (`0.071 km/s/Myr`, `diff < 0.001`). Then show the two-sided average collapsing to `< 0.001`. | Now turn on self-gravity, so the stars pull on each other. After a uniform kick, between one hundred and three hundred megayears, both populations make the exact same error at four hundred parsecs: zero point zero seven one kilometres per second per megayear. Their difference is under zero point zero zero one. The comparison misses the error completely. Fortunately, averaging the north and south sides of the plane wipes that error out. |
| 1:35–2:05 | Highlight the `Breathing` panel of `self_gravity_errors.png`: cold error `0.171`, hot error `0.053`, difference `0.155`, two-sided hot still `0.053`. Brief callout noting the `Jeans ⟨v²⟩` form behaves differently. | A breathing kick tells the opposite story. The cold error is zero point one seven one and the hot error is zero point zero five three. Their difference jumps to zero point one five five—clearly visible, though not a direct measure of either error—and averaging the two sides does nothing to remove it. Notice also that the estimator matters: the Jeans form without subtracting the mean velocity shows a false difference even after a uniform kick. |
| 2:05–2:35 | Simple bar comparison for a continuing spiral-like force (600 Myr period, 10% disc pull, 300–600 Myr): error vs. total acceleration `0.002 / 0.001`, error vs. smooth acceleration `0.096 / 0.097` at 400 pc. | What about a repeating spiral-like force instead of a sudden kick? When it varies slowly, stars nearly keep up, so errors against the total acceleration are tiny. But against the smooth average field, both populations are wrong by about zero point one and agree closely—the estimate simply counts the spiral’s own pull as smooth gravity. |
| 2:35–2:45 | Brief warning card: `Leaves out tilt, selection, and measurement errors`. End card links to Episode 7. | Remember what these toy models leave out: three-dimensional tilt, selection effects, and measurement noise. They do not show that hot stars are safer in real data. Next time: what happened when we ran the pipeline on real Gaia stars. |

## On-screen text and callouts

* `SIMULATED — 1D TOY MODEL (not Milky Way predictions)`
* `True pull at 400 pc: 1.54 km/s/Myr (halo: ~0.19 km/s/Myr)`
* `Uniform kick (self-gravity, Jeans, 100–300 Myr): cold 0.071 · hot 0.071 · diff < 0.001`
* `Breathing kick (self-gravity, Jeans, 100–300 Myr): cold 0.171 · hot 0.053 · diff 0.155`
* `Continuing force (600 Myr period, 400 pc): ~0.10 km/s/Myr vs. smooth field`

## Credits and links

* Citations referenced on the source page: Antoja et al. (2018), Büdenbender et al. (2015).
* Further reading: [Toy model results](../results/toy-models.md), [Toy models (methods)](../methods/toy-models.md), [Numerical convergence](../methods/convergence.md).
* Previous episode: [Episode 5: Stages, locked rules, and null tests](05-study-design.md).
* Next episode: [Episode 7: First pass on real Gaia stars](07-real-stars.md).
