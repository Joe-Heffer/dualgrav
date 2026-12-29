# Episode 7: First pass on real Gaia stars

| Field | Value |
|---|---|
| Source page | [First pass: real stars](../results/first-pass.md) |
| Target duration | 2 min 45 s (about 385 words) |
| Audience | Scientifically curious viewers; physicists outside Galactic dynamics |
| Key takeaway | The draft pipeline ran end to end in the development slice, found an unphysical sign at +400 pc, and traced it mainly to dust hiding high-α stars near the plane |
| What this video does not claim | This is a draft test of the pipeline, not a measurement of the Milky Way’s gravity |

## Visual assets

* Existing real-star image: chemistry split from `../images/first_pass_abundance.png`.
* Existing figure: four-window gravity estimates from `../figures/explain_first_pass.png`.
* Existing real-star image: height count profile from `../images/first_pass_heights.png`.
* Existing real-star image (optional cutaway): dust count audit from `../images/count_audit.png`.

![Estimated pull towards the plane from low-alpha and high-alpha stars in four height windows, beside the difference between them](../figures/explain_first_pass.png)

## Scene-by-scene script

| Time | Visual | Narration |
|---|---|---|
| 0:00–0:25 | Corner tag locks on: `DRAFT — NOT A GRAVITY MEASUREMENT`. Show `first_pass_abundance.png` with the dividing line between `Low-α` and `High-α` red clump stars. | To find the weakest step in our pipeline, we ran a draft first pass on real red clump stars inside the sixty to one hundred and twenty degree development slice. This is not a measurement of gravity. It leaves out dust, missing stars, tilt, and radial offsets. We split the stars by chemistry—low-alpha and high-alpha—not by how fast they move. |
| 0:25–0:55 | Transition to `explain_first_pass.png`. Highlight the four height windows: `−800`, `−400`, `+400`, and `+800 pc`. Pause on the `+400 pc` point. | Here are the vertical pull estimates in four height windows using the main Jeans estimator. In three windows, the two populations agree within one point seven standard errors—though the error bars are far too wide to test a few per cent effect. At plus four hundred parsecs, they disagree by three point one standard errors. Even stranger, the high-alpha estimate points the wrong way: minus zero point four six plus or minus zero point six two kilometres per second per megayear. |
| 0:55–1:30 | Show `first_pass_heights.png`. Trace the steep fall-off for low-α stars against the flat counts (`313, 323, 293, 354`) for high-α stars across `+400 pc`. | Gravity does not push stars out of the Galaxy, so that result was an immediate warning sign. Looking at the data afterwards—strictly as an exploratory check—we found the culprit in the star counts. Normal low-alpha counts drop steeply away from the plane. Across the plus four hundred parsec window, the high-alpha counts stay flat: three hundred and thirteen, three hundred and twenty-three, two hundred and ninety-three, and three hundred and fifty-four in steps of one hundred parsecs. |
| 1:30–2:10 | Show `count_audit.png` (or simple dust overlay). Display: `Low dust: 5–11% high-α` vs. `Heavy dust: 0.3–2% high-α`. Animate the `+400 pc` high-α point moving from `−0.46` up into the band `0.64 to 1.38`. | A later audit pointed straight at dust. At two hundred to five hundred parsecs north of the plane, high-alpha stars make up five to eleven per cent of the sample behind little dust, but only zero point three to two per cent behind heavy dust. Dust sits thickest near the plane, flattening the apparent drop in counts. Adjusting for that shifts the high-alpha pull from minus zero point four six up to between zero point six four and one point three eight. |
| 2:10–2:45 | Brief two-column card: `Still left out: Tilt (up to 9.5% on high-α) · Different mean radii (−3.1% to −8.8%) · Too few high-α stars`. End card links to Episode 8. | Dust is not the only problem. The estimates are far too noisy: the error bars on the difference are forty to fifty per cent of the pull, when we need a few per cent. Tilt and different mean radii are not yet removed either, and each can shift the difference by several per cent. That is why we lock a selection model and null tests before looking at the rest of the sky. Next time: what we still do not know, and what comes next. |

## On-screen text and callouts

* `DRAFT — NOT A GRAVITY MEASUREMENT`
* `Development slice only (l = 60°–120°)`
* `+400 pc: low-α 1.46 ± 0.05 · high-α −0.46 ± 0.62 · diff 1.91 ± 0.62 km/s/Myr (3.1σ)`
* `Exploratory count audit (post-hoc): high-α share drops behind heavy dust`
* `Error bars on difference: 0.61–0.79 km/s/Myr (40–50% of the pull)`

## Credits and links

* Further reading: [First pass: real stars](../results/first-pass.md), [Count audit](../results/count-audit.md), [Errors and selection](../results/errors-and-selection.md), [Sample of real stars](../methods/sample.md).
* Previous episode: [Episode 6: What the 1D toy models show](06-toy-models.md).
* Next episode: [Episode 8: What we still don’t know, and what comes next](08-limitations.md).
