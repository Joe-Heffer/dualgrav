# Episode 3: Bending, breathing, and shared errors

| Field | Value |
|---|---|
| Source page | [The question](../project/question.md) |
| Target duration | 2 min 45 s (about 340 words) |
| Audience | Scientifically curious viewers; physicists outside Galactic dynamics |
| Key takeaway | The project measures how much error a population comparison catches and misses, and applies that calibrated test to Gaia data |
| What this video does not claim | A working correction method is not guaranteed, and the project does not settle whether dark matter exists |

## Visual assets

* Simple historical card: `Oort (1932)` weighing the disc with stars.
* Simple diagram: `Bending` (whole disc moves together) vs. `Breathing` (north and south move in opposite directions).
* Existing animation: kick comparison from the [question page](../project/question.md) (`../figures/explain_populations.png`).
* Text card showing the target statement with placeholders `X%` and `Y%`.
* Diagram listing the core outputs and the conditional follow-ups.

![Velocity and height distributions of the cold and hot toy populations](../figures/explain_populations.png)

## Scene-by-scene script

| Time | Visual | Narration |
|---|---|---|
| 0:00–0:25 | Quote card fades in cleanly: `When stellar populations disagree about the Milky Way’s gravity, how much of the disagreement is caused by disequilibrium, and how much of the true error does it miss?` | Here is the core question of the project. When two groups of stars disagree about the Milky Way’s gravity, how much of that gap comes from disequilibrium, and how much of the true error does the comparison miss? |
| 0:25–0:55 | Animated stars bobbing up and down in a vertical slice of the disc, with a label `Oort (1932)`. Then the scene freezes into a Gaia snapshot. | Weighing the disc with stars is nearly a century old. In 1932, Jan Oort used vertical star motions to measure the pull near the Sun, and even compared different groups of stars as a check. Surveys like Gaia give us far more stars, but still only one snapshot. They show where stars are and how fast they move, not how the pattern is changing. |
| 0:55–1:30 | Two animated side-by-side discs based on `explain_populations.png`. Left: `Bending` — whole slab shifts up and down together. Right: `Breathing` — top and bottom move away from the plane, then back together. Corner tag: `SIMULATED — 1D TOY MODEL`. | Two simple disturbances matter most. A bending wave moves the whole disc up and down together. A breathing wave makes the disc thicker and thinner, with the two sides moving in opposite directions. In 2017, Banik, Widrow and Dodelson proposed comparing populations to spot this. Subtract one estimate from another and true gravity cancels out. What stays behind can only be disequilibrium, selection effects, or method error. |
| 1:30–2:00 | Show a simple equation strip without clutter: `Pop A − Pop B = (error A) − (error B)`. Shared block of error slides out and disappears. | It is like dropping two different atoms in the same laboratory field to isolate systematic effects. Yet published studies disagree on what causes real differences—tilt, data limits, the rotation curve, or disequilibrium. Worse, any error that both populations share vanishes in the difference. Banik and colleagues showed a simulated case where three populations agreed far better with each other than with the truth. |
| 2:00–2:25 | Display the fill-in-the-blank statement: `If two populations agree to within X%, the acceleration could still be wrong by up to Y%.` Highlight `X` and `Y` as not yet known. | So the goal is practical. We want a calibrated rule researchers can actually use: if two populations agree to within X per cent, the acceleration could still be wrong by up to Y per cent, for disturbances of this kind. Right now, X and Y are not known. One combined main paper will pair that simulation calibration with a real Gaia analysis. |
| 2:25–2:45 | Checklist graphic showing `Core: simulation calibration + Gaia DR3/DR4 + pulsar check` and faded box `Conditional: flows + joint fit`. | A negative simulation result, or a weak upper limit from Gaia, still completes the project. Normalising-flow maps and a joint disequilibrium fit are conditional follow-ups that run only if earlier tests pass. Next time, we look under the hood at the theory behind these errors. |

## On-screen text and callouts

* `Question version 3.2 (28 December 2026)`
* `Bending: both sides move the same way`
* `Breathing: both sides move in opposite directions`
* `Core hypotheses: H1, H2, H4, H6 (H5 supports; H3 is a follow-up)`
* `Project does not depend on a positive detection or a working joint fit`

## Credits and links

* Citations referenced on the source page: Oort (1932), Read (2014), de Salas and Widmark (2021), Antoja et al. (2018), Banik, Widrow and Dodelson (2017), Büdenbender et al. (2015), Sivertsson et al. (2018), Widrow et al. (2014), Haines et al. (2019), Sivertsson et al. (2022).
* Previous episode: [Episode 2: Why it matters](02-why-it-matters.md).
* Next episode: [Episode 4: How steady-state estimates break](04-theory.md).
