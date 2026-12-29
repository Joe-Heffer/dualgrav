# Episode 4: How steady-state estimates break

| Field | Value |
|---|---|
| Source page | [Theory](../project/theory.md) |
| Target duration | 3 min 00 s (about 375 words) |
| Audience | Scientifically curious viewers; physicists outside Galactic dynamics |
| Key takeaway | The error depends on which estimator you use, two populations share rigid-body errors, and selection mistakes hit hot stars harder |
| What this video does not claim | The theory checks and Lean proofs have not yet been reviewed by a specialist |

## Visual assets

* Simple phase-space plane (`height z` vs. `vertical velocity v`) with contours of star density.
* Three cards comparing estimators: `Least squares`, `Jeans (mean subtracted)`, and `Jeans (v²)`.
* Visual diagram of a rigid-body shift north vs. south showing `Two-sided average` cancelling a bending error, while a breathing error stays.
* Existing figure: selection bias sketch (`../figures/explain_selection.png`).

![Sketch showing how missing stars distort the inferred gravity pull](../figures/explain_selection.png)

## Scene-by-scene script

| Time | Visual | Narration |
|---|---|---|
| 0:00–0:30 | Phase-space plot of height against vertical velocity. Three labels appear: `Time change (hidden)`, `Height slope (seen)`, `Velocity slope (seen)`. The hidden term fades to zero. | Stars rarely collide, so their density in height and velocity obeys the collisionless Boltzmann equation. A snapshot tells us how the density changes with height and with velocity, but not how it changes with time. A steady-state estimate simply sets that time change to zero. In a real steady state, every velocity gives the same acceleration. Any change with velocity is a warning sign. |
| 0:30–1:05 | Three horizontal cards appear one by one with plain labels: `Least squares`, `Jeans (mean subtracted)`, `Jeans ⟨v²⟩`. A small stamp appears: `Always compare like with like`. | When we average over velocity to get one number per height, the error depends on how we average. A least-squares fit, the Jeans equation with the mean velocity subtracted, and the Jeans equation without subtracting the mean all react differently to motion. That is why two populations must always be compared using the same estimator. Mix methods, and you invent a disagreement out of thin air. |
| 1:05–1:40 | Two contour plots overlap on the same height-velocity plane, one compact (`cold`) and one broad (`hot`). Highlights show both contours share the same shape, just weighted differently. | Now ask a sharp question: in one dimension, what does a second population actually add? If both populations start as functions of the same vertical energy, they feel the same gravity and stay functions of the same distorted quantity after a kick. Point by point, they give identical estimates. In that ideal case, a second population adds coverage and precision, not a new shape. Three-dimensional effects, such as radial coupling or young stars, could break this. Stage 1 tests how big they are. |
| 1:40–2:15 | Split view of a disc slab. Top: rigid-body motion up (`same sign error both sides`); averaging north and south cancels it. Bottom: breathing motion (`opposite sign error both sides`); averaging leaves it behind. | Some errors are completely shared. If the whole disc shifts as a rigid body inside a uniform halo, both populations see the same acceleration error. Their difference is zero for least squares and for the main Jeans form. Fortunately, real gravity flips sign across the plane while that error does not, so averaging the two sides removes it. A breathing error flips sign just like gravity, so averaging does not help. |
| 2:15–2:45 | Show `explain_selection.png`. Two bars grow with `σ²`: a small bar for cold stars and a much larger bar for hot stars. | Finally, watch out for missing stars. If a survey misses more stars at some heights than the model expects, it creates a false acceleration proportional to the velocity dispersion squared. That hits a hot population much harder than a cold one—so an unmodelled selection error can masquerade as disequilibrium. |
| 2:45–3:00 | Brief card: `Computer algebra + Lean 4 checked · Specialist review pending`. End card links to Episode 5. | The key error formulae and uniqueness results are checked by computer algebra, and some are proved in Lean 4, though a specialist has not yet reviewed them. Next time: how the study is designed to keep us from fooling ourselves. |

## On-screen text and callouts

* `Collisionless Boltzmann snapshot: ∂f/∂t is missing`
* `Main estimator: Jeans with mean velocity subtracted`
* `In 1D with shared initial energy: same pointwise estimates`
* `False selection acceleration ≈ σ² ∂/∂z ln(S_true / S_model)`
* `Not yet reviewed by a specialist`

## Credits and links

* Citations referenced on the source page: Read (2014), An et al. (2021).
* Further reading: [Error formulae](../methods/error-formulae.md), [Uniqueness proofs](../methods/uniqueness.md), [Claims and checks](../methods/claims.md).
* Previous episode: [Episode 3: Bending, breathing, and shared errors](03-the-question.md).
* Next episode: [Episode 5: Stages, locked rules, and null tests](05-study-design.md).
