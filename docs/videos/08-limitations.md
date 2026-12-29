# Episode 8: What we still don’t know, and what comes next

| Field | Value |
|---|---|
| Source page | [Limitations](../results/limitations.md) |
| Target duration | 2 min 30 s (about 305 words) |
| Audience | Scientifically curious viewers; physicists outside Galactic dynamics |
| Key takeaway | Today’s work leaves major gaps—1D models, unreviewed proofs, sparse high-α stars, and large selection uncertainties—and the next steps address them directly |
| What this video does not claim | Nothing in the repository yet supports a claim about the Milky Way’s gravity or local dark matter density |

## Visual assets

* Clean checklist card grouped under `Toy models`, `Calibration and checks`, and `Real stars`.
* Simple bar graphic comparing `Red clump high-α stars available` vs. `Stars needed` (factor of 8 to 12 short per window; roughly 4× short full-sky for best-case full-height fit).
* Simple roadmap strip: `Held-out 1D & 3D runs` → `Locked selection & Null Test 2` → `Gaia DR3 (other 300°)` → `Gaia DR4` → `Combined main paper`.
* End card with links to the documentation site and GitHub repository.

## Scene-by-scene script

| Time | Visual | Narration |
|---|---|---|
| 0:00–0:20 | Plain title card: `Nothing here yet supports a claim about the Milky Way’s gravity.` Soft fade into three grouped columns: `Simulations`, `Checks`, `Real stars`. | Before wrapping up, it is worth being blunt about what this project has not shown yet. Nothing in the repository today supports a claim about the Milky Way’s gravity. Here are the main limits still standing in the way. |
| 0:20–0:55 | Column 1 (`Simulations`) fills with short bullets: `1D only (no tilt)`, `Uniform halo`, `Idealised kicks`, `Late-time self-gravity > 0.002 km/s/Myr`. | First, the toy models. They have only one dimension, so they leave out tilt, selection effects, and measurement noise. Their dark matter halo is uniform and sits completely still. And with self-gravity turned on, late times from six hundred to fifteen hundred megayears still miss our numerical error limit of zero point zero zero two kilometres per second per megayear. |
| 0:55–1:25 | Column 2 (`Checks`) fills in: `Training runs only`, `Proofs pending specialist review`, `Pulsars: ~35–38% limit`. | Second, calibration and checks. Every Stage 1 number so far comes from training runs; the held-out runs that actually decide the result have not been made. Our Lean 4 proofs and computer-algebra checks pass, but a specialist still needs to review them. And external pulsar timing can currently catch a shared error only around thirty-five to thirty-eight per cent—too coarse for a five or ten per cent shift. |
| 1:25–2:00 | Column 3 (`Real stars`) fills in with a bar chart showing `High-α red clump stars: 8–12× too few` and a warning bar `Provisional selection bias allowance: 28–117%`. | Third, real stars. We have eight to twelve times too few high-alpha red clump stars in each height window, and even the rest of the sky is unlikely to hold enough. Using all giants might fix the count, at the cost of extra model bias. Some stars are also mislabelled by chemistry, and in a provisional test the allowance for selection bias still spans twenty-eight to one hundred and seventeen per cent of the pull. |
| 2:00–2:30 | Roadmap strip lights up left to right: `Held-out 1D & 3D runs` → `Locked selection & null tests` → `Gaia DR3` → `Gaia DR4` → `Paper + open code`. Fade to repository URL and series index link. | Those limits tell us exactly what comes next: held-out one-dimensional and three-dimensional simulations, a tighter selection model and null tests inside the development slice, and then the locked Gaia DR3 and DR4 comparisons. Remember the core lesson: two populations agreeing closely is not proof they are right. The code, docs, and results are all open on GitHub—follow along as the real tests come in. |

## On-screen text and callouts

* `Status (Dec 2026): no claim about the Milky Way’s gravity yet`
* `Self-gravity convergence limit: 0.002 km/s/Myr (best late-time run: 0.0026)`
* `Pulsar limit today: ~35–38% (cannot yet test 5–10% shared error)`
* `High-α red clump shortfall: 8–12× per window (~4× full-sky for full-height fit)`
* `APOGEE cross-contamination (best case): 1.5% low-α · 4.7% high-α`
* `All code and docs: github.com/Joe-Heffer/dualgrav`

## Credits and links

* Further reading: [Limitations](../results/limitations.md), [Stage 1 design](../methods/stage1-design.md), [Pulsar detectability](../methods/pulsar-detectability.md), [Full-height fit](../results/full-height-fit.md), [Null Test 2](../results/null-test-2.md).
* Previous episode: [Episode 7: First pass on real Gaia stars](07-real-stars.md).
* Back to [Video series plan](index.md).
