# Episode 5: Stages, locked rules, and null tests

| Field | Value |
|---|---|
| Source pages | [Stages and decisions](../study/stages.md), [False signals and null tests](../study/false-signals.md) |
| Target duration | 2 min 45 s (about 290 words) |
| Audience | Scientifically curious viewers; physicists outside Galactic dynamics |
| Key takeaway | Thresholds are fixed before held-out tests, real-data choices are locked inside a 60° slice of sky, and null tests measure false signals |
| What this video does not claim | The held-out simulations and locked full-sky Gaia analyses have not been run yet |

## Visual assets

* Simple horizontal pipeline graphic showing Stages 0 to 5, with `Core` and `Conditional follow-up` badges.
* Existing figure: development slice diagram (`../figures/explain_slice.png`).
* Simple icon grid showing false signals: selection gradient, mean radius offset, Gaia velocity errors.
* Clean summary table for Null Tests 1, 2, and 3.

![Diagram of the 60 to 120 degree Galactic longitude development slice and the remaining 300 degrees held back](../figures/explain_slice.png)

## Scene-by-scene script

| Time | Visual | Narration |
|---|---|---|
| 0:00–0:35 | Horizontal pipeline builds left to right: `Stage 0: Novelty`, `Stage 1: Shared error`, `Stage 2: Published disagreements`, `Stage 3: Gaia DR3 (Jeans)`, `Stage 5: Gaia DR4`. Two boxes sit slightly below, dashed: `Stage 3: Flows` and `Stage 4: Joint fit`. | When you test a diagnostic, it is easy to move the goalposts after seeing the data. So the study is split into staged gates. Stages zero, one, two, three with the Jeans method, and five are the core work. More ambitious steps—normalising-flow maps and a joint disequilibrium fit—are conditional follow-ups. They go ahead only if Stage 1 earns it. |
| 0:35–1:05 | Padlock icon snaps onto `Decision thresholds`, `Training runs`, and `Held-out runs` (greyed out). Text: `Primary pair: 16 and 21 km/s`. | Every decision threshold is fixed before the runs it judges, and never adjusted afterwards. Training runs are kept strictly separate from held-out runs. In Stage 1, for example, we test the primary pair of sixteen and twenty-one kilometres per second on held-out simulations, and check whether two populations beat a single-population velocity test in three dimensions. |
| 1:05–1:35 | Show `explain_slice.png`. Highlight the `l = 60° to 120°` wedge while the other `300°` stays dimmed behind a lock icon. | Real Gaia data follows the same discipline. Until every sample cut, dust model, and null-test threshold is committed, real-star work stays inside one development slice: Galactic longitude sixty to one hundred and twenty degrees. The remaining three hundred degrees of sky stay untouched until choices are locked. |
| 1:35–2:15 | Three cards appear: `Selection gradient (10%/kpc → +0.064 hot, +0.015 cold km/s/Myr)`, `Different mean radii (−3.1% to −8.8% in first pass)`, `Velocity errors (DR4 G_RVS = 14: 4.0 km/s median)`. | Why be so careful? Because a steady Galaxy can still produce fake disagreements. An unmodelled ten per cent per kiloparsec selection gradient hits hot stars over four times harder than cold ones. Gravity is also stronger closer to the Galactic centre, so populations at different mean radii disagree by several per cent. And uncorrected velocity errors grow steeply for faint stars—in Gaia DR3 and DR4 alike. |
| 2:15–2:45 | Three-row table animates in: `Null Test 1: Steady, no selection`, `Null Test 2: Steady, dust + Gaia selection in steps`, `Null Test 3: Disturbed, dust + Gaia selection`. End card links to Episode 6. | Random splits of the same stars only measure scatter; they cannot catch a bias that grows with velocity dispersion. So we use three simulation null tests. Test one measures method bias. Test two adds dust, selection, radial offsets, and errors one by one to set the false-alarm bar. Test three checks detection power. Next time: what our one-dimensional toy models already show. |

## On-screen text and callouts

* `Core: Stages 0, 1, 2, 3 (Jeans), 5 · Follow-ups: Flows, Stage 4`
* `Development slice: l = 60°–120° (300° untouched until locked)`
* `Stage 0 status (28 Dec 2026): novelty met for core items 1 and 3`
* `Selection gradient: 10%/kpc → 0.064 (hot) vs. 0.015 (cold) km/s/Myr`
* `First-pass radial offset: −3.1% to −8.8% false difference`

## Credits and links

* Further reading: [Stages and decisions](../study/stages.md), [Models and measures](../study/comparisons.md), [False signals and null tests](../study/false-signals.md), [The sample of real stars](../methods/sample.md).
* Previous episode: [Episode 4: How steady-state estimates break](04-theory.md).
* Next episode: [Episode 6: What the 1D toy models show](06-toy-models.md).
