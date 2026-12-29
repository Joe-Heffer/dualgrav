# Video series plan

This section plans an eight-part series of short explainer videos for the `dualgrav` project, with one script per key page of the documentation site. Each episode runs for about two to three minutes.

The scripts are drafts for review. They reflect the state of the project on 29 December 2026 (question version 3.2). No held-out simulation run or full-sky Gaia measurement has been made yet.

## Purpose and audience

* **Purpose:** give a clear, honest summary of what the project asks, why it matters, how it is designed, what early checks show, and what remains unknown.
* **Audience:** scientifically curious viewers and physicists outside Galactic dynamics. No background in stellar astronomy is assumed.
* **Length:** 2 to 3 minutes per episode, about 265 to 385 spoken words at a calm pace of 120 to 140 words per minute.

## Tone and editorial rules

* Use plain British English and short sentences.
* Define technical terms briefly the first time they appear.
* State what each result does **not** show. Do not describe toy models as Milky Way predictions, or the first pass as a gravity measurement.
* Avoid reading dense equations aloud. Show simple labels or diagrams on screen and speak the physical meaning.
* Distinguish clearly between completed checks, exploratory findings, and planned work.
* Keep each episode tied to a specific page and commit date so scripts can be revised when Stage 1 held-out runs or Gaia DR3 and DR4 results arrive.

## Episode guide

| # | Title | Source page | Target duration | Core question | Key visuals |
|---|---|---|---|---|---|
| 1 | [Can two groups of stars catch a wrong gravity measurement?](01-overview.md) | [Home](../index.md) | 2 min 15 s | What is this project trying to test? | Disc cross-section diagram, `explain_toy.png` |
| 2 | [Why the Milky Way’s gravity matters for dark matter](02-why-it-matters.md) | [Why it matters](../project/why-it-matters.md) | 2 min 15 s | Why care about vertical gravity near the Sun? | Cosmic pie chart, galaxy halo diagram |
| 3 | [Bending, breathing, and shared errors](03-the-question.md) | [The question](../project/question.md) | 2 min 45 s | What is the exact research question and output? | `explain_populations.png`, bending vs. breathing diagram |
| 4 | [How steady-state estimates break](04-theory.md) | [Theory](../project/theory.md) | 3 min 00 s | Why do estimators disagree, and what does a second population add? | Phase-space sketch, estimator comparison cards, `explain_selection.png` |
| 5 | [Stages, locked rules, and null tests](05-study-design.md) | [Stages](../study/stages.md), [False signals](../study/false-signals.md) | 2 min 45 s | How do we stop fooling ourselves? | Stage 0–5 pipeline, `explain_slice.png`, Null Tests 1–3 table |
| 6 | [What the 1D toy models show](06-toy-models.md) | [Toy model results](../results/toy-models.md) | 2 min 45 s | When does comparing populations catch or miss an error? | `explain_toy.png`, `self_gravity_errors.png`, `toy_reference.png` |
| 7 | [First pass on real Gaia stars](07-real-stars.md) | [First pass: real stars](../results/first-pass.md) | 2 min 45 s | What happened when we ran the pipeline on real stars? | `first_pass_abundance.png`, `explain_first_pass.png`, `first_pass_heights.png` |
| 8 | [What we still don’t know, and what comes next](08-limitations.md) | [Limitations](../results/limitations.md) | 2 min 30 s | What limits our conclusions today? | Summary checklist graphic, timeline to Gaia DR3 and DR4 |

Total runtime across all eight episodes is roughly 21 minutes.

## Production notes

### Reusing existing assets

Many visuals already exist on the documentation site and are drawn from the repository’s own scripts:

* **Generated figures** (drawn during the site build under `figures/`): `explain_toy.png`, `explain_populations.png`, `explain_slice.png`, `explain_selection.png`, `explain_first_pass.png`, `self_gravity_errors.png`, and `toy_reference.png`.
* **Animations:** the site already has interactive players on the [home page](../index.md) (phase spiral) and the [question page](../project/question.md) (bending and breathing kicks). Screen-capture or export the same underlying frames at 1920×1080 and 30 fps.
* **Real-star figures** (committed under `images/`): `first_pass_abundance.png`, `first_pass_heights.png`, and `count_audit.png`.

### Visual style

* Use a clean, high-contrast background matching either the light or dark docsite theme.
* Keep one consistent colour for each population across the whole series: cold (low-α) stars in one colour and hot (high-α) stars in a second colour.
* Show a small persistent corner tag whenever a figure is simulated (`SIMULATED — 1D TOY MODEL`) or provisional (`DRAFT — NOT A GRAVITY MEASUREMENT`).
* Add units directly to plots: height in pc, time in Myr, velocity in km/s, acceleration in km/s/Myr.

### Captions, transcripts, and credits

* Burn in or supply `.srt` subtitles for every episode, matching the narration table word for word.
* Spell out spoken units on screen (for example, `km/s/Myr`, `pc`, `[α/M]`) so viewers can pause and read them clearly.
* Credit the paper citations mentioned on screen using the links on each source page.
* Record the git commit hash and date in each video description, matching the project’s provenance habit.

### Format and publishing

* **Primary format:** 16:9 horizontal (1920×1080) for embedding on the documentation site and YouTube.
* **Optional cutdowns:** Episodes 1, 6, and 7 are the strongest candidates for 60-second vertical clips once the main scripts are recorded.
* **Suggested release order:** record Episode 1 first as a pilot to lock pacing, visual style, and audio quality before producing Episodes 2 to 8.
* **Re-recording triggers:** revise scripts 6, 7, and 8 after Stage 1 held-out runs finish, after the selection model and Null Test 2 are locked, and after the full-sky Gaia DR3 or DR4 analysis is complete.

### Checking before recording

* Confirm that every figure quoted in a script still matches its source page at recording time.
* Review any literature claims against the original papers (see [Use of AI](../code/ai-use.md)).
* Check pronunciation of names (`Oort`, `Antoja`, `Büdenbender`, `Sivertsson`, `Banik`, `Gaia`, `alpha`, `parsec`, `megayear`).
