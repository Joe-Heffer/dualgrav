# Orbital Torus Imaging: evaluation of Horta et al. (2026)

26 December 2026. Evaluates [arXiv:2601.18876v1](https://arxiv.org/abs/2601.18876) and its relevance to the dual-species project. Script: `claude/abundance-contour-check.py`.

## Verdict

The paper measures the rotation curve, so it has little direct effect on the vertical analysis. The method behind it, Orbital Torus Imaging (OTI), matters more. It measures acceleration from abundance patterns, and vertical versions already exist. Version 2.3 of the project plan did not mention them.

OTI assumes a steady state. It is not a check on disequilibrium that all populations share. Its main use here would be to test for selection effects.

## What the paper does

* Uses 88,917 low-α red giants from APOGEE DR17 and Gaia DR3
* Groups stars into 32 overlapping bins of angular momentum
* Finds the radius in each bin where mean [Mg/Fe] is at its minimum, and treats it as the radius of a circular orbit
* Divides angular momentum by that radius to get the circular velocity
* Reports 235.3 (+2.8, −3.7) km/s at the Sun, with A = 16.5 ± 0.1 and B = −11.9 (+0.1, −0.3) km/s/kpc

## Strengths

* It needs no asymmetric drift correction and no model of the density profile
* Spatial selection cancels if it does not depend on abundance
* It recovers the known curve in a smooth mock and, overall, in a live simulation with a bar and spiral arms

## Weaknesses

* **It assumes phase mixing, and the data show departures from it.** The fitted mean radial velocity reaches about 11 km/s at 9.5 kpc and −15 km/s at 12 kpc. The authors say their model cannot explain this
* **The errors are statistical only.** They come from 100 bootstrap samples per bin. Adjacent bins share stars, and I found no discussion of the resulting correlation
* **The local slope is steep.** A and B imply −(A + B) = −4.6 km/s/kpc. Eilers et al. (2019) gave about −1.7 (figure not rechecked). The curve has jumps, so its local derivative is fragile
* **The simulation test is not quantified** in the text I could read, and no satellite disturbance is mentioned

The central values are consistent with each other: A − B, v/R and κ agree to rounding.

## Vertical versions of the method

* **[Horta et al. (2024)](https://arxiv.org/abs/2312.07664).** Local dark matter density of 0.011 ± 0.002 M⊙/pc³ from [Mg/Fe]. Profiles were computed for six abundance ratios, with no numerical comparison between them. The authors saw a spiral in the residuals at 10 to 11 kpc and ignored it as small. Lawrence Widrow is a co-author
* **Price-Whelan et al. (2025), ApJ.** The general vertical model. Widrow is a co-author here too. Abstract only checked
* **[Oeur et al. (2025)](https://arxiv.org/abs/2505.05590).** Test on one FIRE-2 galaxy, m12i, at one time. Acceleration was within 1σ in 12 of 16 volumes and within 3σ in 15. The median difference was about 14 to 15%. The galaxy had no current satellite interaction, so this is a weak test of the disturbed case

## Toy model test

Mixed cold (12 km/s) and hot (25 km/s) stars, with abundance tied to population. Same potential and 5 km/s kicks as before.

RMS error at 400 pc, in km/s/Myr. The true acceleration is 1.54.

| Kick | Time (Myr) | Cold counts | Hot counts | Abundance |
|---|---|---|---|---|
| Uniform | 0 to 100 | 0.24 | 0.18 | 0.25 |
| Uniform | 100 to 300 | 0.18 | 0.07 | 0.20 |
| Uniform | 300 to 600 | 0.08 | 0.02 | 0.10 |
| Breathing | 0 to 100 | 0.26 | 0.15 | 0.28 |
| Breathing | 100 to 300 | 0.14 | 0.03 | 0.17 |
| Breathing | 300 to 600 | 0.06 | 0.01 | 0.07 |

With no kick, all errors are zero.

* **Abundance does no better.** Its error is slightly larger than the cold population’s in every row
* **All tracers have the same error at each point in (z, v).** The median gap was below 0.001, against typical errors of 0.2 to 0.5

### Why the pointwise errors match

In a steady state, a = −v (∂f/∂z)/(∂f/∂v). Suppose each population starts as a function of the same energy, f = F(E). The disturbance moves all stars in the same way, so f remains a function of the same distorted quantity. The derivative of F then cancels. The same is true of any mean abundance, and holds with self-gravity, because all stars feel the same field.

### What follows for the dual-species idea

In this 1D case, the population difference comes only from which velocities each population weights. Two consequences follow:

* **One population could supply the same test.** In a steady state, the pointwise estimate must not depend on velocity at fixed height. Any dependence is a sign of disequilibrium, selection or method error
* **A second population adds coverage and precision.** It adds no new contour shape

This breaks down if the populations do not start as functions of the same energy. Coupling between radial and vertical motion, different birth radii and stars born after the disturbance would all do this. Whether those effects are large enough to help is a question for the 3D simulations.

The abundance fit here is a local least-squares fit weighted by star counts. OTI fits a smooth symmetric model to a whole region, so its error could differ.

## Plan changes

These were made in version 2.4 of the project plan.

1. Add OTI to “What is already known”, and to the novelty check in Stage 0
2. Add a single-population velocity test to Stage 1, as a baseline that the dual-species test must beat
3. Add an abundance-based estimate as a selection check. Spatial selection biases star counts and cancels in mean abundance. Disagreement can also come from weighting, so the comparison needs calibrating on simulations
4. In Stage 1, test whether populations in 3D have different contour shapes, and not only different weights
5. Treat the slope of the rotation curve as a nuisance parameter in any density estimate

On item 5, the rotation curve term (B² − A²)/(2πG) is −0.0048 M⊙/pc³ for this paper’s constants, and −0.0018 for a slope of −1.7 km/s/kpc. The gap of 0.003 is about a third of the local dark matter density. This affects density from the Poisson equation. It does not affect vertical acceleration directly.

## What was checked

* **Horta et al. (2026):** automated extraction from the web version, except the last 1% of the page. Figures not inspected
* **Horta et al. (2024) and Oeur et al. (2025):** automated extraction. Check figures against the PDFs before quoting them
* **Calculated here:** toy model results, the slope and the rotation curve term
