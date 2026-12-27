# 0002: Development slice

**Status:** accepted, 27 December 2026

## Context

The development slice is a small part of the Gaia data used to build and debug the analysis. It is left out of the final result, so that early looks cannot tune the answer. It must be defined before any data are downloaded.

## Decision

The slice is every star with Galactic longitude l from 60° to 120°, at any latitude or distance. The first-pass sample is the part of the slice that passes the cuts below.

| Choice | Decision |
|---|---|
| Sky region | l = 60° to 120°, on both sides of the plane |
| Distance | 0.5 to 2 kpc from the Sun, measured along the plane. Use parallax corrected for the Gaia zero point |
| Height | 200 to 1,200 pc from the plane on each side, taking the Sun to be 20.8 pc above it |
| Star type | Primary red clump stars from Tier 2 of Yu and Chen ([arXiv:2608.28522](https://arxiv.org/abs/2608.28522)). Repeat with Tier 1 as a check |
| Brightness and quality | G_RVS below 13, parallax error below 10%, RUWE below 1.4, and a valid Gaia DR3 radial velocity |
| Chemistry | [α/M] and [M/H] from AspGap ([arXiv:2309.14294](https://arxiv.org/abs/2309.14294)). Use stars shared with APOGEE to measure how many fall in the wrong population |
| Split | High and low [α/M], with a gap of 0.05 dex in [α/M] centred on the dividing line |
| Young stars | No separate age cut |
| Sample size | At least 10,000 high-α and 2,000 low-α stars in each height window, on each side of the plane |
| Separation | Leave the whole wedge out of the final result, in both DR3 and DR4 |

The height windows are 200 pc either side of 400 and 800 pc.

**Dividing line.** Place it along the minimum between the two groups in [α/M] against [M/H], using the slice. Fix and record it before looking at any velocities or accelerations.

**If there are too few stars,** report the larger errors. Do not move the cuts.

## Reasons

* **A wedge, not random stars.** All nearby stars share one gravitational field and one disturbance. A random sample would give a noisier version of the final answer, so early looks could still tune it
* **This direction.** Distance from the Galactic centre changes little along it, and APOGEE covers the northern sky better
* **Longitude alone.** A star’s longitude hardly changes between data releases, but its distance can. The rule therefore needs no matching of stars between DR3 and DR4
* **Limits measured along the plane.** The area sampled is then the same at every height
* **Tier 2.** It is 86% complete and 84% pure on the authors’ test sample, against 29% and 97% for Tier 1. Stars missed unevenly with height create a false acceleration, and Tier 1 has more room for this. Parallax distances do not depend on star type, so impurity does less harm
* **No age cut.** Primary red clump stars should mostly be older than 1 to 2 Gyr. This is general knowledge, and has not been checked against a paper
* **Star numbers.** For a density slope measured in a 400 pc window, the fractional error in acceleration is about √3 σ² / (w |a| √N), with w = 200 pc. In the toy potential, with dispersions of 19 and 37 km/s, the minimums give 4 to 5% for low-α stars and 7 to 8% for high-α stars. This leaves out errors in the dispersion and all systematic errors

## Consequences

* Only the slice may be used until the analysis choices are fixed. After that, the final result uses the other 300° of longitude
* The final result loses about a sixth of the longitude range
* The slice reduces early tuning and does not rule it out. Neighbouring regions share some of the same disturbance, and maps of the whole region are already published
* The slice may differ from the rest of the sky in dust and star counts
* The first pass cannot detect the differences of 3 to 5% that the plan expects at 100 to 300 Myr for a chemical split
* The number of stars that pass the cuts is not yet known

## Checks to make

* Whether the share of missing or wrong stars in Tier 2 varies with height
* Whether younger giants enter the sample as impurities
* How many stars AspGap puts in the wrong population
