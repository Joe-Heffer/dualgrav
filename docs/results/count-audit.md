# Count audit

This audit looks for the reason that high-α counts at +400 pc do not fall with height in the [first pass](first-pass.md). It covers the [first-pass sample](../methods/sample.md) and nothing outside the [development slice](../methods/sample.md#the-development-slice).

!!! warning "Exploratory"

    All of this was done after the first-pass result had been seen. It changes no cut, no dividing line and no first-pass estimate. The reweighted estimates below show the size of an effect. They are not corrected results.

!!! note "Made before a correction to the coordinates"

    These numbers leave out the 0.15° [tilt of the plane](first-pass.md#tilt-of-the-plane). With it, no reweighted estimate for the whole slice changes by more than 0.21 standard errors, and no mid-plane offset by more than 2 pc. The findings are the same.

## Findings

* **Dust is the likely main cause of the flat counts in Tier 2.** Few high-α stars are found behind dust, and the dust north of the plane is thickest near the bottom of the +400 pc window
* **This does not explain Tier 1.** The estimate there keeps the wrong sign in every test
* **A second loss is in the south.** Up to 30% of stars there have no Gaia XP spectrum, and the share grows with height. Neither catalogue can contain them
* **A mid-plane offset does not explain the north and south counts**

![Left: the share of stars with an XP spectrum falls from 100% near the plane to 70% at −1,150 pc, and stays at 100% in the north. Right: the high-α share falls from about 5% to 1% as dust increases](../images/count_audit.png)

*[Parameters and commit](../images/count_audit.json).*

## Where stars are lost

The audit starts from a parent sample: Gaia giants in the same volume, with the colour and brightness of the red clump and no quality cut. Their limits are −2.15 to −1.42 in G − 1.9 (BP − RP) at 10 pc, which changes little with dust. They hold about 95% of Tier 1. The parent sample also contains giants that are not red clump stars, so the last row below is not a completeness.

| Step | Kept, north | Kept, south | Change with height |
|---|---|---|---|
| Parallax error below 10% | Over 99% | Over 99% | None seen |
| RUWE below 1.4 | 92 to 96% | 84 to 94% | Lowest at −300 to −400 pc |
| G_RVS below 13 | 98 to 99% | 98 to 100% | Small |
| Radial velocity present | All | All | None |
| **XP spectrum present** | **All** | **70 to 100%** | **Falls steadily away from the plane** |
| AspGap chemistry present | Over 99% | Over 99% | None seen |
| In Tier 2 | 68 to 75% | 70 to 74% | Small |

* The missing XP spectra are at latitudes south of −20° and longitudes 60° to 100°. In the worst cells, 65 to 75% of stars have none
* Tier 1 keeps a share of the parent stars with XP spectra that rises steeply with height. It is 16% in the north and 26% in the south at 250 pc, and 49% on both sides at 1,150 pc. This may be a loss or a change in the mix of stars. The audit does not separate them

## Dust and the high-α share

Dust is the median A_Ks of the low-α stars in cells of 5° by 2° and 100 pc of height. A star’s own A_Ks is not used, because it may depend on chemistry. The table gives the high-α share of Tier 2 stars, with one standard error. Classes with fewer than 100 stars are left out.

| A_Ks (mag) | North, 200 to 300 pc | North, 300 to 400 pc | North, 400 to 500 pc | South, 200 to 300 pc |
|---|---|---|---|---|
| 0 to 0.02 | 4.9 ± 0.6% | 7.3 ± 0.7% | 11.2 ± 0.8% | 3.7 ± 0.9% |
| 0.02 to 0.04 | 5.2 ± 0.6% | 9.7 ± 0.9% | 9.3 ± 1.4% | 6.4 ± 0.6% |
| 0.04 to 0.08 | 4.6 ± 0.5% | 6.7 ± 0.9% | 4.8 ± 1.1% | 4.3 ± 0.3% |
| 0.08 to 0.15 | 1.6 ± 0.3% | 1.4 ± 0.3% | 1.8 ± 0.6% | 1.7 ± 0.5% |
| Over 0.15 | 0.9 ± 0.2% | 1.2 ± 0.4% | 0.3 ± 0.3% | |

The heaviest dust is in the north at longitude 90° to 120°. There, the high-α share is 5 to 7% of all stars, against 8 to 9% in the south. The median error in [α/M] is also larger, at 0.019 to 0.021 dex against 0.016 to 0.017.

**Both catalogues play a part.** This compares longitude 100° to 120°, 200 to 500 pc from the plane, on each side.

| | North, dusty | South |
|---|---|---|
| High-α share of parent stars with chemistry | 3.6% | 5.9% |
| High-α parent stars that are in Tier 2 | 45% | 64% |
| Low-α parent stars that are in Tier 2 | 81% | 71% |

So AspGap labels fewer stars high-α behind dust, and the red clump catalogue then keeps fewer of those. Why each does so was not tested.

## Effect on the estimates

Stars are reweighted, and the estimate is repeated. The table gives the high-α pull towards the plane in Tier 2, in km/s/Myr, with `jeans_central`.

| Weights | −800 pc | −400 pc | +400 pc | +800 pc |
|---|---|---|---|---|
| None, as in the first pass | 2.99 ± 0.76 | 1.14 ± 0.60 | −0.46 ± 0.62 | 1.45 ± 0.74 |
| Losses before chemistry | 2.54 ± 0.74 | 0.77 ± 0.60 | −0.30 ± 0.61 | 1.50 ± 0.74 |
| Dust, clean below 0.04 | 3.01 ± 0.76 | 1.83 ± 0.62 | 1.38 ± 0.63 | 2.02 ± 0.76 |
| Dust, clean below 0.08 | 2.99 ± 0.76 | 1.40 ± 0.62 | 1.34 ± 0.62 | 1.60 ± 0.74 |
| Dust, clean below 0.04, same longitudes | 2.96 ± 0.76 | 1.65 ± 0.61 | 0.82 ± 0.61 | 1.64 ± 0.73 |
| Dust, clean below 0.08, same longitudes | 2.99 ± 0.76 | 1.45 ± 0.62 | 0.64 ± 0.59 | 1.51 ± 0.74 |

* **Losses** weight each star by the inverse of the share of parent stars that pass every step up to the XP spectrum, in cells of 10° by 100 pc. This takes the loss to be the same for both populations. It lowers the low-α pull from 1.68 to 1.49 at −800 pc and from 1.39 to 1.29 at −400 pc. North of the plane it changes little
* **Dust** gives dusty cells the high-α share of clean cells at the same distance from the plane, on both sides together. The last two rows also match longitude in groups of 20°
* The dust weights move the +400 pc estimate by 1.1 to 1.8. The low-α value there is 1.46, so the gap falls from 1.9 to between 0.1 and 0.8, with an error of about 0.6
* **The assumption matters.** The share of high-α stars may differ between the two sides, or with distance from the Galactic centre
* **In Tier 1 the +400 pc pull stays negative,** at −1.48 without weights and −0.60 to −1.27 with the dust weights

## North and south

A mid-plane offset would shift both populations by the same distance. Counts in 50 pc steps on both sides were fitted with one density, symmetric about a mid-plane that was free to move. ln(density) was a quadratic in distance from it. The deviance should be close to the number of bins less the number of parameters, about 36.

| Stars | North/south ratio | Best offset (pc) | Deviance, no offset | Deviance, best offset |
|---|---|---|---|---|
| Low-α, Tier 2 | 1.35 | 32 | 1,188 | 260 |
| High-α, Tier 2 | 1.14 | 102 | 94 | 37 |
| Low-α, Tier 1 | 0.98 | 0 | 197 | 197 |
| High-α, Tier 1 | 1.22 | 142 | 108 | 35 |
| Parent sample | 1.08 | 10 | 420 | 309 |

* **The offsets disagree** between populations and between tiers, so one offset cannot be the cause. Linear and cubic forms give offsets within 25 pc of these
* **An offset leaves a poor fit** for low-α stars and for the parent sample. The parent ratio is 1.23 at 200 to 300 pc, 0.90 at 400 to 500 pc and about 1.15 at 600 to 900 pc. An offset cannot make a ratio that rises and falls. Structure in the disc could, and so could dust
* **Selection makes much of the low-α excess.** The ratio is 1.08 in the parent sample. Weighting for the losses before chemistry takes the low-α ratio from 1.35 to 1.21, and the high-α ratio from 1.14 to 0.94

## Mean vertical velocity

Tier 2, in km/s, with one standard error. Positive is north, and the Sun’s 7.25 km/s has been added.

| Height (pc) | Low-α | High-α |
|---|---|---|
| −1,200 to −1,000 | 3.4 ± 1.6 | −0.3 ± 2.6 |
| −1,000 to −800 | 0.7 ± 1.0 | −1.2 ± 2.1 |
| −800 to −600 | −0.5 ± 0.6 | −4.0 ± 1.7 |
| −600 to −400 | 0.2 ± 0.3 | −1.2 ± 1.5 |
| −400 to −200 | 0.2 ± 0.2 | −2.2 ± 1.5 |
| +200 to +400 | −1.0 ± 0.1 | −2.5 ± 1.5 |
| +400 to +600 | −2.3 ± 0.3 | −2.7 ± 1.5 |
| +600 to +800 | −1.0 ± 0.4 | −0.2 ± 1.6 |
| +800 to +1,000 | −0.6 ± 0.7 | −1.3 ± 1.7 |
| +1,000 to +1,200 | −1.3 ± 1.3 | −1.8 ± 2.0 |

* Low-α stars move towards the plane by 1.0 to 2.3 km/s at +200 to +600 pc, and hardly move at −200 to −600 pc. At +400 to +600 pc the mean is about −3 for longitude 60° to 100° and −1 for 100° to 120°
* High-α stars show no change with height, but their errors are too large to rule out the low-α pattern
* This may be motion in the disc. Errors in distance could also contribute, and were not tested

## Causes that cannot be separated

* Whether dust hides high-α stars through wrong [α/M], wrong star type, or both. The share falls at each of the two steps
* A real change in the high-α share with longitude. The south has a smaller fall over the same longitudes, so this can only be part of the cause
* Chance, for the gap that is left after the dust weights
* What makes Tier 1 disagree, including its changing share of the parent sample
* Disc structure and dust, as causes of the remaining north and south pattern

An independent test needs a dust map that does not come from the red clump catalogue, or stars shared with APOGEE in dusty and clear directions. The second [was tried](errors-and-selection.md#stars-in-the-wrong-population), and there are too few such stars in dusty directions.

## What had been seen

The first-pass result was known. The dust classes and the two limits for clean cells were chosen after a first look had shown the high-α share falling near A_Ks = 0.08. The longitude groups were added after the first dust weights had been seen, to test their main assumption. Every variant that was run is in the table or in the output.

The mid-plane fits now use a SciPy solver, and no longer our own. This was changed after all of these results had been seen. On 13,635 fits to random counts in the same bins, the deviance changed by less than 10⁻¹¹ and no fitted mid-plane changed. The tables here were made with the old code and have not been remade.

## How to repeat it

[Getting started](../code/getting-started.md#sample-of-real-stars) has the commands. `scripts/audit_counts.py` writes these files to `results/`:

* `count_audit_map.csv`: counts, dust, [α/M] error and losses by longitude, latitude and height
* `count_audit_steps.csv`: stars left at each step
* `count_audit_dust.csv`: high-α share by dust and height
* `count_audit_north_south.csv` and `count_audit_offset.csv`: ratios and mid-plane fits
* `count_audit_velocity.csv`: mean velocities, also by longitude
* `count_audit_windows.csv`: reweighted estimates. These are accelerations, so a pull towards the plane is negative in the north
