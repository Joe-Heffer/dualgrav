# The sample of real stars

The first pass uses red clump stars from Gaia DR3, split into two populations by chemistry. Red clump stars are giants with a narrow range of true brightness.

!!! warning "The stars are selected, but no gravity has been estimated"

    The dividing line was fixed before any velocity was fetched. The counts below are not corrected for stars missed by the catalogues, or for dust.

## Sources

| Source | Supplies |
|---|---|
| Gaia DR3 | Positions, parallaxes, brightness and quality measures |
| Yu and Chen ([arXiv:2608.28522](https://arxiv.org/abs/2608.28522)) | Red clump stars, in a larger set (Tier 2) and a purer set (Tier 1) |
| AspGap ([arXiv:2309.14294](https://arxiv.org/abs/2309.14294)) | [α/M] and [M/H] |

## The development slice

![The development slice seen from above, covering Galactic longitude 60° to 120°, and from the side, showing the sampled heights on each side of the plane](figures/explain_slice.png)

*The area sampled. No stars are plotted.*

The analysis is built on Galactic longitude 60° to 120° only. The rest of the sky is kept for the final result, so that early looks cannot tune the answer. The [development slice specification](specs/development-slice.md) gives the limits and the reasons.

## From all stars to two populations

![A chain of cuts from all Gaia stars to two populations, beside the fixed dividing line in chemistry and a bar chart showing about 81% low-α, 10% high-α and 10% in the gap](figures/explain_selection.png)

*The counts are copied from the [first-pass sample specification](specs/first-pass-sample.md).*

Stars in the Milky Way fall into a high-α group and a low-α group. A star’s chemistry stays nearly fixed over its life, so it does not depend on how the star is moving now. Splitting by velocity or orbit would build in a difference between the groups.

* The line is [α/M] = 0.099 − 0.182 [M/H] for [M/H] from −0.55 to +0.05, and level outside that range.
* It was fitted to the minimum between the two groups, in bins of [M/H].
* Stars within a gap of 0.05 dex, centred on the line, are left out.
* Of 51,840 Tier 2 stars, 41,781 are low-α, 5,114 are high-α and 4,945 are in the gap.

High-α stars mostly have the larger velocity dispersion. The [plan](plan/data.md) quotes about 37 km/s for them and 19 km/s for low-α stars. The dispersions of this sample have not been measured.

## There are too few high-α stars

The minimums are for each 400 pc height window on each side of the plane.

| Height (pc) | High-α (minimum 10,000) | Low-α (minimum 2,000) |
|---|---|---|
| −800 | 855 | 2,297 |
| −400 | 1,274 | 15,188 |
| +400 | 1,283 | 20,059 |
| +800 | 1,051 | 3,483 |

High-α stars fall short by a factor of 8 to 12. The cuts stay as they are. The expected random error in acceleration is 20 to 23% for high-α stars, against 1.5 to 3.6% for low-α stars. These figures leave out errors in the dispersion and all systematic errors.

## Weak points

* The two groups merge above about [M/H] = −0.2, where the line rests on one bin.
* The smoothing used in the fit moves the line by up to 0.019 dex at [M/H] = 0.
* AspGap will put some stars in the wrong group. How many has [still to be measured](https://github.com/Joe-Heffer/dualgrav/issues/18).

The [limitations page](limitations.md) covers the wider problems. [Getting started](getting-started.md#sample-of-real-stars) has the commands that fetch and select the stars.
