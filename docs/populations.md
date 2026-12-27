# The two populations

The project compares estimates of gravity from two groups of stars. The groups are not a 50/50 split of all stars. For real data they come from a small, cut-down sample, divided by chemistry. In the toy model they are made separately.

!!! warning "The stars are selected, but no gravity has been estimated"

    The dividing line was fixed before any velocity was fetched. The counts below are not corrected for stars missed by the catalogues, or for dust.

## Real stars

![A chain of cuts from all Gaia stars to two populations, beside the fixed dividing line in chemistry and a bar chart showing about 81% low-α, 10% high-α and 10% in the gap](figures/explain_selection.png)

The cuts are set by the [development slice decision](decisions/0002-development-slice.md). The fetch, the line and the counts are in the [first-pass sample decision](decisions/0003-first-pass-sample.md). The figure copies its counts from that record and reads no survey data. Red clump stars are a kind of giant with a narrow range of true brightness.

Alpha elements include magnesium, silicon and calcium. [α/M] measures their abundance relative to other metals, on a logarithmic scale in units called dex. Stars in the Milky Way fall into a high-α group and a low-α group. A star’s chemistry stays nearly fixed over its life, so it does not depend on how the star is moving now. Splitting by velocity or orbit would build in a difference between the groups.

* The line is [α/M] = 0.099 − 0.182 [M/H] for [M/H] from −0.55 to +0.05, and level outside that range.
* It was fitted to the minimum between the two groups, in bins of [M/H].
* Stars within a gap of 0.05 dex, centred on the line, are left out.
* Of 51,840 Tier 2 stars, 41,781 are low-α, 5,114 are high-α and 4,945 are in the gap.

### There are too few high-α stars

The minimums are for each 400 pc height window on each side of the plane.

| Height (pc) | High-α (minimum 10,000) | Low-α (minimum 2,000) |
|---|---|---|
| −800 | 855 | 2,297 |
| −400 | 1,274 | 15,188 |
| +400 | 1,283 | 20,059 |
| +800 | 1,051 | 3,483 |

High-α stars fall short by a factor of 8 to 12. The cuts stay as they are. The expected random error in acceleration is 20 to 23% for high-α stars, against 1.5 to 3.6% for low-α stars. These figures leave out errors in the dispersion and all systematic errors.

High-α stars mostly have the larger velocity dispersion. The [project plan](plan.md) quotes about 37 km/s for them and 19 km/s for low-α stars. The dispersions of this sample have not been measured.

## The toy model

![Velocity and height distributions of the cold and hot toy populations, showing that hot stars move faster and reach greater heights](figures/explain_populations.png)

The cold (12 km/s) and hot (25 km/s) populations are two separate sets of stars in the same potential. Nothing is split. `scripts/make_mock.py` draws 1,000,000 stars of each by default. Equal numbers are a convenience and say nothing about the proportions in the Galaxy.

These dispersions are reference values for simulations. They are not those of the high-α and low-α groups.

## What this does not show

* Chemistry does not remove selection effects. The same error in selection has a larger effect on the hotter population, and the first pass does not model selection.
* AspGap will put some stars in the wrong group. How many has [still to be measured](https://github.com/Joe-Heffer/dualgrav/issues/18).
* The two groups merge above about [M/H] = −0.2, where the line rests on one bin.
* The smoothing used in the fit changes the line by up to 0.019 dex at [M/H] = 0.
