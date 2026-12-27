# The two populations

The project compares estimates of gravity from two groups of stars. The groups are not a 50/50 split of all stars. For real data they come from a small, cut-down sample, divided by chemistry. In the toy model they are made separately.

!!! warning "The real-data selection has not been run"

    No survey data have been downloaded. The position of the dividing line and the number of stars in each group are unknown. The work is in [issue 10](https://github.com/Joe-Heffer/dualgrav/issues/10).

## Real stars

![A chain of cuts from all Gaia stars to a high-α and a low-α population, beside a sketch of the two regions in chemistry with a gap between them](figures/explain_selection.png)

The first-pass cuts are set by the [development slice decision](decisions/0002-development-slice.md). Red clump stars are a kind of giant with a narrow range of true brightness.

Alpha elements include magnesium, silicon and calcium. [α/M] measures their abundance relative to other metals, on a logarithmic scale in units called dex. Stars in the Milky Way fall into a high-α group and a low-α group. A star’s chemistry stays nearly fixed over its life, so it does not depend on how the star is moving now. Splitting by velocity or orbit would build in a difference between the groups.

* The dividing line follows the minimum between the two groups in [α/M] against [M/H].
* Stars within a gap of 0.05 dex, centred on the line, are left out. The two populations therefore do not add up to the whole sample.
* The line is fixed and recorded before anyone looks at velocities or accelerations.
* The group sizes are whatever the data give. The minimums are 10,000 high-α and 2,000 low-α stars in each height window (200 pc either side of 400 and 800 pc), on each side of the plane.
* If there are too few stars, the errors are reported as larger. The cuts do not move.

High-α stars mostly have the larger velocity dispersion. The [project plan](plan.md) quotes about 37 km/s for them and 19 km/s for low-α stars. The dispersions of this sample have not been measured.

## The toy model

![Velocity and height distributions of the cold and hot toy populations, showing that hot stars move faster and reach greater heights](figures/explain_populations.png)

The cold (12 km/s) and hot (25 km/s) populations are two separate sets of stars in the same potential. Nothing is split. `scripts/make_mock.py` draws 1,000,000 stars of each by default. Equal numbers are a convenience and say nothing about the proportions in the Galaxy.

These dispersions are reference values for simulations. They are not those of the high-α and low-α groups.

## What this does not show

* Chemistry does not remove selection effects. The same error in selection has a larger effect on the hotter population, and the first pass does not model selection.
* AspGap will put some stars in the wrong group. How many has [still to be measured](https://github.com/Joe-Heffer/dualgrav/issues/18).
* The sketch of the split shows the rule only. Its shape and scale are invented.
