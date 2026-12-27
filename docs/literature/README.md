# Literature

A short list of the papers that matter most here. The full reading list is under [Related work](../plan/related-work.md) in the plan.

!!! warning "Check before quoting"

    Many of the literature figures in the plan came from automated extraction. Check them against the papers before quoting them.

## Summaries

Each summary says what the paper did and found, why it matters here, and what to check before quoting it.

* [Oort (1932)](oort-1932.md)
* [Banik, Widrow and Dodelson (2017)](banik-widrow-dodelson-2017.md)
* [Sivertsson et al. (2018)](sivertsson-et-al-2018.md)
* [Widmark, de Salas and Monari (2021)](widmark-de-salas-monari-2021.md)

## Comparing populations

* [Oort (1932)](https://scixplorer.org/abs/1932BAN.....6..249O): measured the vertical force separately from groups of stars with different luminosities
* [Banik, Widrow and Dodelson (2017)](https://doi.org/10.1093/mnras/stw2603): proposed using disagreement between populations to reveal disequilibrium
* Bovy and Rix (2013), ApJ 779, 115: an earlier use of several populations to measure gravity
* [Zhang et al. (2013)](https://arxiv.org/abs/1209.0256): an earlier use of several populations, with one shared potential
* [Sivertsson et al. (2018)](https://arxiv.org/abs/1708.07836): results from α-young and α-old stars, with and without tilt
* [Schutz et al. (2018)](https://arxiv.org/abs/1711.03103): A, F and early G stars compared as a check for disequilibrium
* [Cheng et al. (2024)](https://arxiv.org/abs/2309.17405): different results from the thin and thick discs
* [Li and Widrow (2021)](https://arxiv.org/abs/2101.07080): stars split by the size of their radial motion

## Bias from disequilibrium

* [Haines et al. (2019)](https://arxiv.org/abs/1903.00607): bias on each side of the plane in a simulated disturbed disc
* [Sivertsson et al. (2022)](https://arxiv.org/abs/2201.01822): steady-state methods tested on a wobbling disc
* [An et al. (2021)](https://arxiv.org/abs/2106.05981): when a distribution fixes the potential
* [Kipper et al. (2021)](https://arxiv.org/abs/2106.07076): a fit of the local acceleration field that allows for change with time
* [Chequers et al. (2018)](https://arxiv.org/abs/1805.12449): bending waves in a 3D simulation with thin and thick discs
* [Widmark, de Salas and Monari (2021)](https://arxiv.org/abs/2011.02490): the same unexpected result in almost all of 120 samples near the Sun

## Breathing and the phase spiral

* [Ghosh et al. (2022)](https://arxiv.org/abs/2009.02343): breathing motions by age
* [Widmark et al. (2021)](https://arxiv.org/abs/2102.08955): inferring gravity from the shape of the spiral
* [Asano and Antoja (2026)](https://arxiv.org/abs/2510.11801): how self-gravity delays the winding

## Maps and direct measurements

* [Deep Potential on Gaia DR3](https://arxiv.org/abs/2507.03742): an acceleration map made with normalising flows
* [ClearPotential](https://arxiv.org/abs/2512.09989): a map made with red clump stars
* [Donlon, Widrow and Chakrabarti (2026)](https://arxiv.org/abs/2511.15865v2): mean density from pulsar accelerations. The published version is [doi:10.1103/3g5b-cq14](https://doi.org/10.1103/3g5b-cq14)

## Adding a summary

* Put one paper in one file in `docs/literature/`. Name it after the authors and year of publication, such as `bovy-rix-2013.md`. For four or more authors, use `firstauthor-et-al-2019.md`
* Keep the folder flat. A paper can bear on several topics, so this page does the grouping
* Use the headings in the existing summaries
* Write the summary in your own words, and keep the paper’s claims apart from this project’s reading of them
* Say which version of the paper was read
* Add it to the list above and to `nav` in `mkdocs.yml`

## Copies of papers

PDFs are other people’s work and must not be committed. Git ignores them. The plan says that the project holds copies of Banik et al. (2017) and Donlon, Widrow and Chakrabarti (2026).
