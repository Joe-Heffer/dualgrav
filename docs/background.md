# The problem

## Weighing the disc with stars

Stars near the Sun move up and down through the Galactic plane while they orbit the Galaxy. Gravity pulls them back each time. The faster they move and the more tightly they are packed around the plane, the stronger the pull must be. [Oort (1932)](https://scixplorer.org/abs/1932BAN.....6..249O) used this to measure the pull near the Sun, and the [summary of the paper](literature/oort-1932.md) explains how.

The strength of the pull at different heights shows how much matter is present. Taking away the stars and gas leaves an estimate of the local dark matter. [Read (2014)](https://arxiv.org/abs/1404.1938) and [de Salas and Widmark (2021)](https://arxiv.org/abs/2012.11477) review these measurements.

## The steady-state assumption

A survey such as Gaia ([Gaia Collaboration (2023)](https://arxiv.org/abs/2208.00211)) gives one snapshot. It shows where stars are and how fast they move, but not how the pattern is changing. Most methods fill the gap by assuming that the pattern is steady ([de Salas and Widmark (2021)](https://arxiv.org/abs/2012.11477)).

The Milky Way’s disc is not steady. Its stars form a spiral when plotted by height and vertical velocity, which is a sign that something disturbed them ([Antoja et al. (2018)](https://arxiv.org/abs/1804.10196)). This is called disequilibrium. A steady-state method reads the leftover motion as gravity, so its answer is wrong by an unknown amount.

Simulations give different answers about the size of the error:

* [Haines et al. (2019)](https://arxiv.org/abs/1903.00607) found that a steady-state method overestimates the surface density in underdense parts of a disturbed disc
* [Sivertsson et al. (2022)](https://arxiv.org/abs/2201.01822) recovered the dark matter density of two simulated galaxies within their uncertainties, once they allowed for tilt and the rotation curve. They put the time-dependent terms at less than 10% of the dark matter density

Two simple kinds of disturbance matter here ([Widrow et al. (2014)](https://arxiv.org/abs/1404.4069)):

* **Bending:** the whole disc moves the same way
* **Breathing:** the two sides move in opposite directions, away from the plane and back

<div data-player="kicks" markdown>
![Velocity and height distributions of the cold and hot toy populations](figures/explain_populations.png)
</div>

*Simulated cold stars (12 km/s) in the fixed potential, after a 5 km/s kick. A uniform kick is a bending disturbance, and moves the disc from side to side. A breathing kick makes it thicker and thinner. [Parameters and commit](figures/animation.json).*

## Comparing two populations

A population is a group of stars with something in common, such as age or chemistry. A cold population has small random velocities and stays near the plane. A hot population has larger ones and reaches greater heights.

All stars at one place feel the same acceleration. [Banik, Widrow and Dodelson (2017)](https://doi.org/10.1093/mnras/stw2603) proposed using this to reveal disequilibrium.

The difference between two populations’ estimates contains no gravity. It can only come from:

* disequilibrium
* selection effects, where a survey misses some stars more than others
* the method itself

This is similar to comparing two atomic species in the same field to separate gravity from other effects.

Published comparisons show that the cause can be hard to identify. [Büdenbender et al. (2015)](https://arxiv.org/abs/1407.4808) found that groups of stars agreed only when tilt, the coupling between radial and vertical motion, was included. [Sivertsson et al. (2018)](https://arxiv.org/abs/1708.07836) used the same data with tilt included and found inconsistent results. They list tilt, the data, the rotation curve and disequilibrium as possible causes.

## What the comparison can miss

An error that both populations share cancels in the difference. Agreement is therefore not proof that the answer is right. In one simulated case from Banik et al., three populations agreed with each other far better than with the truth. The [summary of the paper](literature/banik-widrow-dodelson-2017.md) has the details.

The project asks two things:

1. How much of the disagreement is caused by disequilibrium?
2. How much of the true error does the disagreement miss?

The follow-on question is how much the missed error affects measurements of local dark matter. The project cannot settle whether dark matter exists.

The [theory page](theory.md) puts this into equations. The [plan](plan/prior-work.md) sets out earlier work and what this project would add.
