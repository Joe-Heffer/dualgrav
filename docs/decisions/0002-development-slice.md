# 0002: Development slice

**Status:** open

## Context

The development slice is a small part of the Gaia data used to build and debug the analysis. It is left out of the final result, so that early looks cannot tune the answer. It must be defined before any data are downloaded.

## Choices to make

* **Sky region:** which directions to include, and whether to cover both sides of the Galactic plane
* **Distance:** the range from the Sun, and which distance estimate to use
* **Height:** the range above and below the plane. The toy model uses 400 and 800 pc
* **Star type:** how to select red clump stars, which have similar true brightness, and how much contamination to accept
* **Brightness and quality:** magnitude limits, and cuts on parallax, velocity and abundance quality
* **Chemistry:** which abundances to use and where they come from
* **Split:** where to divide the populations, and whether to leave a gap between them
* **Young stars:** whether to leave out stars younger than about 1.3 Gyr, and how to identify them
* **Sample size:** the smallest number of stars needed in each population
* **Separation:** how to keep the slice out of the final result. DR4 contains many of the same stars as DR3, so the rule must cover both

## Decision

Not made.
