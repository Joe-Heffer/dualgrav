# 0003: First-pass sample

**Status:** accepted, 27 December 2026

## Context

[Decision 0002](0002-development-slice.md) sets the cuts. This record covers how the sample is fetched, and how the line between the two populations is placed.

## Fetching the data

* **Red clump stars:** Tier 1 and Tier 2 of Yu and Chen, from [NADC resource 101871](https://nadc.china-vo.org/res/r101871/)
* **Chemistry:** version 4 of the AspGap catalogue of 37 million stars, from [Zenodo record 10469859](https://zenodo.org/records/10469859)
* **Everything else:** Gaia DR3, from the Gaia archive

**Exception to the slice rule.** The first two are all-sky files with no service found that filters them by longitude. The project owner agreed that they may be streamed. Only rows with longitude 60° to 120° are kept, and the rest are dropped in memory without being written or counted. For AspGap, all star identifiers are streamed, then the chemistry is read in blocks around the wanted rows. The Gaia query is filtered by the archive. A few single identifiers were also read while checking the order of the files.

**No velocities.** No radial velocity or proper motion is requested. The Gaia query only requires that a radial velocity exists. Velocities can be fetched for the analysis step now that the line is fixed.

## Placing the dividing line

This method was committed before any chemistry was fetched.

* Use Tier 2 stars that pass every cut in decision 0002
* Split them into bins of 0.1 dex in [M/H], from −1.0 to +0.4
* In each bin with at least 500 stars, smooth the [α/M] counts with a Gaussian of 0.01 dex. Take the minimum between the pair of peaks with the deepest gap between them
* Skip bins in which the minimum is less than 10% below the lower peak
* Fit a straight line to the minima with equal weights. Outside the range of bins used, keep the line level
* Repeat with smoothing of 0.0075 and 0.015 dex to show how far the line moves. The result with 0.01 dex is used
