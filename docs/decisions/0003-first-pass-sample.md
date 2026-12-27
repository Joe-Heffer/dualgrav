# 0003: First-pass sample

**Status:** accepted, 27 December 2026

## Context

[Decision 0002](0002-development-slice.md) sets the cuts. This record covers how the sample is fetched, and how the line between the two populations is placed.

## Fetching the data

* **Red clump stars:** Tier 1 and Tier 2 of Yu and Chen, from [NADC resource 101871](https://nadc.china-vo.org/res/r101871/)
* **Chemistry:** version 4 of the AspGap catalogue of 37 million stars, from [Zenodo record 10469859](https://zenodo.org/records/10469859)
* **Everything else:** Gaia DR3, from the Gaia archive

**Exception to the slice rule.** The first two are all-sky files with no service found that filters them by longitude. The project owner agreed that they may be streamed. Only rows with longitude 60° to 120° are kept, and the rest are dropped in memory without being written or counted. For AspGap, all star identifiers are streamed, then the chemistry is read in blocks around the wanted rows. The Gaia query is filtered by the archive. A few single identifiers were also read while checking the order of the files.

**No velocities.** No radial velocity or proper motion is requested. The Gaia query only requires that a radial velocity exists. They can be fetched for the analysis step, after the line is fixed.

## Placing the dividing line

This method was committed before any chemistry was looked at. One condition was added afterwards, and is marked below.

* Use Tier 2 stars that pass every cut in decision 0002
* Split them into bins of 0.1 dex in [M/H], from −1.0 to +0.4
* In each bin with at least 500 stars, smooth the [α/M] counts with a Gaussian of 0.01 dex. Take the minimum between the pair of peaks with the deepest gap between them
* Skip bins in which the minimum is less than 10% below the lower peak
* **Added after the first fit:** ignore peaks lower than 5% of the highest peak
* Fit a straight line to the minima with equal weights. Outside the range of bins used, keep the line level
* Repeat with smoothing of 0.0075 and 0.015 dex to show how far the line moves. The result with 0.01 dex is used

**Why the condition was added.** The first fit treated a few stray stars as a population. In some bins it put the minimum near [α/M] = −0.1, below both groups. The peaks removed hold under 2% of the height of the main peak. Any limit from 2% to 10% gives the same line. No velocities or population counts had been seen.

## The line

[α/M] = 0.099 − 0.182 [M/H], for [M/H] from −0.55 to +0.05, and level outside that range.

| [M/H] bin centre | Stars | Minimum in [α/M] |
|---|---|---|
| −0.55 | 1,610 | 0.191 |
| −0.45 | 3,341 | 0.187 |
| −0.35 | 4,543 | 0.161 |
| −0.25 | 6,285 | 0.153 |
| +0.05 | 8,757 | 0.085 |

* **Sampling noise:** resampling the stars moves the line by 0.004 to 0.009 dex (one standard deviation, 100 repeats)
* **Smoothing:** with 0.0075 dex the fit is 0.095 − 0.174 [M/H]. With 0.015 dex only the four lowest bins have a clear minimum, and the fit is 0.118 − 0.140 [M/H]. At [M/H] = 0, the line moves by up to 0.019 dex, which is close to the half-width of the gap
* **Weak point:** the groups merge above about [M/H] = −0.2. The line there rests on one bin

## Star counts

| Step | Tier 2 | Tier 1 |
|---|---|---|
| Red clump stars in the slice | 1,016,249 | 91,565 |
| Also in the Gaia query | 143,718 | 45,830 |
| After the distance cut | 73,510 | 24,896 |
| After the height cut | 51,931 | 18,942 |
| With AspGap chemistry | 51,840 | 18,934 |
| High-α | 5,114 | 3,394 |
| Low-α | 41,781 | 12,506 |
| In the gap, not used | 4,945 | 3,034 |

The Gaia query already applies the brightness and RUWE cuts, requires a radial velocity, and applies loose limits in parallax and latitude. The final brightness, RUWE and parallax error cuts therefore remove no more stars.

Tier 2 stars in each height window, with the minimums from decision 0002:

| Height (pc) | High-α (minimum 10,000) | Low-α (minimum 2,000) |
|---|---|---|
| −800 | 855 | 2,297 |
| −400 | 1,274 | 15,188 |
| +400 | 1,283 | 20,059 |
| +800 | 1,051 | 3,483 |

**There are too few high-α stars** in every window, by a factor of 8 to 12. Low-α stars pass in every window. The cuts stay as they are.

With the formula in decision 0002, the expected random error in acceleration is 20 to 23% for high-α stars, instead of the planned 7 to 8%. It is 1.5 to 3.6% for low-α stars. These figures leave out errors in the dispersion and all systematic errors.

In Tier 1, high-α stars number 564 to 806 in each window. Low-α stars pass at ±400 pc (4,417 to 5,020) and fail at ±800 pc (1,118 to 1,516).

## What this does not show

* The counts are not corrected for stars missed by any of the catalogues, or for dust. The difference between north and south may come from either
* The share of stars in the wrong population has not been measured here. That is issue #18
