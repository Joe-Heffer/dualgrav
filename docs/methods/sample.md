# The sample of real stars

The first pass uses red clump stars from Gaia DR3, split into two populations by chemistry. Red clump stars are giants with a narrow range of true brightness, which makes them good distance markers ([Yu and Chen (2026)](https://arxiv.org/abs/2608.28522)). This page fixes the choices and reports the counts.

!!! warning "The sample is not corrected for missing stars"

    The dividing line was fixed before any velocity was fetched. The counts below are not corrected for stars missed by the catalogues, or for dust.

![The development slice seen from above, covering Galactic longitude 60° to 120°, and from the side, showing the sampled heights on each side of the plane](../figures/explain_slice.png)

*The area sampled. No stars are plotted.*

## The development slice

The development slice is a small part of the Gaia data used to build and debug the analysis. It is left out of the final result, so that early looks cannot tune the answer. It was defined before any data were downloaded.

The slice is every star with Galactic longitude l from 60° to 120°, at any latitude or distance. It covers both sides of the plane.

### Rules for use

* Only the slice may be used until the analysis choices are fixed. After that, the final result uses the other 300° of longitude
* Leave the whole wedge out of the final result, in both DR3 and DR4
* Two catalogues cannot be filtered by longitude before transfer. The [exception for streaming them](#data-sources) is set out below

### Reasons

* **A wedge, not random stars.** All nearby stars share one gravitational field and one disturbance. A random sample would give a noisier version of the final answer, so early looks could still tune it
* **This direction.** Distance from the Galactic centre changes little along it, and APOGEE covers the northern sky better
* **Longitude alone.** A star’s longitude hardly changes between data releases, but its distance can. The rule therefore needs no matching of stars between DR3 and DR4

### Limits

* The final result loses about a sixth of the longitude range
* The slice reduces early tuning and does not rule it out. Neighbouring regions share some of the same disturbance, and maps of the whole region are already published
* The slice may differ from the rest of the sky in dust and star counts

## Cuts

These were set before any data were downloaded.

| Choice | Value |
|---|---|
| Sky region | The development slice, l = 60° to 120°, on both sides of the plane |
| Distance | 0.5 to 2 kpc from the Sun, measured along the plane. Use parallax corrected for the Gaia zero point |
| Height | 200 to 1,200 pc from the plane on each side, taking the Sun to be 20.8 pc above it. See [the plane](#the-plane) |
| Star type | Primary red clump stars from Tier 2 of Yu and Chen ([arXiv:2608.28522](https://arxiv.org/abs/2608.28522)). Repeat with Tier 1 as a check |
| Brightness and quality | G_RVS below 13, parallax error below 10%, RUWE below 1.4, and a valid Gaia DR3 radial velocity |
| Chemistry | [α/M] and [M/H] from AspGap ([arXiv:2309.14294](https://arxiv.org/abs/2309.14294)). Use stars shared with APOGEE to measure how many fall in the wrong population |
| Split | High and low [α/M], with a gap of 0.05 dex in [α/M] centred on the [dividing line](#the-line) |
| Young stars | No separate age cut |
| Sample size | At least 10,000 high-α and 2,000 low-α stars in each height window, on each side of the plane |

The height windows are 200 pc either side of 400 and 800 pc.

**Change of code for the zero point.** The correction now comes from the [`gaiadr3-zeropoint`](https://pypi.org/project/gaiadr3-zeropoint/) package, and no longer from our own copy of its tables. This was changed after the counts below and the first accelerations had been seen. The coefficients and the calibrated range are the same. The package rounds to 10⁻⁶ mas, so values differ by about 5 × 10⁻⁷ mas at most. The counts below were made with the old code and have not been remade.

**If there are too few stars,** report the larger errors. Do not move the cuts.

### The plane

The plane passes through the Galactic centre, 8.2 kpc from the Sun, and 20.8 pc below the Sun. It is therefore tilted by arcsin(20.8 / 8,200) = 0.15° from Galactic latitude zero. Heights, distances along the plane and velocities all use axes parallel and normal to it. This matches `Galactocentric` in astropy.

**This was corrected after the results had been seen.** The first version added 20.8 pc to each height but left out the rotation. The error in height is up to 5 pc over the whole sky, and about 2.5 pc in the slice. The cuts and the dividing line have not changed. Refitting the line with the corrected heights gives the same line. The counts on this page were made before the correction, which changes no count in a height window by more than 7 stars in Tier 2 and 19 in Tier 1. The [first pass](../results/first-pass.md#tilt-of-the-plane) gives its effect on the estimates.

### Reasons for the cuts

* **Limits measured along the plane.** The area sampled is then the same at every height
* **Tier 2.** It is 86% complete and 84% pure on the authors’ test sample, against 29% and 97% for Tier 1. Stars missed unevenly with height create a false acceleration, and Tier 1 has more room for this. Parallax distances do not depend on star type, so impurity does less harm
* **No age cut.** [Bovy et al. (2014)](https://arxiv.org/abs/1405.1032) (Section II.2) report that stars in the compact, classical red clump are roughly older than 1.5 Gyr, because they developed a degenerate helium core before ignition. Younger, higher-mass core-helium-burning stars form the fainter secondary red clump. [Yu and Chen (2026)](https://arxiv.org/abs/2608.28522) separate primary from secondary red clump stars with the empirical cut Δν_pred < 5.5 μHz, which they note is not a sharp or universal mass boundary because the transition depends on metallicity and stellar-model assumptions. In the [sample check](../results/errors-and-selection.md#star-type-and-age), no high-α star is below 1.3 Gyr, while 2 to 4% of matched low-α Tier 2 stars are (and one of 328 in Tier 1). The choice of no age cut therefore stands, with that small low-α share recorded as a limit
* **Star numbers.** For a density slope measured in a 400 pc window, the fractional error in acceleration is about $\sqrt{3}\,\sigma^2 / (w\,\lvert a\rvert\sqrt{N})$, with $w$ = 200 pc. In the toy potential, with dispersions of 19 and 37 km/s, the minimums give 4 to 5% for low-α stars and 7 to 8% for high-α stars. This leaves out errors in the dispersion and all systematic errors

## Data sources

* **Red clump stars:** Tier 1 and Tier 2 of Yu and Chen, from [NADC resource 101871](https://nadc.china-vo.org/res/r101871/)
* **Chemistry:** version 4 of the AspGap catalogue of 37 million stars, from [Zenodo record 10469859](https://zenodo.org/records/10469859)
* **Everything else:** Gaia DR3, from the Gaia archive

**Exception to the slice rule.** The first two are all-sky files with no service found that filters them by longitude. The project owner agreed that they may be streamed. Only rows with longitude 60° to 120° are kept, and the rest are dropped in memory without being written or counted. For AspGap, all star identifiers are streamed, then the chemistry is read in blocks around the wanted rows. The Gaia query is filtered by the archive. A few single identifiers were also read while checking the order of the files.

**No velocities.** The sample was selected without any radial velocity or proper motion. The Gaia query only required that a radial velocity exists. They are fetched separately for the [Jeans estimate](first-pass-jeans.md), because the line is now fixed.

## From all stars to two populations

![A chain of cuts from all Gaia stars to two populations, beside the fixed dividing line in chemistry and a bar chart showing about 81% low-α, 10% high-α and 10% in the gap](../figures/explain_selection.png)

*The counts are copied from the [star counts](#star-counts) below.*

Stars near the Sun and further out fall into a high-α group and a low-α group ([Hayden et al. (2015)](https://arxiv.org/abs/1503.02110)). A star’s chemistry stays nearly fixed over its life, so it does not depend on how the star is moving now. Splitting by velocity or orbit would build in a difference between the groups.

## Placing the dividing line

The line follows the minimum between the two groups in [α/M] against [M/H], using the slice. It was fixed and recorded before any velocities or accelerations were looked at.

This method was committed before any chemistry was looked at. One condition was added afterwards, and is marked below.

* Use Tier 2 stars that pass every [cut](#cuts)
* Split them into bins of 0.1 dex in [M/H], from −1.0 to +0.4
* In each bin with at least 500 stars, smooth the [α/M] counts with a Gaussian of 0.01 dex. Take the minimum between the pair of peaks with the deepest gap between them
* Skip bins in which the minimum is less than 10% below the lower peak
* **Added after the first fit:** ignore peaks lower than 5% of the highest peak
* Fit a straight line to the minima with equal weights. Outside the range of bins used, keep the line level
* Repeat with smoothing of 0.0075 and 0.015 dex to show how far the line moves. The result with 0.01 dex is used

**Why the condition was added.** The first fit treated a few stray stars as a population. In some bins it put the minimum near [α/M] = −0.1, below both groups. The peaks removed hold under 2% of the height of the main peak. Any limit from 2% to 10% gives the same line. No velocities or population counts had been seen.

**Change of code for the smoothing.** The smoothing and the search for peaks now use SciPy, and no longer our own code. This was changed after the line, the counts and the first accelerations had been seen. The rule for choosing the minimum is the same. On 20,000 random samples, the two gave the same minimum in all but two. In those two, of 58 and 141 stars, neighbouring bins tied for the lowest and the other one was chosen. Every bin here has at least 500 stars. The line below was made with the old code and has not been remade.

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
* **Also seen elsewhere:** [Hayden et al. (2015)](https://arxiv.org/abs/1503.02110) see the two sequences merge at high metallicity

Of 51,840 Tier 2 stars, 41,781 are low-α, 5,114 are high-α and 4,945 are in the gap. High-α stars mostly have the larger velocity dispersion. [Sun et al. (2025)](https://arxiv.org/abs/2504.18014) give 37.0 km/s for the thick disc and 19.2 km/s for the thin disc, which roughly match the two groups. In this sample they are 38 and 18.5 km/s at ±400 pc.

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

Tier 2 stars in each height window, with the minimum sample sizes:

| Height (pc) | High-α (minimum 10,000) | Low-α (minimum 2,000) |
|---|---|---|
| −800 | 855 | 2,297 |
| −400 | 1,274 | 15,188 |
| +400 | 1,283 | 20,059 |
| +800 | 1,051 | 3,483 |

**There are too few high-α stars** in every window, by a factor of 8 to 12. Low-α stars pass in every window. The cuts stay as they are.

With the [formula for star numbers](#reasons-for-the-cuts), the expected random error in acceleration is 20 to 23% for high-α stars, instead of the planned 7 to 8%. It is 1.5 to 3.6% for low-α stars. These figures leave out errors in the dispersion and all systematic errors. The estimator in use has [larger errors](first-pass-jeans.md#expected-precision). In the [first estimates](../results/first-pass.md), the random errors are 0.6 to 0.8 km/s/Myr for high-α stars, against 0.05 to 0.23 for low-α stars.

In Tier 1, high-α stars number 564 to 806 in each window. Low-α stars pass at ±400 pc (4,417 to 5,020) and fail at ±800 pc (1,118 to 1,516).

## What this does not show

* The first pass cannot detect the differences of 3 to 5% that the [study design](../study/data.md#precision-needed) expects at 100 to 300 Myr for a chemical split
* The counts are not corrected for stars missed by any of the catalogues, or for dust. The [count audit](../results/count-audit.md) shows that both matter
* The [share of stars in the wrong population](../results/errors-and-selection.md#stars-in-the-wrong-population) is a best case, because AspGap was trained on APOGEE

## Checks made

The [checks on purity](../results/errors-and-selection.md#purity-of-the-sample) are done, and the ages of primary red clump stars have been checked against [Bovy et al. (2014)](https://arxiv.org/abs/1405.1032) and [Yu and Chen (2026)](https://arxiv.org/abs/2608.28522) (see [reasons for the cuts](#reasons-for-the-cuts); issue #19).
