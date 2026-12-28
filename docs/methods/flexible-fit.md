# Flexible full-height fit

This page sets out a test for [issue 119](https://github.com/Joe-Heffer/dualgrav/issues/119). The [full-height fit](full-height-fit.md) needs more high-α red clump stars than exist, and is wrong if the dispersion rises with height. Can an estimate without that assumption, or a wider choice of stars, solve this? The [results](../results/flexible-fit.md) are on their own page.

Nothing here changes a cut, a threshold or the main estimator.

## The estimators

All of them use stars 200 to 1,200 pc from the plane, assume the shape of the potential, and find one strength.

| Name | Assumes about the population |
|---|---|
| **Mixture fit** | A mixture of 35 isothermal parts, from 8 to 80 km/s in steps of 7%, with free shares. The likelihood is maximised over the shares and the strength |
| Smooth Jeans, 2 and 1 | On each side, ln ν is a quadratic in height and σ² is a straight line. The Jeans equation turns them into a pull |
| Smooth Jeans, 3 and 2 | The same, with a cubic and a quadratic |
| Fit, one scale | One dispersion. The main fit [tested before](full-height-fit.md#the-estimators) |
| Wide Jeans | Nothing |

* **The mixture fit is the main one,** because it assumes least while keeping a likelihood. Any mixture of steady parts is steady
* **Both Jeans forms weight the two sides equally,** so errors from a disc moving as a whole cancel to first order
* The mixture fit’s error bar comes from the curvature of the likelihood, and takes the model to be right

## The mocks

The steady cases, wrong shapes, star numbers and potentials are those of the [first test](full-height-fit.md#the-mocks). One case is added, because the others hold at most two dispersions:

| Case | Low-α | High-α |
|---|---|---|
| Broad | 35, 30, 20, 10 and 5% at 12, 16, 20, 26 and 35 km/s | 25, 25, 20, 20 and 10% at 25, 31, 37, 45 and 55 km/s |

These are shares of the density at the plane, and are an assumption. Every case is a mixture of isothermal parts, which suits the mixture fit. A population of another kind is not tested.

Bias is found without noise. Scatter is found from 400 mocks of each steady case, without the “large” number of stars. Kicks are followed with smooth models only, with coarser steps in velocity and time than before.

## Pass marks

The [marks are unchanged](full-height-fit.md#pass-marks), and apply to the mixture fit. Mark 2 is reported in two parts, to separate the two causes. Both must pass.

* **2a:** the false difference in the isothermal, rising, wrong population and broad cases
* **2b:** the false difference with a wrong assumed shape

**Mark 3 is expected to fail.** For an isothermal population, the one-scale fit already has the smallest possible error. A model with more unknowns cannot do better. So no estimator of this kind can need fewer than about 111,000 high-α stars. The open questions are how many more the mixture fit needs, and whether that many exist.

## Counting other stars

`scripts/tracer_counts.py` counts stars in Gaia DR4, in the [development slice](sample.md#the-development-slice) only. The archive returns counts, and no star is downloaded.

| Choice | Value |
|---|---|
| Quality | A radial velocity, temperature of 3,500 to 6,500 K, a surface gravity, RUWE below 1.4 and parallax error below 10% |
| Types | Red clump candidates (the colour and brightness limits [used before](errors-and-selection.md), and log g below 3.5), other giants (log g below 3.5), subgiants (3.5 to 4.1) and dwarfs (above 4.1) |
| Volume | 200 to 1,200 pc from the plane, and from 500 pc to 2, 3 or 4 kpc along it |
| G_RVS | Below 13, and below 14 |
| High-α share | That of Tier 2 red clump stars, in steps of 100 pc from the plane. It is taken to be the same for every type and distance |
| Outside the slice | Five times the slice, as if stars were spread evenly |

* A choice of stars is **enough in number** if the high-α stars outside the slice are at least the number that the mixture fit needs for a 1% error on the difference. This uses the isothermal case
* The distance is the inverse of the parallax, with no zero point correction. The 0.15° tilt of the plane is left out. It moves stars at 4 kpc by up to 10 pc
* This is about numbers only. Dust, chemistry for fainter stars, and changes of the pull across a larger volume are separate problems

## What had been seen

Everything on the [full-height results page](../results/full-height-fit.md), and the [DR4 counts](../results/errors-and-selection.md#star-counts-in-gaia-dr4) of red clump stars. While the code was being checked, all three new estimators were run on isothermal populations only. The mixture first had 12 parts in steps of 23%, which gave a bias of up to 3%. The finer steps were chosen to bring that below 0.4%. The smooth Jeans estimate was also run on one mixture, of 16 and 40 km/s, to check its polynomials and the height step. With orders 3 and 2 it was 2.6% too high there. No other mixed case, and no kick or count of other stars had been seen.

**Change to the solver.** The first full run stopped, because the shares of the mixture did not settle to the limit set for them. The limit was raised, which moves the strength by about 5 parts in a million. The noise-free steady results had been seen by then. No mock, kick or count had been.

**Second change to the solver.** The next full run stopped at a kicked snapshot. A few stars far from the rest made the curvature of one part huge, and the steps became tiny. Tests with a trace of fast stars then showed that the solver could also end at wrong shares without an error. Each part is now scaled by its own curvature, no step sets a share to zero, and an answer is returned only if the slopes show that at most 10⁻⁶ of mean log likelihood could still be gained. The steady results, the first star counts, and the strengths at some kicked snapshots had been seen by then. No signal kept or mock scatter had been. The pass marks are the same.
