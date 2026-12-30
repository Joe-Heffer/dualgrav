# Error in local dark matter density

The [Stage 1 tables](stage1-design.md#when-windowed-estimates-agree) say how wrong the pull towards the plane can be when two populations agree. This page turns that into an error in the local density of dark matter ([#227](https://github.com/Joe-Heffer/dualgrav/issues/227)). It is part of [H4](../project/question.md#hypotheses).

The code is `src/dualgrav/halodensity.py` and `scripts/dark_matter_error.py`. The script reads the output of a Stage 1 run and makes no simulation of its own.

## The conversion

In one dimension, with a halo of uniform density $\rho$ and visible matter with a sech² profile of scale height $h$, the acceleration is

$$
a(z) = -2\pi G\,\Sigma \tanh(z/h) - 4\pi G \rho z
$$

**An error in the pull.** Hold the visible matter fixed. An acceleration error $\Delta a$ (estimate minus true) at height $z$ is then read as

$$
\Delta\rho = -\frac{\Delta a}{4\pi G z}
$$

A pull that is estimated too strong gives too much dark matter.

**An error in the visible matter.** If the surface density is wrong by $\Delta\Sigma$ and the pull is right, then

$$
\Delta\rho = -\frac{\Delta\Sigma \tanh(z/h)}{2z}
$$

Only the matter between $-z$ and $z$ counts. This takes the profile as known, with $h$ = 250 pc as in the [simulations](toy-models.md#model-1-fixed-potential).

Most of the pull near the plane comes from visible matter, so a small fractional error in the pull is a larger one in dark matter. In the fixed potential, a pull that is wrong by 1% gives:

| Height (pc) | Share of the pull from the halo | Error in density (M⊙/pc³) | As a share of the model’s 0.0084 |
|---|---|---|---|
| 400 | 12% | 0.0007 | 8% |
| 800 | 20% | 0.0004 | 5% |

## The three terms

| Term | Where it comes from |
|---|---|
| Disequilibrium | The error of [model 9](../study/comparisons.md#models-to-compare) in the ±200 pc window, for cases where the two populations agree within $X$ |
| Sampling | The standard error of the same windowed estimate, for 35,000 or 200,000 stars in total at each height |
| Visible matter | The published standard error of the surface density |

**Published surface densities.** Both were checked against the text and tables of the arXiv versions:

* **47.1 ± 3.4 M⊙/pc²**, from [McKee, Parravano and Hollenbach (2015)](https://arxiv.org/abs/1509.05334), abstract and Table 3. This is the main value here
* **54.2 ± 4.9 M⊙/pc²**, from [Read (2014)](https://arxiv.org/abs/1404.1938), abstract and Section 3.5. It is reported beside the main one

Only the errors are used. The two totals differ by 7.1 M⊙/pc², which is more than either error. The later value is the main one because it measured the gas again, and gas is most of the error in the earlier one.

**Adding them.** Disequilibrium error is not Gaussian, so the terms are not added in quadrature. Each agreeing case has its own signed disequilibrium error. A Gaussian error is added to it, with the sampling and visible-matter errors in quadrature. The result is the size that the total stays below in 95% of cases, each weighted by its chance of agreeing. No random numbers are drawn. A single Gaussian term gives 1.96 standard errors on the same scale.

**Cases.** These are the ones that the [detection rule](../study/stages.md#stage-1-decision) scores. The two heights are never pooled, because the same error in the pull means a different density at each.

## What had been seen

This method was written down before any density was calculated from the simulations. These had been seen:

* The [table of missed errors](stage1-design.md#when-windowed-estimates-agree) as fractions of the pull, by disturbance and by height
* The table above for a 1% error, and the published surface densities

So the rough size of the disequilibrium term could be foreseen. The choice of McKee et al. gives the smaller visible-matter term of the two.
