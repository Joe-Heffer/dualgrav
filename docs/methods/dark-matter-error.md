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

**Evidence on this choice.** A short web search on 30 December 2026 looked for later values. It was made after the [training results](#training-results) had been seen, and it changed no number. The figures below were checked in the arXiv versions. Papers that cite McKee et al. were not searched one by one.

* **McKee et al. is still the usual source.** [Söding et al. (2025)](https://arxiv.org/abs/2506.02956) use its stars and gas within 1.1 kpc to constrain a Jeans analysis of Gaia DR3. [Lim et al. (2023)](https://arxiv.org/abs/2305.13358) build their model of visible matter on it, and say that updates from Gaia have not changed it much
* **No later total was found** that measures both stars and gas again. The 43.75 ± 3.04 M⊙/pc² of Söding et al. is set mainly by the McKee values, so it is not independent support
* **The error may be too small.** Lim et al. agree that the systematic errors in the original model are probably underestimated
* **Gas is disputed.** [Marasco et al. (2017)](https://arxiv.org/abs/1707.00743) find 4.5 ± 0.7 M⊙/pc² of atomic hydrogen near the Sun. With 40% added for helium that is about 6.3, against 10.9 ± 1.6 in McKee et al. The gap of 4.6 is larger than the 3.4 error on the total
* **White dwarfs may be fewer.** [Lutsenko et al. (2025)](https://arxiv.org/abs/2507.06052) count stars within 100 pc with Gaia, and find about half the white dwarf density of McKee et al. They give a density near the Sun, and no surface density

So the central value of McKee et al. is well supported by use, but 3.4 is best read as a lower estimate of its error. The error of Read (2014), 4.9, is a reasonable wider case. Quote both.

**Adding them.** Disequilibrium error is not Gaussian, so the terms are not added in quadrature. Each agreeing case has its own signed disequilibrium error. A Gaussian error is added to it, with the sampling and visible-matter errors in quadrature. The result is the size that the total stays below in 95% of cases, each weighted by its chance of agreeing. No random numbers are drawn. A single Gaussian term gives 1.96 standard errors on the same scale.

**Cases.** These are the ones that the [detection rule](../study/stages.md#stage-1-decision) scores. The two heights are never pooled, because the same error in the pull means a different density at each.

## What had been seen

This method was written down before any density was calculated from the simulations. These had been seen:

* The [table of missed errors](stage1-design.md#when-windowed-estimates-agree) as fractions of the pull, by disturbance and by height
* The table above for a 1% error, and the published surface densities

So the rough size of the disequilibrium term could be foreseen. The choice of McKee et al. gives the smaller visible-matter term of the two.

The method has not changed since then.

## Training results

**These are training results.** No held-out run has been made. All are for the primary pair, 16 and 21 km/s, in 10⁻³ M⊙/pc³. The model’s own halo density is 8.4 on this scale. Every column but the last is a 95% bound.

If two populations agree within 5%, the local dark matter density could still be wrong by:

| Stars | Height (pc) | Cases that agree | Disequilibrium | Sampling | Visible matter | Disequilibrium and sampling | All three | Largest disequilibrium error |
|---|---|---|---|---|---|---|---|---|
| 35,000 | 400 | 75.9% | 0.5 | 2.8 | 7.7 | 2.9 | **8.2** | 9.4 |
| 35,000 | 800 | 80.1% | 1.1 | 1.7 | 4.2 | 2.0 | **4.7** | 10.2 |
| 200,000 | 400 | 99.0% | 0.5 | 1.2 | 7.7 | 1.3 | **7.8** | 9.4 |
| 200,000 | 800 | 96.9% | 1.1 | 0.7 | 4.2 | 1.1 | **4.4** | 10.2 |

With the error of Read (2014), the visible-matter term is 11.1 at 400 pc and 6.0 at 800 pc. All three terms together then give 11.5 and 6.4 with 35,000 stars.

For other limits on the difference, with 35,000 stars:

| Height (pc) | Agree within | Cases that agree | Disequilibrium | All three | Largest disequilibrium error |
|---|---|---|---|---|---|
| 400 | 2% | 36.2% | 0.5 | 8.2 | 9.4 |
| 400 | 10% | 98.0% | 0.6 | 8.2 | 9.4 |
| 800 | 2% | 39.8% | 1.0 | 4.6 | 10.2 |
| 800 | 10% | 98.1% | 1.2 | 4.7 | 10.2 |

By type of disturbance, with 35,000 stars that agree within 5%:

| Disturbance | Height (pc) | Cases | Disequilibrium | Disequilibrium and sampling | All three | Largest disequilibrium error |
|---|---|---|---|---|---|---|
| Breathing | 400 | 497 | 0.5 | 3.0 | 8.3 | 9.4 |
| Breathing | 800 | 497 | 1.2 | 2.2 | 4.8 | 10.2 |
| Mixed | 400 | 426 | 0.6 | 2.9 | 8.2 | 2.6 |
| Mixed | 800 | 426 | 0.8 | 2.0 | 4.6 | 3.9 |
| Uniform | 400 | 213 | 0.1 | 2.8 | 8.2 | 1.4 |
| Uniform | 800 | 213 | 0.2 | 1.7 | 4.5 | 1.0 |
| Spiral force | 400 | 239 | 0.6 | 2.8 | 8.2 | 1.1 |
| Spiral force | 800 | 239 | 1.2 | 2.0 | 4.6 | 2.2 |

* **Visible matter is the largest term** at both heights. From one height alone, the 95% bound at 400 pc is about as large as the model’s halo density. At 800 pc it is about half of it
* **Agreement does not rule out a large error.** The largest disequilibrium error among cases that agree is more than the whole halo density of the model, at both heights
* **A tighter limit on the difference changes little.** The disequilibrium bound hardly moves between 2% and 10%, because most cases in the catalogue are mild

*`scripts/stage1_training_design.py --settings held_out` and `scripts/dark_matter_error.py`, both at commit `6c99676`. The Stage 1 rerun gives the same decision score and the same missed errors for windows as the [Stage 1 page](stage1-design.md#when-windowed-estimates-agree). The JSON also holds the other pairs and star numbers.*

## The held-out runs

Once they are [released](stage1-design.md#steps-to-unlock), run:

```sh
uv run python scripts/dark_matter_error.py --input results/stage1_held_out/stage1_held_out.json
```

The calculation is the same for both splits. The script refuses runs at other numerical settings. It has been tested on made-up held-out records only.

## What this does not show

* **It is not an error bar for a published density.** A fit to many heights can separate visible matter from a halo by their different shapes. This uses one height at a time, so the visible-matter term is likely to be larger than in such a fit
* **The 95% is a share of the simulated cases.** It depends on the mix of kicks and times in the catalogue. It is not the chance that a real density is right
* **Some terms are left out.** Tilt, selection, the slope of the rotation curve, measurement errors, and errors in the scale height and shape of the visible matter all add to these
* **Sampling error is treated as independent of agreement.** The two share stars at 800 pc, where model 9 is the hotter half of the pair
* **It says nothing about real stars.** That is for [#188](https://github.com/Joe-Heffer/dualgrav/issues/188)
