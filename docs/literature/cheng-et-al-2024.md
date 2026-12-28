# Cheng et al. (2024)

Xinlun Cheng, Borja Anguiano, Steven R. Majewski and Phil Arras. *The surface mass density of the Milky Way: does the traditional K<sub>Z</sub> approach work in the context of new surveys?* MNRAS 527, 959–976. [doi:10.1093/mnras/stad3013](https://doi.org/10.1093/mnras/stad3013), [arXiv:2309.17405](https://arxiv.org/abs/2309.17405). Published online in 2023.

Summary written from the published MNRAS version. Values marked ‘about’ were read by eye from figures.

## In brief

The thin and thick discs, separated by chemistry, give different surface densities when each is put through the same steady-state Jeans equation. The two roughly agree 1 kpc from the plane and disagree closer to it, more so towards the Galactic centre. The authors test several assumptions and find no satisfactory explanation.

## Data

* APOGEE DR17 chemistry and line-of-sight velocities, Gaia DR3 proper motions and StarHorse distances: 220,371 stars
* Thin, thick and halo stars are separated by straight lines in [Mg/Fe] against [Fe/H] (Figure 1)
* A second sample of 9,192,032 Gaia DR3 stars appears in the dispersion plots. The surface densities use the APOGEE discs
* $R$ from 4 to 12 kpc in 1 kpc bins, over all longitudes
* The Sun is at $R$ = 8.122 kpc and $Z$ = 20.8 pc
* Dispersions come from groups of 500 thin or 200 thick disc stars next to each other in $Z$, with bootstrap uncertainties

## Method

They follow Bovy and Tremaine (2012):

$$
\Sigma(R,Z) = -\frac{1}{2\pi G}\left[-\frac{\sigma_Z^2}{h_Z} + \frac{\partial\sigma_Z^2}{\partial Z} + \sigma_{RZ}^2\left(\frac{1}{R} - \frac{1}{h_R} - \frac{1}{h_\sigma}\right)\right]
$$

The last term is the tilt term, which couples radial and vertical motion.

The assumptions are a steady state, no mean radial or vertical motion, a flat rotation curve, symmetry about the mid-plane, and exponential density in $R$ and $\lvert Z\rvert$.

| Quantity | Thin disc | Thick disc | Source |
|---|---|---|---|
| Scale height $h_Z$ | 0.3 kpc | 0.9 kpc | [Bland-Hawthorn and Gerhard (2016)](https://doi.org/10.1146/annurev-astro-081915-023441), with 10% uncertainty |
| Scale length $h_R$ | 2.6 kpc | 2.0 kpc | The same |
| Tilt scale length $h_\sigma$ | 4.53 ± 1.61 kpc | 5.03 ± 1.36 kpc | Fitted |
| Heights used | $\lvert Z\rvert$ < 1 kpc | Up to 4 kpc in the plots | |

$\sigma_Z$ is fitted as linear in $\lvert Z\rvert$, and $\sigma_{RZ}^2$ as linear in $Z$.

The reference model is a baryonic disc with an NFW halo of local scale density 0.0084 M⊙/pc³. The paper calls this the standard halo model.

## Results

* At the solar circle, the thick disc result above 1 kpc agrees with Bovy and Tremaine (2012), Hagen and Helmi (2018) and the reference model (Figure 6)
* The thin and thick discs roughly agree at 1 kpc at all radii. Below that, the difference grows towards the Galactic centre (Figures 7 and 8)
* At $R$ = 4.5 kpc and the mid-plane, the two are about 65 and 150 M⊙/pc²
* At $R$ = 8.5 kpc and the mid-plane, they are about 32 and 45 M⊙/pc². At 1 kpc they are about 67 and 59 M⊙/pc²
* Near the mid-plane in the inner Galaxy, the thick disc lies above the reference model. The thin disc result can fall below the baryons alone

### Changes of method

| Change | Outcome |
|---|---|
| sech² density in place of exponential | No jump at the mid-plane, but $\Sigma$ reaches zero above it and the discs still disagree (Figure 9) |
| Spline fit to the dispersions | Parts of $\Sigma(Z)$ slope downwards, which is unphysical |
| Quadratic or tanh dispersion, with sech² density | The discs still disagree, and neither matches the reference model (Appendix B) |
| Integral form of Kuijken and Gilmore, with tilt | Both discs fit well but give sharply different dark matter densities (Figure 10) |
| Integral form with two disc components | Negative disc density |
| Comparison of longitudes at the solar radius | No significant difference within the uncertainties |

The integral form fits one disc and a constant dark matter density:

| Population | Fitted disc $\Sigma$ (M⊙/pc²) | $\rho_\text{DM}$ (M⊙/pc³) |
|---|---|---|
| Thin | 34.84 ± 1.61 | 0.0158 ± 0.0011 |
| Thick | 77.67 ± 4.05 | 0.0013 ± 0.0009 |

With the integral form, the thin disc is the one nearer the usual value of about 0.01 M⊙/pc³. With the differential form, the authors find that the thick disc is.

## What the authors conclude

* The method depends heavily on its assumptions, above all for thin disc stars, stars near the mid-plane and radii away from the Sun
* Disequilibrium may affect the colder thin disc more than the thick disc. The bar, spiral arms, the warp and satellites are offered as causes. This is not tested
* The thick disc excess over the reference model may be a dark disc. This is speculation
* Simple analytical methods may no longer be defensible, and numerical simulations are needed

## Relevance to this project

This is the largest published disagreement between populations that the project has [recorded](../evaluations/population-disagreement/report.md). The points below are this project’s reading, not claims of the paper.

* **The cause is open.** The disagreement cannot be read as a measure of disequilibrium. Density law, dispersion fit, form of the equations, tilt model and population mixing are all candidates
* **The scale heights are assumed.** The density slope is not measured from the same stars. In the thick disc at 1 kpc, $\sigma_Z^2/h_Z$ is the largest term, so an error in $h_Z$ passes almost directly into $\Sigma$. In the thin disc, the gradient term is subtracted from it, so a 10% error in $h_Z$ changes $\Sigma$ by about 12% at $R$ = 8.5 kpc. The project’s [Jeans estimator](../methods/estimators.md) takes the density from the sample
* **Tilt is small but not negligible here.** From the fits at 8 < $R$ < 9 kpc, the tilt term is about 3% of the thin disc result and 8% of the thick disc result at 1 kpc
* **Some causes are removed by construction.** Folding $+Z$ and $-Z$ together and setting the mean vertical velocity to zero means the analysis cannot show a north and south difference or a breathing flow
* **No calibration.** There is no mock, so the difference expected from the method alone is unknown
* **The populations differ from ours.** The split uses APOGEE [Mg/Fe]. The [first-pass sample](../methods/sample.md) splits red clump stars by AspGap [α/M]
* **Reproduction.** [Stage 2](../study/stages.md#stage-2-published-disagreements) includes reproducing this result. It needs stars at all longitudes, so it cannot start while only the [development slice](../methods/sample.md#the-development-slice) may be used

### What reproduction would need

The paper does not give these:

* The equations of the two dividing lines in Figure 1
* APOGEE quality flags and any cut on distance uncertainty
* Whether velocity errors are subtracted from the dispersions
* The fitting method and priors for the integral form
* The scale lengths and normalisation of the baryonic model, beyond the references and a gas disc of 13.2 M⊙/pc²

## Check before quoting

* **The thin disc at the mid-plane.** Putting the fits in Figure A1(e), with $h_Z$ = 0.3 kpc, into the equation above gives about 24 M⊙/pc² at $Z$ = 0 and $R$ = 8.5 kpc. Figure 7 shows about 32. The same calculation matches Figure 7 at 1 kpc, and matches the thick disc at both heights. The cause is not known
* **‘Independent of the Galactic radius’.** The abstract says that the thick disc gives the larger density at all radii. This holds near the mid-plane. At 1 kpc the thin disc is higher in some panels of Figures 7 and 8
* **The reference curve in Figure B3.** It is higher than the one for $R$ = 8.5 kpc in Figure 7. The caption gives no radius
* **About 10σ.** Treating the two integral form densities as independent with Gaussian errors gives this. The change between methods is far larger than the quoted errors, so do not quote it as a significance
* **Ripples in the dispersions.** The conclusions call them statistically significant. No test is reported, and Section 3 says that some may come from selection effects
