# Sivertsson et al. (2018)

*The local dark matter density from SDSS-SEGUE G-dwarfs.* S. Sivertsson, H. Silverwood, J. I. Read, G. Bertone and P. Steger. MNRAS 478, 1677–1693. [doi:10.1093/mnras/sty977](https://doi.org/10.1093/mnras/sty977), [arXiv:1708.07836](https://arxiv.org/abs/1708.07836).

Summary written from the published MNRAS version. Values marked ‘about’ were read by eye from figures.

## In brief

The authors fit the local dark matter density to two groups of G dwarfs, split by chemistry. With the tilt of the velocity ellipsoid included, the two groups give 0.46 and 0.73 GeV/cm³, and their 95% credible regions do not overlap. The authors list the tilt model, the data, the rotation curve and disequilibrium as possible causes. They do not test which it is. They adopt the α-young result.

## Setup

* **Data.** Binned tracer densities ν, vertical dispersions σ_z and cross terms σ_Rz from Büdenbender et al. (2015), made from SDSS-SEGUE G dwarfs. The two sides of the plane are combined
* **α-young:** [α/Fe] < 0.2 and [Fe/H] > −0.5. Scale height 253 pc. σ_z about 20 to 25 km/s, at about 0.5 to 1.25 kpc
* **α-old:** [α/Fe] > 0.3 and −1.2 < [Fe/H] < −0.3. Scale height 665 pc. σ_z about 40 to 45 km/s, at about 0.6 to 2.3 kpc
* **Method.** The vertical Jeans equation, assuming a steady state and axisymmetry, integrated from z to infinity. This avoids differentiating binned data. A parametric model is sampled with MultiNest
* **Likelihood.** A sum of χ² terms for ν, σ_z and σ_Rz
* **Dark matter.** A density that is constant with height
* **Baryons.** A multi-component model with a flat prior on the total surface density of 46.95 M⊙/pc² ± 13%
* **Tracer density.** One exponential for each population, ν ∝ exp(−z/h)
* **Tilt.** σ_Rz = A zⁿ, with A and n fitted. The tilt term is (1/R⊙ − k) σ_Rz, where R⊙ = 8 kpc. The data do not constrain k, which describes how ν and σ_Rz change with radius. It has a prior of −1.3 to 1 kpc⁻¹ for α-young and −0.5 to 1.5 kpc⁻¹ for α-old
* **Rotation curve.** Taken to be flat. The correction is discussed separately

## Results

Median dark matter density, with the 68% credible region. These are from Table 2.

| Fit | With tilt (GeV/cm³) | Without tilt (GeV/cm³) |
|---|---|---|
| α-young | 0.46 (0.37 to 0.53) | 0.48 (0.42 to 0.53) |
| α-old | 0.73 (0.68 to 0.79) | 0.46 (0.44 to 0.48) |
| Both together | 0.40 (0.37 to 0.44) | Not run |

* The adopted result is α-young with tilt, 0.012 ± 0.002 M⊙/pc³
* Tilt barely moves the α-young median. It widens the region
* Without tilt, the α-old model fits σ_z badly, and the baryon density is pushed to the top of its prior
* With tilt, the α-old fit to σ_z is somewhat better. It needs a steep σ_Rz, and k is pushed towards the edge of its prior
* The fit to both groups shares the dark matter and baryon models. It lies below the α-old result and fits σ_z poorly
* A simpler fit made by eye, with no tilt and all baryons in the midplane, gives sharply different answers. α-young prefers 0.76 GeV/cm³ with 28 M⊙/pc² of baryons. α-old prefers 0.19 GeV/cm³ with 80 M⊙/pc²
* Dark matter and baryon surface density are strongly degenerate (Figure 9). The authors say that much of the spread between published densities comes from this

## What the authors conclude

* The disagreement weighs most on the α-old group. Its result depends more on tilt and its prior, and it is more exposed to distance errors and halo stars
* The α-old group reaches higher and takes longer to settle, so a past disturbance is likely to affect it more
* The flat rotation curve may be a worse assumption higher up
* The chemical split may leave each group mixed
* Modelling tilt properly needs ν and σ_Rz at several radii
* They cite Banik et al. (2017) for two points. Ignoring disequilibrium could cause a 25% error, and it could make populations disagree. The second ‘has occurred with our analysis’, but would be hard to separate from tilt

## Relevance to this project

The points below are this project’s reading, not claims of the paper.

* **It is a published disagreement with no settled cause.** [Stage 2](../study/stages.md#stage-2-published-disagreements) plans to reproduce it and to divide it between causes
* **Agreement without tilt is weak evidence.** The two medians are 0.48 and 0.46, but the α-old model fits badly and rests on the edge of the baryon prior. The simpler fit disagrees strongly. [Stage 2](../study/stages.md#stage-2-published-disagreements) says that the disagreement appears only with tilt. That holds for the full fits. A reproduction should report goodness of fit and prior limits as well as the densities
* **The priors may set part of the answer.** Both k and the baryon surface density are limited by priors, and the α-old fit presses against them. A reproduction should vary both
* **The equilibration argument is not tested.** [Banik et al.](banik-widrow-dodelson-2017.md) find that colder tracers damp faster, but also that the sign of each population’s error changes with time. Faster settling does not show that the α-young result is right at any one moment
* **The toy models cannot test the tilt explanation.** They are one-dimensional. A budget of causes needs mocks with radial motion
* **The estimator differs.** The paper integrates the Jeans equation with a parametric mass model. The project’s [estimators](../methods/estimators.md) work locally. Error sizes need not carry over
* **The sides are folded.** The data cannot show a difference between north and south, which the authors name as one way that disequilibrium enters
* **The heights differ.** The fits start near 500 pc. Differences measured nearer the plane in the toy models do not apply to this case directly
* **Data rule.** Reproducing the fit needs Büdenbender’s binned values, which are not limited to the [development slice](../methods/sample.md#the-development-slice). Decide whether the slice rule covers published binned values before collecting them
* **Sign of σ_Rz.** The authors say that the published values have the wrong sign, and they reverse it. A reproduction needs the same change

## Check before quoting

* **The lower error on the main result.** The abstract and conclusions give 0.46 +0.07/−0.08 GeV/cm³. Table 2 and the Figure 6 caption give a 68% lower limit of 0.37, which is −0.09
* **The baryon total.** The paper gives two values. Table 1 sums to 46.85 M⊙/pc², while the text of Sections 4 and 5.1 gives 46.95
* **The rotation curve term.** Section 5.4 gives 0.0002, +0.0002 and −0.0025 M⊙/pc³, and calls this an order of magnitude below the statistical error. The central value is, but the lower error, 0.095 GeV/cm³, is larger than the statistical error on the α-young result. Check the source of these figures
* **25% from disequilibrium.** This is taken from Banik et al. It is a conversion of a 10% force error, as the [summary of that paper](banik-widrow-dodelson-2017.md#check-before-quoting) explains. It is not a measurement on these data
* **Preprint cross-check (`arXiv:1708.07836v1`, 28 December 2026).** Confirms the 46.85 vs 46.95 M⊙/pc² baryon total (Table 1 and Figure 5 caption vs Sections 4 and 5.1), the rotation curve term (`0.0002 +0.0002/−0.0025 M⊙/pc³` = `0.0076 +0.0076/−0.095 GeV/cm³`, Section 5.4), the 25% quote from Banik et al. (Sections 6.1.3 and 7), and the $\sigma_{Rz}$ sign reversal (Section 3.3). In `arXiv:1708.07836v1`, the abstract, Section 6.2 and Section 7 give `0.46 +0.07/−0.09 GeV/cm³`, matching Table 2 (`0.37` to `0.53`). Minor typos noted in v1: Figure 2 labels the horizontal axis `z [pc]` instead of `z [kpc]`, and Section 3.3.3 gives the units of $A$ as `km² s⁻² pc⁻¹` instead of `km² s⁻² kpc⁻¹` (for $n = 1$)
