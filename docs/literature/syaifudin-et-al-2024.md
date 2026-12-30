# Syaifudin et al. (2024)

*Comparing dark matter and MOND hyphotheses from the distribution function of A, F, early-G stars in the solar neighbourhood.* M. A. Syaifudin, M. I. Arifyanto, H. R. T. Wulandari and F. A. M. Mulki. MNRAS. [doi:10.1093/mnras/stae2316](https://doi.org/10.1093/mnras/stae2316), [arXiv:2401.11534](https://arxiv.org/abs/2401.11534). The title is spelt as published.

Summary written from `arXiv:2401.11534v2`, the accepted version. The journal version was not compared.

## In brief

The paper fits the heights and vertical speeds of young stars within 200 pc of the plane. A halo and MOND fit equally well. Different types of star give different dark matter densities, which the authors take as a sign of disequilibrium.

## Data

* Gaia DR3 with 2MASS colours. Some line-of-sight velocities come from RAVE, APOGEE, GALAH and LAMOST
* A cylinder of radius 150 pc, up to 200 pc from the plane
* Main-sequence stars from A0 to G3, in 15 groups by colour with about 2,400 to 3,800 stars each
* Counts are corrected for incompleteness

## Method

* Visible matter is 12 components with measured densities and dispersions as priors
* The halo model adds a constant dark matter density
* The MOND model multiplies the visible matter by a constant factor $1/\mu_0$
* Each group is fitted separately, with a main and a contaminating population

## Which steps assume a steady state

* **The starting equation.** The collisionless Boltzmann equation is used without its time term (equation 3)
* **Counts from velocities.** The distribution depends on vertical energy only, so the velocities at the plane fix the density at every height (equations 5 to 8). This is the main step
* **The visible matter.** Each component is isothermal and in balance in the same potential (equation 19)
* **The choice of stars.** Young stars are chosen because they should settle quickly. Settling is not tested

The method also treats vertical motion as separate from motion in the plane. No disturbed or simulated disc is analysed.

## Results

* Dark matter density is about 0.01 to 0.03 M⊙/pc³ for A and G stars, and up to about 0.07 for F stars
* All groups together give 0.0371 (+0.0039/−0.0036) M⊙/pc³. Without F stars the value is 0.0183 (+0.0053/−0.0052)
* $\mu_0$ is 0.64 ± 0.03. This gives $a_0$ of 1.26 (+0.14/−0.13) × 10⁻¹⁰ m/s² for the simple function and 2.69 (+0.19/−0.17) for the standard one
* The mean log Bayes factor between a halo and MOND is 0.10 in favour of the halo. The authors call the two ‘neck and neck’
* Both models beat Newtonian gravity with visible matter alone, by 1.80 and 1.70

## What the authors conclude

The spread between groups ‘strongly suggests that the sampled data is not in dynamical equilibrium’. They suggest adding wave-like disturbances to the model, following [Banik et al. (2017)](banik-widrow-dodelson-2017.md), as future work. They also suggest using stars above 200 pc to separate the models.

## Relevance to this project

The points below are this project’s reading, not claims of the paper.

* **It is a comparison of populations on real data.** The groups disagree, and the authors blame disequilibrium without testing other causes such as contamination or selection
* **The test could hardly separate the models.** Within 200 pc, extra matter with constant density and visible matter scaled up have similar effects. The data include no rotation curve in the comparison. A tie says little about either theory
* **It does not show whether disequilibrium changed the verdict**

## Check before quoting

* **The comparison with Lisanti et al.** The paper sets its boost of 1.56 beside 1.44 from [Lisanti et al. (2019)](lisanti-et-al-2019.md). That 1.44 is one coefficient of their function. Their median boost is 1.1
* **‘Strongly favour’.** The paper says this of Lisanti et al., who call their general result ‘positive, but not strong’
* **The range of dark matter density.** The abstract gives 0.01 to 0.07 M⊙/pc³, and the conclusion gives 0.01 to 0.03
* **The standard function.** One passage gives it $a_0$ of about 1.2 × 10⁻¹⁰ m/s². The fitted value is 2.69, and 1.26 belongs to the simple function
* **The base of the logarithm** in the Bayes factors is not stated
