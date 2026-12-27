# Widmark, de Salas and Monari (2021)

*Weighing the Galactic disk in sub-regions of the solar neighbourhood using Gaia DR2.* A&A 646, A67. [doi:10.1051/0004-6361/202039852](https://doi.org/10.1051/0004-6361/202039852), [arXiv:2011.02490](https://arxiv.org/abs/2011.02490). Published online in 2021.

Summary written from the published A&A version. Values marked “about” were read by eye from figures.

## In brief

The authors measured the vertical potential near the Sun in 40 separate areas, assuming a steady state. Almost every sample gave a potential that is steeper than the baryon model close to the plane and agrees with it near 400 pc. The implied matter density is too concentrated to be explained by known or hidden matter. The authors conclude that the measurement is biased, most likely by a disturbance that changes with time, such as a breathing mode.

## Setup

* Gaia DR2 stars within 250 pc of the Sun in the plane. The inner 50 pc is left out
* 40 areas in four rings, called regions A (innermost) to D. Each area is cut at 200, 300 and 400 pc above and below the Sun, giving 120 samples. The three height cuts of one area share stars
* Each region has its own range of absolute magnitude $M_G$: A 4.6 to 5.5, B 3.7 to 5.0, C 3.0 to 4.7 and D 3.0 to 4.5
* About 4,000 to 7,000 stars in each sample (Table 4). Stars without radial velocities are kept
* Open clusters are masked. Dust and catalogue completeness (about 99%) are included
* A Bayesian hierarchical model that fits each sample separately and allows for each star’s measurement errors. Sampling uses Hamiltonian Monte Carlo

## Method

* The model is one-dimensional, in a steady state and symmetric about the plane. The height and vertical velocity of the Sun, $Z_\odot$ and $W_\odot$, are free
* The potential is $\Phi(z) = 4\pi G\sum_h \rho_h h^2\ln\cosh(z/h)$, with $h$ = 40, 80, 160 and 320 pc and free densities $\rho_h \geq 0$. The density therefore falls with height
* The velocity distribution is a mixture of 10 Gaussians in three dimensions. Using 20 did not change the results notably
* The comparison model has gas, stars and remnants with 0.0889 ± 0.0071 M⊙/pc³ at the plane (Table 1), and a uniform halo of 0.011 ± 0.003 M⊙/pc³
* The radial term left out of the Poisson equation is about −0.0016 M⊙/pc³

## Results

* The potential is significantly steeper than expected within about 60 pc of the plane, and agrees with the model near 400 pc (Figures 5 and 7)
* For sample A1-400, the fitted density at the plane is about 0.15 to 0.23 M⊙/pc³, against about 0.09 to 0.11 expected. The fitted density is well below the expected one above about 100 pc (Figure 6)
* With the expected potential instead, the model tracer density is about 5% higher at the plane and about 5% lower near 200 pc. A small feature in the star counts is therefore enough to produce the result
* The potential at 400 pc varies with distance from the Galactic centre. This fits a disc scale length of a few kpc
* $Z_\odot$ and $W_\odot$ differ between samples by more than the statistical errors. The mean $Z_\odot$ is 2.8 pc, and 0.4, 2.0 and 6.0 pc for the 200, 300 and 400 pc cuts
* Area B8 is an outlier. It holds a diffuse clump of stars that the model takes to be the mid-plane, possibly the remains of an open cluster (Figures D.4 and D.5)
* A simple Jeans analysis of the four regions, in 80 pc height bins, shows the same trend (Appendix C)

## What the authors conclude

* The result is strongly biased by a structure that changes with time and is large enough to affect all samples in the same way
* A breathing mode now at its most compressed could explain it, with the number density at the plane about 5% higher than usual. The mean vertical velocities would not show it, because they are zero at the turning point
* A spiral arm passing close to the Sun could drive such a mode
* The baryon model also has weaknesses. It assumes Gaussian vertical velocities, and its density profiles do not match the samples (Appendix A). Gas densities are uncertain
* Data errors are probably small, apart from possible dust effects in the most distant samples
* Comparing several populations with different motions and scale heights could diagnose the bias. The paper does not test this

## Relevance to this project

The points below are this project’s reading, not claims of the paper.

* **An error that a comparison could miss.** 40 areas give much the same unexpected shape. Agreement between them would be no evidence that it is right. This is the second part of the project’s question
* **These are not population comparisons.** The samples differ in place, height cut and, between regions, magnitude. Magnitude changes with distance from the Sun, so the two cannot be separated. The paper does not report the difference between populations in one volume
* **The cause is not established.** The true potential is unknown. The breathing mode is an inference from what else fails to explain the result, and the paper does not simulate or fit one
* **The quiet moment of a breathing mode.** Zero mean velocity can coincide with a large $\partial u/\partial t$, which biases [the estimators here](../methods/estimators.md). The [theory page](../project/theory.md#the-size-of-the-error) gives the formulae
* **The estimator differs.** The main result fits a distribution function with a parametric potential. The project mainly uses Jeans and least-squares estimators, so sizes of bias need not carry over. Appendix C is the closer comparison
* **Smaller causes of disagreement.** Masked clusters, clumps such as the one in B8, and the fitted $Z_\odot$ all change results between areas. Population differences in real data need checks for these
* **Heights.** The effect is within about 60 pc of the plane. The project’s [toy results](../results/toy-models.md) are at 400 and 800 pc, so they do not test it
* **Data rule.** The paper’s areas cover all longitudes. The analysis cannot be repeated on them now, because only the [development slice](../methods/sample.md#the-development-slice) may be used

## Check before quoting

* **“All” samples.** The paper says “almost all”. B8 and some areas in region D stand out
* **“Agrees near 400 pc”.** This is about the potential. The fitted density there is much lower than expected
* **5% amplitude.** It comes from swapping in the expected potential with other parameters fixed. It is not a fitted breathing mode
* **Effective height.** Samples cut at 200 or 300 pc are plotted beyond their limits in places. Those parts are extrapolations
* **Scale length.** The best value of 3.7 kpc has a large uncertainty

Code and control plots are at [github.com/AxelWidmark/mosaik](https://github.com/AxelWidmark/mosaik), as given in the paper. They were not examined for this summary.
