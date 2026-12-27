# Haines et al. (2019)

*Implications of a time-varying Galactic potential for determinations of the dynamical surface density.* T. Haines, E. D’Onghia, B. Famaey, C. Laporte and L. Hernquist. ApJL 879, L15. [doi:10.3847/2041-8213/ab25f3](https://doi.org/10.3847/2041-8213/ab25f3), [arXiv:1903.00607](https://arxiv.org/abs/1903.00607).

Summary written from the published ApJL version. Values marked “about” were read by eye from figures.

## In brief

A vertical Jeans analysis was applied to a simulated disc that had been disturbed by a massive satellite. It worked reasonably well where the disc was densest. It overestimated the surface density where the disc was least dense, by a factor of up to 1.5, even though the two sides of the plane gave similar answers. At average density the two sides often disagreed.

## Setup

* An N-body simulation of a galaxy of about the Milky Way’s size, run with GADGET-3. It is model L2 of [Laporte et al. (2018)](https://doi.org/10.1093/mnras/sty1574)
* A live dark matter halo of 40 million particles, a stellar disc of 5 million particles and a bulge
* The stellar disc has mass 6 × 10¹⁰ M⊙, radial scale length 3.5 kpc and a sech² vertical profile with $z_0$ = 0.53 kpc. Softening is 30 pc for stars and 60 pc for dark matter
* A satellite of virial mass 6 × 10¹⁰ M⊙ sinks into the galaxy over about 6 Gyr
* Two snapshots. At 0.75 Gyr the disc has settled and the satellite has had little effect. At 6 Gyr, 100 Myr before the last pericentre, the disc has rings, bending and breathing motions and phase spirals
* The analysis uses a ring 200 pc wide at $R$ = 8 kpc, cut into six sectors in azimuth
* In each sector the stars are re-centred on the peak of the density and split into vertical bins with equal numbers of stars

## Method

The estimate combines the vertical Jeans and Poisson equations (their equation 2):

$$2\pi G\,\Sigma_\text{dyn}(R,z) \simeq \frac{\sigma_z^2}{h_z} - \frac{\partial\sigma_z^2}{\partial z} - \mathrm{cov}(v_R,v_z)\left(\frac1R - \frac{2}{h_R}\right) + \frac{2v_c|z|}{R}\frac{\partial v_c}{\partial R}$$

* $h_z = -(d\ln\rho/dz)^{-1}$ is the local scale height, from a sech² fit to the density
* The third term is the tilt term. It assumes that the squared velocity dispersions fall with radius on the same scale length as the density, and that the tilt angle does not change with radius
* The last term allows for a rotation curve that is not flat
* No term allows for change with time or with azimuth
* The two sides of the plane are folded together at 0.75 Gyr and analysed separately at 6 Gyr

The result is compared with the surface density of stars and dark matter counted in the simulation.

## Results

* At 0.75 Gyr the method works “reasonably well” (Figure 3). Single points differ from the truth by about 10 to 15% near 1 kpc
* At 6 Gyr, the stellar surface density in the six sectors runs from 51 to 103 M⊙/pc² (Figure 4)
* **Densest sectors.** North and South agree with each other and with the truth, with a slight underestimate at large heights in one of them
* **Least dense sectors.** North and South are similar and both too high, by up to a factor of 1.5
* **Sectors of average density.** North and South differ widely. Their average is close to the truth
* The authors attribute the overestimate in the least dense sectors mostly to a scale height $h_z$ that is smaller than its equilibrium value
* The phase spiral, seen in the mean azimuthal velocity across the $z$–$v_z$ plane, is clear in a sector of low density and poorly defined in a dense one (Figure 2)

The authors estimate that the tilt term and the rotation curve term each change the result only at the level of about 1 M⊙/pc². They do not expect a treatment of azimuthal variation to remove the large differences between North and South.

## What the authors conclude

* Simple Jeans modelling should be reliable in the densest regions and can be badly biased in the least dense ones
* A large difference between North and South is a “smoking gun” of disequilibrium
* They suggest that the vertical and in-plane motions of stars are coupled where the density is low, which makes the equilibrium analysis fail there
* Methods that do not assume equilibrium are needed, especially for the outer disc. Methods that use the phase spiral should include the disc’s self-gravity

## Relevance to this project

The points below are this project’s reading, not claims of the paper.

* **Agreement can coexist with a large error.** In the least dense sectors, two nearly independent sets of stars give similar answers that are both wrong. The project asks the same question about two populations. The paper compares sides of the plane and does not split the stars into populations
* **Disagreement can coexist with a small error in the average.** This bears on [model 9](../study/comparisons.md), the average of the two sides. The paper does not tabulate the error that remains. From Figure 4, the average in the sectors of average density is off by up to about 15% at some heights
* **Local density is a variable to report.** [Stage plans](../study/stages.md) include reporting 3D results separately for underdense, average and overdense regions, because of this paper
* **Errors depend on height.** A single factor for each sector hides this. The project’s [error measures](../methods/estimators.md) use height windows
* **The estimator is close to the project’s.** Both use Jeans estimates. This paper adds tilt and rotation curve terms and fits a sech² density. See [the estimators page](../methods/estimators.md)
* **The coupling explanation is not tested.** The paper offers it as an interpretation. It does not separate coupling from a density profile or velocities that change with time
* **The disc is not the Milky Way near the Sun.** The authors say the results should not be compared quantitatively with Gaia data
* **No sampling or measurement tests.** There are no selection effects, measurement errors or false-alarm rates, and one disturbed snapshot
* **A possible source of 3D data.** The simulation is described by Laporte et al. (2018). The paper does not say whether the particle data are public

## Check before quoting

* **“A factor as large as 1.5”.** The conclusions give this for the least dense sectors. From Figure 4, the ratio is about 1.4 to 1.6 in one of them at some heights and smaller in the other
* **“Consistent” in the least dense sectors.** In the sector from −120° to −60°, North and South differ by about 20 M⊙/pc² near 0.6 kpc
* **“Close to the true value” at average density.** See the reading of Figure 4 above. Near 1 kpc the two sides can differ by a factor of about 2
* **Error bars.** The paper does not say how they were calculated, or how many stars each bin holds
* **Banik et al.** The introduction cites them for an uncertainty of order 20% with one tracer population. See [the summary of that paper](banik-widrow-dodelson-2017.md) for what its figures show
* **Typographical slips.** The text prints one sector as “60 < θ < 0” and another as “−180 < θ < 120”, and drops the minus sign from $h_z$ in one place
