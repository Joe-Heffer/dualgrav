# Banik, Widrow and Dodelson (2017)

*Galactoseismology and the local density of dark matter.* MNRAS 464, 3775–3783. [doi:10.1093/mnras/stw2603](https://doi.org/10.1093/mnras/stw2603), [arXiv:1608.03338](https://arxiv.org/abs/1608.03338). Published online in 2016.

Summary written from the published MNRAS version. Values marked “about” were read by eye from figures. The arXiv source was used later to read values from the vector figures.

## In brief

A breathing mode barely changes the true vertical force. It can bias a steady-state estimate of that force by about 10%, because the tracer stars are out of equilibrium. Populations with different velocity dispersions can then give different answers, which would show that the steady-state model is wrong.

## Setup

* One dimension, plane-symmetric, with no observational errors or selection effects
* Potential: the Kuijken and Gilmore form, $\psi(z) = 2\pi G\Sigma_b(\sqrt{z^2+h^2} - h) + 2\pi G\rho_\text{DM}z^2$
* $\rho_\text{DM}$ = 0.0114 M⊙/pc³, $\Sigma_b$ = 48.4 M⊙/pc² and $h$ = 435 pc
* The halo is fixed. A stellar disc of 400,000 sheet particles moves in its own gravity
* Tracers are isothermal populations of 100,000 particles each, which add no gravity. The main ones have $\sigma$ = 20, 35 and 50 km/s. A wider set runs from 20 to 55 km/s in steps of 5
* The disc and tracers start with a perturbation $f_1 = \epsilon\,(df_0/d\ln E)\cos(2\theta-\gamma)$, with $\epsilon$ = 0.2 and $\gamma = \pi/2$. Here $E$ is vertical energy and $\theta$ is orbital phase. The initial $\langle zv\rangle$ is not zero, while $\langle z^2\rangle$ and $\langle v^2\rangle$ have their equilibrium values
* Each population is fitted separately. The fit is a likelihood for a steady isothermal distribution, with free $\rho_\text{DM}$, $\Sigma_b$, $h$ and $\sigma$, sampled with `emcee`

## Results

$K_{1.1}$ is the size of the vertical force 1.1 kpc from the plane.

* The true $K_{1.1}$ oscillates by about 1% or less (Figure 4)
* The oscillations damp by phase mixing, fastest in the coldest population. Their period and phase differ between populations (Figure 3)
* At 150 Myr, the 35 km/s population overestimates $K_{1.1}$ by about 10%. The authors call this a 5σ error with 100,000 stars
* In the same fit, $\rho_\text{DM}$, $\Sigma_b$ and $h$ are much further from the truth than the force is. The three are strongly correlated (Figure 5)
* Across eight populations and the four snapshots after the start, $K_{1.1}$ errors run from about 11% low to 12% high (Figure 11)
* The spread of $K_{1.1}$ between populations is typically about 5%. It is more than 10% at 200 Myr
* At 150 Myr all eight populations are high. At 100 Myr all are low. At 200 Myr the cold ones are high and the hot ones low
* 43 abundance-selected populations from Bovy and Rix (2013) show no clear trend of $K_{1.1}$ with $\sigma$. Their uncertainties are 10 to 20%

The authors also show a simpler case analytically. In a uniform-density potential, with a small oscillation of its strength, the fractional error in density is $-2\epsilon\cos\gamma$ to first order.

## What the authors conclude

* One population can give a force that is wrong by 10% or more. This means about 25% in the local dark matter density
* Disagreement between populations shows that the steady-state model is wrong
* Agreement between populations means that “we can be confident” in the model and its results

## Relevance to this project

This paper proposed the test that the project examines. The points below are this project’s reading, not claims of the paper.

* **Agreement does not bound the error well.** At 150 Myr, three populations agree with each other far better than with the truth. The third conclusion above is not shown by the simulations. It is close to the question this project asks
* **Few cases.** There is one disturbance, one amplitude and four later snapshots. There are no false-alarm rates, selection effects or measurement errors
* **The populations may start from a common distorted energy.** For an isothermal tracer, $f_0 + f_1 \approx f_0\left(E\,[1+\epsilon\cos(2\theta-\gamma)]\right)$ to first order in $\epsilon E/\sigma^2$. The [theory page](../project/theory.md#what-a-second-population-adds) argues that pointwise estimates are then identical for all populations. If so, the differences here come from velocity weighting, the fitted model and the higher-order terms. The approximation is poor where $\epsilon E/\sigma^2$ is near 1, and the paper does not say how particles were drawn. This needs testing. In the [repeat of the simulation](../results/toy-models.md#repeating-banik-et-al), $f_0 + f_1$ is negative at some phases for high energies, so it had to be cut off at zero
* **The estimator differs.** The paper fits a parametric model. The project mainly uses the [Jeans and least-squares estimators](../methods/estimators.md). The sizes of the errors and differences need not carry over
* **The model differs from [model 2](../methods/toy-models.md#model-2-self-gravity).** Here a separate disc supplies the gravity and the tracers are massless. In model 2 the two populations supply the disc’s gravity. The paper’s disturbance is also not a velocity kick
* **Reproduction.** A [repeat of the simulation](../results/toy-models.md#repeating-banik-et-al) reproduces only part of Figures 3, 9 and 11. The paper does not give the particle code’s timestep or how the fits handled the range in $z$

## Check before quoting

* **ε = 0.2.** The oscillations in Figure 3 are 5 to 9%, where this strength should give about 20%. The [repeat](../results/toy-models.md#repeating-banik-et-al) needs ε of about 0.05 to match
* **The moments in section 2.2.** The signs of $\epsilon\cos\gamma$ in $\langle v^2\rangle$ and $\langle z^2\rangle$ are opposite to what the paper’s own $f_1$ gives. The error of $-2\epsilon\cos\gamma$ quoted above then changes sign too
* **“20 per cent” from the truth.** Section 4 says that the three fits at 150 Myr differ from the truth by 20% and from each other by about 5%. Neither figure holds at all heights. In Figure 9, all three are about 10% high at 1 to 2 kpc. All three are low near 200 pc, by about 10 to 20%, with the 20 km/s fit worst
* **The 5% difference depends on height.** In the lower panel of Figure 9, the 50 and 20 km/s fits differ by about 15% near 200 pc, and by more closer to the plane
* **“A factor of 2” in dark matter density.** Section 3 says this of the 35 km/s fit. Figure 5 shows about 0.0075 against 0.0114 M⊙/pc³, a factor of about 1.5
* **Figure 5 caption.** It swaps the colours. The legend and text show that blue is unperturbed and orange is perturbed
* **25% in dark matter density.** This converts a 10% force error using a halo share of 36% at 1.1 kpc. It is not the error of the fitted $\rho_\text{DM}$
