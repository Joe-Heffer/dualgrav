# Büdenbender et al. (2015)

*The tilt of the velocity ellipsoid in the Milky Way disk.* A. Büdenbender, G. van de Ven and L. L. Watkins. MNRAS 452, 956–968. [doi:10.1093/mnras/stv1314](https://doi.org/10.1093/mnras/stv1314), [arXiv:1407.4808](https://arxiv.org/abs/1407.4808).

Summary written from the accepted arXiv preprint (`arXiv:1407.4808v2`, 19 June 2015). The numbers were checked against the published MNRAS version on 29 December 2026. The fitted densities differ between the two, and the published values are given here.

## In brief

The authors fit vertical Jeans models without tilt to two chemically selected groups of SDSS/SEGUE G dwarfs. The α-young group requires significant local dark matter, while the α-old group requires much less. They then measure the tilt of the velocity ellipsoid across seven abundance bins and find it is close to spherical alignment and similar across sub-samples. They conclude that radial and vertical motions cannot be decoupled, and defer tilted Jeans modelling to a later paper.

## Setup

* **Data.** 16,276 SDSS/SEGUE G dwarfs with USNO-B proper motions and photometric distances, selected within 7 to 9 kpc of the Galactic centre and 0.5 to 3.0 kpc from the plane (Section 2.1).
* **Assumptions.** Steady state, axisymmetry, zero mean radial and vertical velocities, $R_\odot = 8$ kpc and $v_\mathrm{LSR} = 220$ km/s (Sections 1 and 2.2).
* **Velocity moments.** A discrete Gaussian maximum-likelihood fit in each bin with MCMC sampling (`emcee`), allowing for a single-component halo contamination fraction $\epsilon$ ($\sigma_{R,\mathrm{halo}} = 157 \pm 10$ km/s, $\sigma_{z,\mathrm{halo}} = 75 \pm 8$ km/s; Section 2.3).
* **α-young:** $[\alpha/\mathrm{Fe}] < 0.2$ and $[\mathrm{Fe/H}] > -0.5$. Scale height $\zeta_\mathrm{tr} = 253 \pm 6$ pc (Section 3.2).
* **α-old:** $[\alpha/\mathrm{Fe}] > 0.3$ and $-1.2 < [\mathrm{Fe/H}] < -0.3$. Scale height $\zeta_\mathrm{tr} = 665 \pm 11$ pc (Section 3.2).
* **Jeans model.** Vertical Jeans equation with $\overline{v_R v_z} = 0$ (no tilt, Equation 11), exponential tracer density (Equation 13), and a fixed two-exponential baryon profile ($h_\mathrm{thin} = 300$ pc, $h_\mathrm{thick} = 900$ pc, $f = 0.12$; Section 3.1). Free parameters are $\rho_0$ and $\rho_\mathrm{dm}$, fitted by non-linear least squares to 10 equal-count height bins (Section 3.3).
* **Tilt sample.** Seven Voronoi bins in $[\alpha/\mathrm{Fe}]$ against $[\mathrm{Fe/H}]$, each split into height bins of roughly 500 stars (Table 1). Combined tilt measurements use about 1,500 stars per height bin (Table 2; note the Figure 5 caption says about 1,000).

## Results

No-tilt vertical Jeans fits (Section 3.3):

| Group | $\rho_0$ (M⊙/pc³) | $\rho_\mathrm{dm}$ (M⊙/pc³) |
|---|---|---|
| α-young | 0.05 ± 0.01 | 0.015 ± 0.003 |
| α-old | 0.10 ± 0.013 | 0.0056 ± 0.0026 |

* Each fit reproduces its own dispersion curve well, and fails to reproduce the other group’s curve (Figure 3, bottom right).
* Adding a metal-weak thick disc component to the potential does not remove the disagreement (Figure 7, right panel, gives $\rho_\mathrm{dm}$ without and with it as $0.015 \pm 0.003$ and $0.016 \pm 0.003$ M⊙/pc³ for α-young, and $0.006 \pm 0.002$ M⊙/pc³ both times for α-old).
* Changing the halo contamination model to the inner component of [Carollo et al. (2010)](https://arxiv.org/abs/0909.3019) leaves the contamination fractions and tilt angles unchanged within the errors (Figure 6).
* Across the seven abundance bins, $\sigma_R$ and $\sigma_z$ are roughly constant with height, and the tilt angle $\alpha_\mathrm{tilt}$ is consistent among bins at the same height (Section 4.1, Table 1, Figure 4).
* Combined across all G dwarfs, the paper fits (Equation 16, Table 2):
  $$\alpha_\mathrm{tilt} = (-0.90 \pm 0.04)\arctan(|z|/R_\odot) - (0.01 \pm 0.005)$$
* Measured $\langle v_R v_z\rangle$ in Table 1 and $\alpha_\mathrm{tilt}$ in Tables 1 and 2 are negative above the plane (ranging from $-4.70 \pm 2.00^\circ$ at 425 pc to $-18.20 \pm 2.60^\circ$ at 2,306 pc in Table 2).

## What the authors conclude

* The disagreement between α-young and α-old in the no-tilt Jeans models shows that radial and vertical motions cannot be decoupled near the Sun.
* The velocity ellipsoid points close to the Galactic centre, with tilt increasing with height and consistent across the seven chemical groups.
* Because the tilt is also non-zero for the α-young stars, the authors caution that their own α-young dark matter estimate in Section 3.3 is premature.
* Modelling with tilt is deferred to a forthcoming paper (Section 5).

## Relevance to this project

The points below are this project’s reading, not claims of the paper.

* **The abstract overstates what the paper tests.** The abstract states that the sub-samples yield consistent results ‘only when we allow the velocity ellipsoid in the disk to be tilted’. In the body, the paper runs Jeans models only *without* tilt, measures the tilt separately, and defers tilted Jeans modelling to future work. When [Sivertsson et al. (2018)](sivertsson-et-al-2018.md) later included tilt on the same binned data, the two groups still disagreed (0.46 and 0.73 GeV/cm³).
* **Sign of $\sigma_{Rz}$ and $\alpha_\mathrm{tilt}$.** Tables 1 and 2 and Equation 16 give negative values for $\langle v_R v_z\rangle$ and $\alpha_\mathrm{tilt}$ at positive $|z|$. In Section 3.3 of [Sivertsson et al. (2018)](sivertsson-et-al-2018.md), the authors state that the published $\sigma_{Rz}$ values have a sign error (negative for positive $z$) and reverse the sign.
* **No disequilibrium test.** The paper assumes a steady state and axisymmetry throughout, and treats non-zero mean radial and vertical motions as small enough to set to zero above 0.5 kpc (Section 2.2).
* **Different data format.** Table 1 publishes binned moments for the seven Voronoi bins, not for the two α-young and α-old groups plotted in Figure 3.

## Check before quoting

* **Sign in Equation 16.** Equation 16 has a leading minus sign, $\alpha_\mathrm{tilt} = (-0.90 \pm 0.04)\arctan(|z|/R_\odot) - (0.01 \pm 0.005)$, while the sentence right after it writes spherical alignment as $\alpha_\mathrm{tilt} = \arctan(|z|/R_\odot)$ with a plus sign.
* **Units in Table 1.** The column header for $\langle v_R v_z\rangle$ prints `(km s⁻¹)` instead of `(km² s⁻²)`.
* **Swapped labels in the Figure 3 caption.** The caption labels high $[\alpha/\mathrm{Fe}]$, low $[\mathrm{Fe/H}]$ as α-young and low $[\alpha/\mathrm{Fe}]$, high $[\mathrm{Fe/H}]$ as α-old. Section 3.2 and the plotted panels use the opposite (standard) definitions.
* **Preprint densities.** `arXiv:1407.4808v2`, Section 3.3, gives $\rho_\mathrm{dm} = 0.014 \pm 0.004$ (α-young) and $0.0024 \pm 0.0021$ M⊙/pc³ (α-old). Do not quote these. The published Section 3.3 agrees with its Figure 7.
* **Table 2 bin count.** Section 4.2 gives around 1,500 stars per height bin, while the Figure 5 caption says about 1,000.
* **Other items.** The sign in Equation 16, the units in Table 1, the Figure 3 caption labels and the bin count are the same in the published version.
