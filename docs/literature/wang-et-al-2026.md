# Wang et al. (2026)

*Milky Way dynamics favor dark matter over modified gravity models.* Zheng-long Wang, Yue-Lin Sming Tsai, Lan Zhang, Yin Wu, Haining Li, Xiang-Xiang Xue, Hongsheng Zhao and Yi-Zhong Fan. Preprint, [arXiv:2605.10857](https://arxiv.org/abs/2605.10857).

Summary written from `arXiv:2605.10857v1` and its supplement. No published version was found on 30 December 2026.

## In brief

The paper combines a rotation curve with vertical potentials measured from the phase spiral. With visible matter that is less concentrated than usual, MOND cannot fit both. The authors report that MOND is disfavoured at more than 13σ. The vertical part does not assume a steady state. The rotation curve does.

## Data

* **Rotation curve.** 40,101 thin-disc red giants with APOGEE and Gaia data, from 6 to 27.5 kpc, in the direction away from the Galactic centre
* **Vertical potential.** 44 values from Gaia DR3 at nine radii from 7.8 to 11.0 kpc, and heights of about 0.28 to 1.06 kpc. The method is that of [Guo et al. (2024)](https://arxiv.org/abs/2310.10225)
* **Visible matter.** The stellar disc is flat inside about 7.4 kpc and exponential outside. The bulge, the gas and the shape of the disc are fixed. Only the local densities of the thin and thick discs are free, with tight priors

## Which steps assume a steady state

| Step | Steady state? | Allowance for error |
|---|---|---|
| Rotation curve, from the radial Jeans equation | Yes, and also symmetry about the axis. The tilt term is dropped | 5% to 20%, growing with radius, from a published simulation study, their reference 47 |
| Vertical potential, from where the spiral crosses the axes | No | At most about 5%, from Guo et al. |
| Forces in each model | Static potentials | None |

The vertical method has other assumptions. Vertical motion is separate from motion in the plane, and the disturbed stars have no gravity of their own. The paper says that it ‘does not capture the complex dynamical response arising from the self-gravity of the spiral structure itself’.

## Results

With both observational and systematic errors:

| Model | Reduced $\chi^2$ | $\Delta$BIC | Quoted significance |
|---|---|---|---|
| Einasto halo | 1.22 | 0 | 0 |
| NFW halo | 1.27 | 0.7 | 0.9σ |
| STVG | 1.58 | 24.0 | 4.2σ |
| MOND, RAR function | 3.90 | 199.2 | 13.3σ |
| MOND, simple function | 3.94 | 202.5 | 13.4σ |
| MOND, standard function | 4.21 | 223.5 | 14.5σ |

* Letting $a_0$ vary still leaves MOND at 13 to 14σ
* The modified gravity models match the vertical potential and miss the rotation curve. Figure 2 shows that they do much better on the rotation curve with an older exponential disc

## Relevance to this project

The points below are this project’s reading, not claims of the paper.

* **A steady-state vertical error is not the main risk here.** The method uses the disturbance itself. Part B of [issue 226](https://github.com/Joe-Heffer/dualgrav/issues/226), if it goes ahead with steady-state estimates, would not test this result directly
* **The vertical method has not been tested on a disc with self-gravity.** The 5% figure comes from a test-particle simulation. Guo et al. say that they cannot tell whether self-gravity makes the method fail
* **Errors are treated as independent.** Systematic errors are added to each point in quadrature. An error shared by all the points is not modelled
* **A rebuild finds a weaker result.** A [2026 preprint by Pyo](https://doi.org/10.5281/zenodo.25651462) frees the inner visible matter and gets a $\chi^2$ difference of 113. It falls to 68 with a shared error of 5% and 38 with 10%. It is 0.4 with no limits on visible matter. This preprint has not been peer reviewed, and this project has not checked the numbers

## Check before quoting

* **The σ values come from Bayes factors.** They convert the odds between two models into σ (equation S25). They are not the usual distance between a measurement and a prediction
* **‘Model-independent’.** The authors say this of the vertical potential. The assumptions above still apply
* **‘More than 13σ’** is for MOND with this visible matter. It depends strongly on the flat inner disc
