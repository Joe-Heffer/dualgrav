# Lisanti et al. (2019)

*Testing dark matter and modifications to gravity using local Milky Way observables.* M. Lisanti, M. Moschella, N. J. Outmezguine and O. Slone. Phys. Rev. D 100, 083009. [doi:10.1103/PhysRevD.100.083009](https://doi.org/10.1103/PhysRevD.100.083009), [arXiv:1812.08169](https://arxiv.org/abs/1812.08169).

Summary written from `arXiv:1812.08169v2`, which the authors say is updated to the journal version. The journal version was not compared.

## In brief

A dark halo mostly strengthens the pull towards the Galactic centre. A MOND-like force strengthens the radial and vertical pulls by the same factor. Data near the Sun need a stronger radial pull and little extra vertical pull, so they fit a halo better. The preference is ‘positive, but not strong’ in the most general case. It is stronger for named MOND functions.

## Data

* **Vertical motion.** Star counts and vertical velocity dispersions of three abundance groups from [Zhang et al. (2013)](https://arxiv.org/abs/1209.0256). These are 9,000 K dwarfs from SEGUE, at heights of 300 to 1,200 pc
* **Rotation.** Speed 229 ± 12 km/s and slope −1.7 ± 0.47 km/s/kpc at the Sun only. A systematic error of about 5% dominates the error on the speed
* **Surface densities within 1.1 kpc of the plane.** Stars 31.2 ± 1.6 and gas 12.6 ± 1.6 M⊙/pc², from counts and not from dynamics

## Visible matter

| Part | Form | Treatment |
|---|---|---|
| Stellar disc | One double exponential for thin and thick discs | Mass and scale length free, scale height fixed at 300 pc |
| Gas disc | Double exponential | Mass free, height fixed at 130 pc, scale length twice that of the stars |
| Bulge | Hernquist profile | Mass free, scale radius fixed at 600 pc |

The model comparison adds two measurements. The scale length is 2.6 ± 0.5 kpc, and the bulge mass is 1.50 ± 0.38 or 0.62 ± 0.31 × 10¹⁰ M⊙.

## Models

* **Halo:** spherical, with a generalised NFW profile. The inner slope and density are free
* **MOND-like:** $a = (\nu_0 + \nu_1 a_N)\,a_N$, where $a_N$ is the Newtonian pull of the visible matter. This stands for any smooth function near the Sun. The RAR, simple and standard functions are also tested
* The three groups of stars share one potential. Their dispersions come from a vertical Jeans equation with no tilt term and no change with time

## Results

$\Delta$BIC is positive when the data favour the halo.

| MOND-like model | $\Delta$BIC |
|---|---|
| General, $\nu > 1$ | 4.1 (4.5 with the smaller bulge) |
| General, $\nu > 1.3$ | 7.5 |
| Standard function | 4.8 |
| Simple function | 9.6 |
| RAR function | 10.4 |

* The general model fits by making $\nu$ close to 1. It then needs a short disc or a heavy bulge to explain the rotation
* Changing the fixed parameters gives $\Delta$BIC of 2.9 to 4.6. The lowest value is for a stellar scale height of 600 pc
* The local dark matter density is 0.29 ± 0.06 GeV/cm³

## Allowance for error in the vertical pull

* The authors name the steady state as ‘an important assumption’. They cite [Banik et al. (2017)](banik-widrow-dodelson-2017.md) for changes of order 10% to the vertical force
* The only related test doubles the errors on the star counts and dispersions. $\Delta$BIC falls from 4.1 to 3.1
* This makes the errors larger but keeps them independent. It does not test an error that moves all the points the same way
* There is no separate allowance for tilt, which the paper calls negligible. No simulation is used

## Relevance to this project

The points below are this project’s reading, not claims of the paper.

* **It sets the size of the target.** The preference in the general case is small, so a modest shared error could matter. The paper does not measure how large it must be. The [2023 paper](lisanti-et-al-2023.md) does this for a related model
* **Three populations are fitted together.** The paper does not report whether they agree with each other, or fit them one at a time. The 2023 paper does fit them one at a time

## Check before quoting

* **‘Strongly favours dark matter’.** Later papers say this. The paper says it only for specific functions, and not for the general case
* **$\nu_0 = 1.44$ is not the strength of the boost.** It is one coefficient. The boost is $\nu_0 + \nu_1 a_N$, and the text gives a median of 1.1
* **Units.** The text prints the dark matter density in GeV cm⁻², and one caption gives bulge masses without the factor of 10¹⁰
