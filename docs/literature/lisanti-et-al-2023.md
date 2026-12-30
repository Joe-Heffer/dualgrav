# Lisanti et al., published in 2023

*A preference for cold dark matter over superfluid dark matter in local Milky Way data.* M. Lisanti, M. Moschella, N. J. Outmezguine and O. Slone. Physics of the Dark Universe 39, 101140. [doi:10.1016/j.dark.2022.101140](https://doi.org/10.1016/j.dark.2022.101140), [arXiv:1911.12365](https://arxiv.org/abs/1911.12365). First posted in 2019.

Summary written from `arXiv:1911.12365v2`, which the authors say matches the published version. The journal version was not compared.

## In brief

Superfluid dark matter acts like MOND inside galaxies. The paper finds that Milky Way data strongly prefer an ordinary halo. It then lowers the vertical acceleration by a fixed fraction to imitate disequilibrium. The halo still wins at 20% and 30%. The verdict reverses at 40%.

## Setup

* The method follows the authors’ [2019 paper](lisanti-et-al-2019.md), with the same three groups of SEGUE stars
* The rotation curve now has 26 points from 5 to 18 kpc
* The scale heights of the discs are free. The stellar scale height is constrained to 310 ± 50 pc
* The superfluid is static, and the disc is in a steady state
* The halo is a spherical generalised NFW profile

## Main result

* The Bayes factor is $\ln$BF ≈ 32 in favour of the halo
* $\chi^2$ is 77 for the halo and 144 for the superfluid, each with 68 degrees of freedom
* Fitting one group of stars at a time, or doubling the errors on the vertical data, always leaves $\ln$BF of about 12 or more

## How disequilibrium is treated

Appendix C puts the missing time term into the Jeans equation. It acts like a correction to the vertical acceleration, $\delta a_z = \partial_t(n\bar v_z)/n$. The authors say that its size is not known. They cite simulations with corrections of about 10% ([Banik et al. (2017)](banik-widrow-dodelson-2017.md)) and up to about 50% ([Haines et al. (2019)](haines-et-al-2019.md)).

**Test 1: a fixed fractional change.** The predicted acceleration is multiplied by $1 + \Delta$ at all heights and for all three groups. Only negative $\Delta$ is tried, because this helps the superfluid.

| $\Delta$ | $\ln$BF for the halo | $\chi^2$ halo | $\chi^2$ superfluid |
|---|---|---|---|
| 0 | 32 | 77 | 144 |
| −0.2 | 13 | 75 | 105 |
| −0.3 | 8 | 81 | 107 |
| −0.4 | −14 | 102 | 87 |

At −0.4 neither model fits well. At −0.3 and −0.4 the superfluid also needs an extreme acceleration scale and a minimum halo mass above about 5 × 10¹⁰ M⊙, which the authors call unphysical.

**Test 2: use only stars near the plane.** The correction should be smaller there.

| Highest star used (pc) | $\ln$BF for the halo |
|---|---|
| 900 | 23 |
| 800 | 17 |
| 700 | 9.2 |
| 600 | 1.7 |

They also estimate that ripples in density change the vertical force and the dispersion by less than about 5% each. They do not follow this further.

## What the authors conclude

The result is robust to corrections of ‘at least ∼ 30%’ to the vertical acceleration. They call the constant correction ‘an obvious oversimplification’, and say that a complete treatment is beyond the paper.

## Relevance to this project

The points below are this project’s reading, not claims of the paper.

* **This is the closest peer-reviewed work to Part B of [issue 226](https://github.com/Joe-Heffer/dualgrav/issues/226).** It already shows that a large enough shared error reverses the verdict. It places the change between 30% and 40%, for these data and this model
* **It does not give a rate.** No disturbed disc is simulated or analysed. The paper does not say how often a disturbance produces an error of that size, sign and shape
* **The sign matters.** Negative $\Delta$ means that a steady-state analysis gives too weak a pull. The large errors in [Haines et al. (2019)](haines-et-al-2019.md) are overestimates. Those would make a MOND-like force look better than it should, so they do not explain away the preference for a halo
* **The error is shared by all three groups.** Comparing populations could not reveal it. This is the kind of error that the main paper measures
* **Errors in real discs change with height** and can differ between populations. Neither is tested here

## Check before quoting

* **It tests superfluid dark matter, not MOND.** The superfluid adds its own gravity to the MOND-like force
* **‘Robust to 30%’** covers constant negative corrections only
* **The threshold depends on the data and the error model.** A [2026 preprint](https://doi.org/10.5281/zenodo.25651462) with other data finds that a shared error of about 11% is enough. See [prior work](../project/prior-work.md#dark-matter-against-mond-near-the-sun)
