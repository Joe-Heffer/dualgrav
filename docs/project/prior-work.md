# Prior work

The idea of comparing populations is not new. This page covers what others have found. What remains to be done is listed under [what this project would add](question.md#what-this-project-would-add). [Summaries](../literature/README.md) of the key papers are separate pages.

!!! warning "Check figures before quoting them"

    Many figures from the literature came from automated extraction. Check them against the papers first.

## Comparing populations

* **Oort (1932)** ([summary](../literature/oort-1932.md)) measured the force separately from groups of stars with different luminosities, and took their agreement as support for the result. The groups were not independent, and he did not test how much error the agreement would miss.
* **Bovy and Rix (2013)**, ApJ 779, 115, and
  **Zhang et al. (2013)** ([arXiv:1209.0256](https://arxiv.org/abs/1209.0256)) had already used several populations to measure gravity. Bovy and Rix treated 43 abundance-selected populations as separate tracers. Zhang et al. fitted three abundance groups with one shared potential.
* **Banik, Widrow and Dodelson (2017)** ([doi:10.1093/mnras/stw2603](https://doi.org/10.1093/mnras/stw2603)) proposed using disagreement between populations to reveal disequilibrium. They simulated a self-gravitating disc in one dimension with a breathing mode, and fitted each tracer population separately.
    * At one snapshot, three populations gave forces that agreed to about 5% at 1.1 kpc, while all three were about 10% too high.
    * The paper’s text puts the error at 20%. Its Figure 9 shows errors that large only near 200 pc, in the coldest population, where the three differ by about 15%. These values were read by eye.
    * Across eight populations, the inferred force typically varied by about 5%, and by more than 10% in one snapshot.
    * They re-examined 43 abundance-selected populations from Bovy and Rix (2013). The results were consistent with no trend, with uncertainties of 10 to 20%.
    * They suggest that agreement between tracers would show the answer is robust. In their own example the error at 1.1 kpc is larger than the difference, so this needs testing.
* **Sivertsson et al. (2018)** ([arXiv:1708.07836](https://arxiv.org/abs/1708.07836)) found inconsistent dark matter densities from α-young and α-old stars when tilt of the velocity ellipsoid was included: 0.46 and 0.73 GeV/cm³. Without tilt, the values were 0.48 and 0.46. They estimate that the rotation curve term is small near the plane. They discuss disequilibrium, distance errors and contamination without testing them.
* **Schutz et al. (2018)** ([arXiv:1711.03103](https://arxiv.org/abs/1711.03103)) made the earliest deliberate use of the test on real data found so far. They cite Banik et al. and fit A, F and early G stars separately.
    * The dark matter densities were 0.038 (+0.012/−0.015), 0.019 (+0.012/−0.011) and 0.004 (+0.010/−0.004) M⊙/pc³.
    * They call this broad agreement, because the three are consistent within about 1 to 2$\sigma$.
    * The central values differ by almost a factor of ten. With errors this large and no calibration, passing the check says little about the true error.
* **Cheng et al. (2024)** ([arXiv:2309.17405](https://arxiv.org/abs/2309.17405)) found different surface densities from chemically selected thin and thick disc stars. Changing the density law and the dispersion fit did not explain it. They found no significant change with Galactic longitude. They discuss disequilibrium only qualitatively.
    * Their main equation already includes the coupling between radial and vertical motion (tilt). They then tried an integral form of the equations, also with tilt. This reversed which disc gave a dark matter density near the usual value. The reversal came with the change of method, so it does not show the effect of tilt.
    * The integral form gave dark matter densities of 0.0158 ± 0.0011 (thin) and 0.0013 ± 0.0009 M⊙/pc³ (thick). Taken as independent Gaussian errors, these differ by about $10\sigma$. Do not quote that as the significance of the disagreement. The quoted errors are far smaller than the change between methods, so they do not cover the choice of method.
* **Donlon, Widrow and Chakrabarti (2026)** call disequilibrium an ‘entirely plausible’ explanation for the Cheng result.

### A cold and hot comparison in density

**Li and Widrow (2021)** ([arXiv:2101.07080](https://arxiv.org/abs/2101.07080)) split Gaia giants by the size of their radial motion. The two halves gave midplane densities of 0.094 ($\sigma_z$ = 12.0 km/s) and 0.058 M⊙/pc³ (15.1 km/s). They blame coupling between radial and vertical motion, so a cold and hot disagreement need not mean disequilibrium.

The accelerations are much closer. Calculated from their central values, the two halves agree within about 5% from 400 to 1,000 pc, but differ by 24% at 200 pc. The uncertainty on this comparison is not known, because the paper does not give the correlations between its fitted values.

**Do not rely on this agreement yet.** Li and Widrow (2022) ([arXiv:2207.03516](https://arxiv.org/abs/2207.03516)) say that the vertical forces from the two halves differed by 10 to 30%, and blame the one-dimensional approximation. The passage read does not give the heights. The fitted parameter samples are needed to settle this.

### Other comparisons

* [arXiv:1407.4808](https://arxiv.org/abs/1407.4808): Büdenbender et al. (2015). [Summary](../literature/budenbender-et-al-2015.md) from `arXiv:1407.4808v2`, checked against the published version. Finds inconsistent dark matter densities from α-young (0.015 ± 0.003 M⊙/pc³) and α-old (0.0056 ± 0.0026 M⊙/pc³) stars in vertical Jeans fits without tilt. Despite the abstract’s wording, the paper does not run a Jeans fit with tilt included
* [arXiv:2401.04571](https://arxiv.org/abs/2401.04571): Widmark and Naik (2024). Four samples split by magnitude agree well overall. The authors expect the hotter sample to suffer more from disequilibrium
* [arXiv:2205.01129](https://arxiv.org/abs/2205.01129): Buckley et al. (2022). Suggests comparing tracer subpopulations to measure disequilibrium
* [arXiv:1808.05603](https://arxiv.org/abs/1808.05603): Buch et al. (2019). Compares A, F and G stars

## Bias in disturbed galaxies

* **Chequers et al. (2018)** simulated a 3D disc with separate thin and thick components, with and without dark matter subhaloes. Bending waves were much weaker in the thick disc. They say that a different response to breathing waves could bias estimates of vertical force, citing Banik et al., but do not calculate the bias.
* **Widmark et al. (2021, sub-regions)** fitted 120 Gaia samples from 40 areas near the Sun, assuming a steady state. Almost all gave a potential that is too steep within about 60 pc of the plane. The authors favour a time-varying structure that affects all samples in the same way, possibly a breathing mode. This suggests shared error in real data. The samples are regions and height ranges, not stellar populations, and the true answer is unknown. Some areas also differ from each other by more than the statistical errors.
* **Sivertsson et al. (2022)** tested steady-state methods on two simulated galaxies. They mention comparing tracer populations as a way to estimate the time-dependent term, but do not try it.
* **Haines et al. (2019)** compared the two sides of the plane in a simulated disturbed disc. At average density the sides disagree, but their average is close to the truth. In underdense regions both sides agree and are too high, by up to a factor of 1.5. They give no table of the remaining error, and do not compare populations.
* **Donlon, Chakrabarti and D’Onghia (2026)** found that steady-state modelling overestimates dark matter in a simulated disturbed disc, by a median of about 51% in underdense regions. They do not compare tracer populations.

## Fitting a disequilibrium term

**Kipper et al. (2021)** fitted the acceleration field and a non-stationary term together, using 525,264 Gaia DR2 stars within about 0.5 kpc of the Sun. This is a partial precedent for item 4 [in the list of what this project would add](question.md#what-this-project-would-add).

* The term lets the number of stars along each orbit change with time. Its strength depends on angular momentum, through a fixed form with three parameters. The potential is static.
* They report that the disturbance is carried mainly by stars with high angular momentum. In every fit in their Table 2, the strength of the term is within about 1.5 times its quoted error of zero.
* Allowing for the term changed the radial acceleration by about 2%.
* Table 2 also lists a vertical acceleration and its gradient. The paper does not discuss them, turn them into a density or compare them with a steady-state fit.
* They tested the method on a simulated galaxy. They treat all stars as one sample, and do not compare accelerations between populations.

## Tests on one population

* **An et al. (2021)** proposed that residuals which vary with velocity at one place would reveal disequilibrium. They tested their method only on steady mocks.
* **ClearPotential (2025)** measures the spread of the steady-state residual over velocity, and applies it to Gaia DR3. The authors say larger values may come from dust. They do not calibrate it against a known acceleration error, or compare populations.

## Dark matter against MOND near the Sun

A halo and MOND can give similar rotation curves but different vertical pulls. These papers compare the two near the Sun. They bear on a possible follow-up ([issue 226](https://github.com/Joe-Heffer/dualgrav/issues/226)), which is not part of the main paper.

* **Lisanti et al. (2019)** ([summary](../literature/lisanti-et-al-2019.md)) found a ‘positive, but not strong’ preference for a halo over a general MOND-like force, and a stronger one over named functions. The analysis assumes a steady state. Doubling the errors on the vertical data weakened the preference slightly.
* **Lisanti et al., posted in 2019 and published in 2023** ([summary](../literature/lisanti-et-al-2023.md)) compared a halo with superfluid dark matter, which acts like MOND in galaxies. They imitated disequilibrium by lowering the vertical acceleration by the same fraction everywhere. The halo still won at 30%. The verdict reversed at 40%. They did not use a disturbed simulation.
* **Syaifudin et al. (2024)** ([summary](../literature/syaifudin-et-al-2024.md)) found no preference from stars within 200 pc of the plane. Their groups of stars gave different dark matter densities. They blame disequilibrium but do not test it.
* **Wang et al. (2026)** ([summary](../literature/wang-et-al-2026.md)) report that MOND is disfavoured at more than 13σ. Their vertical data come from the phase spiral, without assuming a steady state. The method ignores the spiral’s own gravity.
* **Pyo (2026)** ([doi:10.5281/zenodo.25651462](https://doi.org/10.5281/zenodo.25651462)) is a preprint without peer review, made with the help of language models. The results, the discussion and Supplementary Notes 3 and 6 were read. Its numbers have not been checked.
    * It compares a halo with QUMOND, a form of MOND, and finds that the verdict depends on the limits set on visible matter. The vertical force in QUMOND is 1.19 to 1.24 times that in the halo model.
    * If the published forces were all too low by 11%, no preference would be left. If a 7% shared error is also allowed for, this becomes 21%.
    * It also tested two ways to measure the vertical force on mock discs, some of them disturbed. One failed its limits in 1 of 22 cases and the other in 4 of 20, all with strong disturbances. The checks for a bad result did not reliably find these failures.
    * It estimates how often a single force measurement with a 5% error would favour the true model by more than 20 to 1. This is 93% with normal limits on visible matter, and 25 to 31% with none. These rates are for random error, not for disturbed discs.
    * For disturbed discs it gives the accuracy of the force, but not how often the verdict is wrong.
* **Loebman et al. (2014)** ([arXiv:1408.5388](https://arxiv.org/abs/1408.5388)) is an earlier test with halo stars. They tried the Jeans equations on one simulated galaxy that is not in a steady state, and put the bias below 10%. They then rejected several MOND models. They did not compare the two theories on the simulation. Only the relevant passages were read.

**The gap.** The size of shared error that reverses the verdict has been estimated, at 30 to 40% in one analysis and about 11 to 21% in another. No paper found has measured how often a disturbed disc produces such an error, and so how often the verdict between a halo and MOND would be wrong.

## Methods that use the phase spiral

These methods infer the vertical potential from the shape of the spiral in height and vertical velocity, without assuming a steady state.

* **Widmark et al. (2021, Paper I)** recovered the potential at 400 to 500 pc within 5% in the main runs of self-gravitating 1D simulations, and within 6 to 10% where the spiral was less visible.
* **Widmark et al. (2022, Paper IV)** recovered the potential at 1 kpc to about 7% in a 3D N-body simulation, with no sign of overall bias. The 44 samples were chosen by eye for clean spirals.
* **Asano and Antoja (2026)** and **Tavangar et al. (2026)** found that self-gravity delays winding. They tested the age of the spiral. They did not test the potential.

## Orbital Torus Imaging

Orbital Torus Imaging (OTI) infers acceleration from the pattern of mean abundance in position and velocity. It assumes a steady state.

* **Horta et al. (2024)** applied it to vertical motion and found a local dark matter density of 0.011 ± 0.002 M⊙/pc³. They computed profiles for six abundance ratios, but gave no numerical comparison between them. They saw a spiral in some residuals and set it aside as small.
* **Price-Whelan et al. (2025)** set out the general vertical model.
* **Oeur et al. (2025)** tested it on one simulated galaxy with no current satellite interaction. The acceleration was within $1\sigma$ in 12 of 16 volumes, with a median difference of about 14 to 15%. Volumes with older stars and larger scale heights did worse. The authors blame coupling between radial and vertical motion. They compared volumes, and did not split the stars within a volume.
* **Horta et al. (2026)** applied the method to the rotation curve.

## Methods that avoid the spatial selection function

The project keeps modelling selection, for the reasons below.

* **Kalda and Green (2512.02115)** learn velocities at each position, p(v|x), so a purely spatial selection function drops out. The true density becomes an extra unknown. The method was tested on one steady, isotropic mock.
* **It needs velocity distributions that are not Gaussian.** For a Gaussian population with constant dispersion, any acceleration can be matched by some density.
* **Das et al. (2026)** found that the velocity shape carries about 1% of the constraint on dark matter density in 1D mocks, and star counts more than 96%.
* **Bovy et al. (2012)** found that the dispersion of single-abundance groups changes by only 0.3 ± 0.2 km/s/kpc with height. In a simple steady model, that implies distributions very close to Gaussian, so the conditional method looks unsuitable for them.
* No paper found applies p(v|x) to separate populations.

## Vertical motion by population

* **Ghosh et al. (2022)** (`arXiv:2009.02343v2`, Section 5.3, Figure 18; checked against MNRAS 511, 784) give the only breathing gradients by age found so far. In the one spatial box chosen to maximise the signal in Gaia DR2 with [Sanders and Das (2018)](https://arxiv.org/abs/1806.02324) ages ($x \in [7.6, 8.1]$ kpc, $y \in [0.9, 1.4]$ kpc, with $\Delta F(J_R) = 0.1$), the fitted slopes of $\langle v_z\rangle$ against $z$ are −1.61 ± 0.06 (young, 1–4.85 Gyr), −2.28 ± 0.36 (intermediate, 4.85–7.1 Gyr) and −1.02 ± 0.20 km/s/kpc (old, 7.1–12.6 Gyr). The negative sign means a compressing mode. The Section 5.3 text quotes ±0.25 km/s/kpc for the intermediate group, but Figure 18 prints ±0.3567, which matches the paper’s stated 1.8σ difference from the young group. Monte Carlo astrometric error propagation gives 14%, 16% and 17% slope uncertainties (Figure 19). The paper’s check dropping $|z| = 1.5$ kpc prints −1.5 ± 0.04 km/s/kpc for the old group, which appears to be a typo given the full fit.
* **Ding et al. (2021)** (`arXiv:2106.04158v1`, Section 3.1.2, Figures 9 and 11) report $|V_\mathrm{breath}| \sim 5$ km/s at $|Z| \sim 1$ kpc for $8 < R < 10$ kpc (and 0–2 km/s for $10 < R < 15$ kpc) in LAMOST DR8 K giants with Gaia EDR3 proper motions, using $V_\mathrm{breath} = (\langle V_Z\rangle_\mathrm{North} - \langle V_Z\rangle_\mathrm{South})/2$. The vertical gradient decreases from about 3.7 km/s/kpc ($9 < R < 10$ kpc) to 1.4 km/s/kpc ($13 < R < 15$ kpc). Differences with [Fe/H] are only evident near the Sun, where $|V_\mathrm{breath}|$ rises with [Fe/H]; further out the amplitudes are nearly consistent across metallicity bins.
* **Zhou et al. (2026)** find that stars of 2 to 6 Gyr move upwards about 1.5 ± 0.5 km/s faster than younger stars at 9 to 12 kpc. This averages both sides of the plane, so it is not a measure of breathing.
* No study found uses these differences to test or correct vertical acceleration. The search screened mostly on titles.

## Limits of the searches

An early automated search with Elicit missed the Banik, Sivertsson and Cheng papers. Its three sources compare sky regions, simulated halo tracers, and streams with pulsars. None compares accelerations from separate stellar populations in the Milky Way.

A later novelty search traced the papers citing Banik et al., Sivertsson et al. (2018), Cheng et al., Horta et al. (2024) and Price-Whelan et al. (2025), 216 in all. It did not use NASA ADS, about 100 papers were checked by title and keyword only, and none was read in full.

A third search, in December 2026, looked for later work on the Banik test. It found 48 papers citing Banik et al. in INSPIRE, Semantic Scholar and OpenAlex, and saw the citing sentence for 42. It found no repeat of the test in a 3D disc, and no measurement of how disagreement relates to true error. A follow-up check on 28 December 2026 completed the NASA ADS / SciXplorer and OpenAlex exports manually: all 39 ADS citations for Banik (`2017MNRAS.464.3775B`) are already in the 48-paper list, and Cheng (`2024MNRAS.527..959C`) has 12 citations in ADS and 14 in the OpenAlex export (15 distinct in total, adding Donlon et al. 2026, Pyo 2026 and Benaissa 2026 beyond ADS, while Franco et al. 2025 is ADS-only). On the same date, OpenAlex reported 45 citations for Banik (unchanged), 15 for Cheng (up from 13) and 127 for Sivertsson (up from 120) before hitting HTTP 429; INSPIRE-HEP remained at 26 for Banik and 5 for Cheng. Most of the reading was done by AI agents, and most papers were read only in part. The [report](../evaluations/population-disagreement/report.md) and [list of citing papers](../evaluations/population-disagreement/citing-papers.md) are in this repository.

OpenAlex lists eight papers citing Kipper et al. (2021). Going by titles, and abstracts for six, none compares accelerations between populations. INSPIRE has no record of the paper, and Semantic Scholar refused the request, so this trace is incomplete.

A fourth search, on 30 December 2026, traced papers citing the first four in [Dark matter against MOND near the Sun](#dark-matter-against-mond-near-the-sun).

* INSPIRE gave 15, 38 and 1 papers for the superfluid paper, Lisanti et al. (2019) and Syaifudin et al. It has no record of Wang et al.
* OpenAlex gave 12, 41, 3 and 12, with Wang et al. last. It reports one more for Lisanti et al. (2019) and for Wang et al. than it lists
* Semantic Scholar gave 3, 20, 1 and 3, which is incomplete. OpenCitations gave 3, 28 and 1, and was not asked about Wang et al.
* NASA ADS was not searched, because it needs an account key. Google Scholar was not tried
* Together these make 76 records, with some duplicates. Four have no title. The full text of 16 was searched by keyword, and the parts of Pyo (2026) listed above were read. Most of the rest were judged by title, and some by abstract
* The text of one citing preprint could not be downloaded ([doi:10.5281/zenodo.24753901](https://doi.org/10.5281/zenodo.24753901)). Its abstract describes no disturbed disc
* Searches of arXiv, OpenAlex and the web, and of papers citing Haines et al. (2019), Banik et al. and Sivertsson et al. (2022) that mention MOND, added no measurement of the rate

## Further reading

Papers that bear on the project and are not discussed above. Some repeat a name from the text with a link to it.

### Vertical motion by population

* [arXiv:2106.04158](https://arxiv.org/abs/2106.04158): Ding et al. (2021). Bending and breathing by metallicity in LAMOST giants
* [arXiv:2610.38235](https://arxiv.org/abs/2610.38235): Zhou et al. (2026). Mean vertical velocity by age in the warp
* [arXiv:1804.09380](https://arxiv.org/abs/1804.09380): Katz et al. (2018). Breathing of giants mostly below 1 km/s within 800 pc of the plane
* [arXiv:2504.18014](https://arxiv.org/abs/2504.18014): Sun et al. (2025). Thin and thick disc dispersions of 19.2 and 37.0 km/s
* [arXiv:2010.04165](https://arxiv.org/abs/2010.04165): Bennett and Bovy (2021). In a model without self-gravity, the mean velocity signal weakens as dispersion rises

### Avoiding the selection function

* [arXiv:2512.02115](https://arxiv.org/abs/2512.02115): Kalda and Green (2026), ApJL 1002, L47. Conditional Deep Potential
* [arXiv:1202.2819](https://arxiv.org/abs/1202.2819): Bovy et al. (2012). Vertical dispersion of single-abundance groups hardly changes with height
* [arXiv:2608.27373](https://arxiv.org/abs/2608.27373): Djurić and Schönrich (2026). Theory predicting that heated populations are not isothermal
* [arXiv:2612.05093](https://arxiv.org/abs/2612.05093): Gaia DR4 radial velocities, with their limits and quality flags
* [arXiv:2609.09011](https://arxiv.org/abs/2609.09011): Das et al. (2026). How much velocity shape and star counts each contribute
* [arXiv:2206.05902](https://arxiv.org/abs/2206.05902): Katz et al. (2023). Gaia DR3 radial velocities, with their errors and limits

### Disequilibrium and bias

* [arXiv:1903.00607](https://arxiv.org/abs/1903.00607): Haines et al. (2019). Bias in a simulated disc after a dwarf galaxy passes, on each side of the plane
* [arXiv:2201.01822](https://arxiv.org/abs/2201.01822): Sivertsson et al. (2022). Steady-state methods tested on a wobbling disc
* [arXiv:2606.31042](https://arxiv.org/abs/2606.31042): Donlon, Chakrabarti and D’Onghia (2026). Direct accelerations compared with steady-state modelling
* [arXiv:2009.02343](https://arxiv.org/abs/2009.02343): Ghosh et al. (2022). Breathing motions by age in one simulation and Gaia DR2. The oldest stars breathe least, and the authors favour spiral arms as the driver
* [arXiv:2112.07657](https://arxiv.org/abs/2112.07657): Naik et al. (2022). Learning accelerations in the solar neighbourhood with flows. In a mock with 10% of stars kicked, errors fell from about 10% to 5% at 200 Myr and were gone by 500 Myr. The potential was fixed
* [arXiv:2011.02490](https://arxiv.org/abs/2011.02490): Widmark, de Salas and Monari (2021). Almost all of 120 samples, from 40 areas near the Sun, give a potential that is too steep close to the plane. The authors favour a time-varying structure such as a breathing mode. Some areas also disagree with each other
* [arXiv:2106.07076](https://arxiv.org/abs/2106.07076): Kipper et al. (2021). A fit of the local acceleration field with a non-stationary term that depends on angular momentum
* [arXiv:1805.12449](https://arxiv.org/abs/1805.12449): Chequers, Widrow and Darling (2018). Bending waves in a 3D simulation with thin and thick discs
* [arXiv:2009.04495](https://arxiv.org/abs/2009.04495): Salomon et al. (2020). Dark matter density of about 0.013 M⊙/pc³ north of the plane and 0.010 south. They report the sides separately and treat the north as less reliable
* [arXiv:2212.11987](https://arxiv.org/abs/2212.11987): the phase spiral in Gaia DR3, with estimates of its age

### Uniqueness

* [arXiv:2106.05981](https://arxiv.org/abs/2106.05981): An et al. (2021). When a distribution fixes the potential, and the bias from disequilibrium. Section 2 states that if $\partial f/\partial t$ is unknown, the system for one population is under-constrained without further assumptions on $\nabla\Phi$ or $\partial f/\partial t$
* [arXiv:2205.02244](https://arxiv.org/abs/2205.02244): Green, Ting and Kamdar (2023). A rank argument for one population, and metallicity suggested as an extra dimension
* Amirov, A. Kh. (2001), *Integral Geometry and Inverse Problems for Kinetic Equations* (VSP, Utrecht; reprinted De Gruyter 2014; ISBN `90-6764-352-1`, reprint ISBN `978-3-11-035469-0`, eISBN `978-3-11-094094-7`, [doi:10.1515/9783110940947](https://doi.org/10.1515/9783110940947), Zbl `1040.53001`). Not openly accessible; not read in full. The book abstract and papers citing it (e.g. Amirov, Gölgeleyen and Rahmanova 2009; Hasdemir, Gölgeleyen and Kaytmaz 2026) indicate that the Anikonov–Amirov method (*Dokl. Akad. Nauk SSSR* 272, 1292–1293, 1983) studies integral geometry problems and inverse problems for linear kinetic equations with a given Hamiltonian and an unknown source $\lambda(x, p)$ constrained by a differential condition such as $\hat{A}\lambda = 0$, using boundary data. Chapter 2 §2.6 (‘The Vlasov system’, pp. 89–98) has not been read and still needs direct reading before claiming novelty for the [uniqueness proof](../methods/uniqueness.md)
* Anikonov, Yu. E., Abasheeva, N. L., Ayupova, N. B., Kozhanov, A. I., Neshchadim, M. V. and Valitov, I. R. (2008), *Sib. Elektron. Mat. Izv.* 5, 549–580 ([PDF](http://semr.math.nsc.ru/v5/p549-580.pdf), Russian; read directly). Section 3 (‘Identities and their application to inverse problems for kinetic equations’, pp. 570–579) gives two kinetic-equation results:
    * **Theorem 8 (pp. 570–573, Boltzmann–Vlasov equation):** considers a single plasma distribution $w(t, \bar{x}, \bar{p})$. The unknowns are $w$, the electromagnetic fields $\bar{E}(t, \bar{x})$ and $\bar{B}(t, \bar{x})$, and part of the source $\lambda$, all under a finite Gaussian-polynomial ansatz in $\bar{p}$ with analytic coefficients. Data are holomorphic Cauchy data on a spatial hyperplane $x_3 = x_3^0$ over $(t, x_1, x_2)$, not a single snapshot. The derivative $\partial w/\partial t$ is retained in the time-dependent Cauchy–Kovalevskaya system.
    * **Theorem 9 (pp. 574–579, approximate quantum kinetic equation, classical limit $N = 1$):** considers a single distribution $w(x, p, t)$. The unknowns are $w$ and the source $\lambda(x, p, t)$ (satisfying $\sum \partial^2\lambda/\partial p_j\partial x_j = 0$) for a known potential $\Phi(x, t)$ that meets a convexity condition. Data are boundary traces together with two-time states $w|_{t=0}$ and $w|_{t=T}$ on $D \times \tilde{D} \times [0, T]$. The derivative $\partial w/\partial t$ is not set to zero.
    * Neither theorem covers recovering an unknown acceleration from a single snapshot of multiple populations under a linear class for $\partial f_k/\partial t$.
* Neshchadim, M. V. (2008), ‘Differential identities and uniqueness theorem in inverse problem for the Boltzmann–Vlasov equation’, *J. Inverse Ill-Posed Probl.* 16(3), 283–290 ([doi:10.1515/jiip.2008.017](https://doi.org/10.1515/jiip.2008.017), Zbl `1147.35362`; read in full). The unknowns are one distribution $w(t, x, p)$ and a source $\lambda(t, x, p)$. The electromagnetic field is given. The data are the values of $w$ on the whole boundary of a domain in $(t, x, p)$. Theorems 3 and 5 give at most one solution, under a differential condition on $\lambda$ and positivity conditions, with Theorem 5 limited to short times. It does not recover an unknown acceleration, use a single snapshot or use several populations. It builds on Anikonov and Amirov (*Dokl. Akad. Nauk SSSR* 272, 1292, 1983)

### Phase-spiral methods

* [arXiv:2102.08955](https://arxiv.org/abs/2102.08955): Widmark et al. (2021), Paper I. Tests on 1D simulations
* [arXiv:2105.14030](https://arxiv.org/abs/2105.14030): Widmark et al. (2021), Paper II. Gaia EDR3, with a dark matter density of 0.0085 ± 0.0039 M⊙/pc³
* [arXiv:2201.04637](https://arxiv.org/abs/2201.04637): Widmark et al. (2022), Paper IV. Test on a 3D N-body simulation
* [arXiv:2310.10225](https://arxiv.org/abs/2310.10225): Guo et al. (2024). Uses where the spiral crosses the axes. Ignores self-gravity
* [doi:10.1051/0004-6361/202660089](https://doi.org/10.1051/0004-6361/202660089): Guo et al. (2026). Uses the shape of the spiral
* [arXiv:2510.11801](https://arxiv.org/abs/2510.11801): Asano and Antoja (2026). Delay caused by self-gravity
* [arXiv:2603.23588](https://arxiv.org/abs/2603.23588): Tavangar et al. (2026). Winding times are lower limits
* [arXiv:2407.07149](https://arxiv.org/abs/2407.07149): Frankel et al. (2025). Spirals in metallicity, which are less affected by selection
* [arXiv:2612.28792](https://arxiv.org/abs/2612.28792): Tian et al. (2026). The spiral in six age groups. Its dating of the disturbance is weak

### Orbital Torus Imaging

* [arXiv:2312.07664](https://arxiv.org/abs/2312.07664): Horta et al. (2024). Vertical acceleration and dark matter density from abundances
* Price-Whelan et al. (2025), ApJ, ‘Data-driven Dynamics with Orbital Torus Imaging’. The general vertical model. Abstract only checked
* [arXiv:2505.05590](https://arxiv.org/abs/2505.05590): Oeur et al. (2025). Test on a FIRE-2 galaxy
* [arXiv:2601.18876](https://arxiv.org/abs/2601.18876): Horta et al. (2026). Rotation curve from abundances

### Acceleration maps and measurements

* [arXiv:2507.03742](https://arxiv.org/abs/2507.03742): Deep Potential on Gaia DR3, using upper-main-sequence stars, with public code. Suggests multiple populations as a way to map a larger volume
* [arXiv:2512.09989](https://arxiv.org/abs/2512.09989): ClearPotential, using red clump stars. Finds mild evidence of disequilibrium against pulsars
* [arXiv:2401.15808](https://arxiv.org/abs/2401.15808): accelerations from binary pulsars
* Donlon, Widrow and Chakrabarti (2026), Phys. Rev. D 113, 063033, published 19 March 2026, [doi:10.1103/3g5b-cq14](https://doi.org/10.1103/3g5b-cq14). Mean density from pulsar accelerations. This project holds the open arXiv version, [arXiv:2511.15865v2](https://arxiv.org/abs/2511.15865) (3 February 2026). The published text has not been checked against it
* [arXiv:2612.26826](https://arxiv.org/abs/2612.26826): Khoperskov et al. (2026), preprint of 16 December. One equilibrium model of a barred Galaxy fitted to Gaia DR4, giving the potential and a local dark matter density of 0.0117 ± 0.0008 M⊙/pc³. It treats stars of different magnitudes as one population with different errors, and does not compare stellar populations
