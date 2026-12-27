# Prior work

The idea of comparing populations is not new. This page covers what others have found, and what remains to be done. Links to the papers are under [Related work](related-work.md).

!!! warning "Check figures before quoting them"

    Many figures from the literature came from automated extraction. Check them against the papers first.

## Comparing populations

* **Bovy and Rix (2013)** and **Zhang et al. (2013)** had already used several populations to measure gravity. Bovy and Rix treated 43 abundance-selected populations as separate tracers. Zhang et al. fitted three abundance groups with one shared potential.
* **Banik, Widrow and Dodelson (2017)** proposed using disagreement between populations to reveal disequilibrium. They simulated a self-gravitating disc in one dimension with a breathing mode, and fitted each tracer population separately.
    * At one snapshot, three populations gave forces that agreed to about 5%, while all three were about 20% from the truth.
    * Across eight populations, the inferred force typically varied by about 5%, and by more than 10% in one snapshot.
    * They re-examined 43 abundance-selected populations from Bovy and Rix (2013). The results were consistent with no trend, with uncertainties of 10 to 20%.
    * They suggest that agreement between tracers would show the answer is robust. Their own 5% and 20% figures suggest this needs testing.
* **Sivertsson et al. (2018)** found inconsistent dark matter densities from α-young and α-old stars when tilt of the velocity ellipsoid was included: 0.46 and 0.73 GeV/cm³. Without tilt, the values were 0.48 and 0.46. They estimate that the rotation curve term is small near the plane. They discuss disequilibrium, distance errors and contamination without testing them.
* **Cheng et al. (2024)** found different surface densities from chemically selected thin and thick disc stars. Changing the density law, the dispersion fit and the tilt did not explain it, and including tilt reversed the direction of the dark matter discrepancy. They found no significant change with Galactic longitude. They discuss disequilibrium only qualitatively.
* **Donlon, Widrow and Chakrabarti (2026)** call disequilibrium an “entirely plausible” explanation for the Cheng result.

### A cold and hot comparison in density

**Li and Widrow (2021)** split Gaia giants by the size of their radial motion. The two halves gave midplane densities of 0.094 ($\sigma_z$ = 12.0 km/s) and 0.058 M⊙/pc³ (15.1 km/s). They blame coupling between radial and vertical motion, so a cold and hot disagreement need not mean disequilibrium.

The accelerations are much closer. Calculated from their central values, the two halves agree within about 5% from 400 to 1,000 pc, but differ by 24% at 200 pc. The uncertainty on this comparison is not known, because the paper does not give the correlations between its fitted values.

**Do not rely on this agreement yet.** Li and Widrow (2022) say that the vertical forces from the two halves differed by 10 to 30%, and blame the one-dimensional approximation. The passage read does not give the heights. The fitted parameter samples are needed to settle this.

## Bias in disturbed galaxies

* **Sivertsson et al. (2022)** tested steady-state methods on two simulated galaxies. They mention comparing tracer populations as a way to estimate the time-dependent term, but do not try it.
* **Haines et al. (2019)** compared the two sides of the plane in a simulated disturbed disc. At average density the sides disagree, but their average is close to the truth. In underdense regions both sides agree and are too high, by up to a factor of 1.5. They give no table of the remaining error, and do not compare populations.
* **Donlon, Chakrabarti and D’Onghia (2026)** found that steady-state modelling overestimates dark matter in a simulated disturbed disc, by a median of about 51% in underdense regions. They do not compare tracer populations.

## Tests on one population

* **An et al. (2021)** proposed that residuals which vary with velocity at one place would reveal disequilibrium. They tested their method only on steady mocks.
* **ClearPotential (2025)** measures the spread of the steady-state residual over velocity, and applies it to Gaia DR3. The authors say larger values may come from dust. They do not calibrate it against a known acceleration error, or compare populations.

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

This plan keeps modelling selection, for the reasons below.

* **Kalda and Green (2512.02115)** learn velocities at each position, p(v|x), so a purely spatial selection function drops out. The true density becomes an extra unknown. The method was tested on one steady, isotropic mock.
* **It needs velocity distributions that are not Gaussian.** For a Gaussian population with constant dispersion, any acceleration can be matched by some density.
* **Das et al. (2026)** found that the velocity shape carries about 1% of the constraint on dark matter density in 1D mocks, and star counts more than 96%.
* **Bovy et al. (2012)** found that the dispersion of single-abundance groups changes by only 0.3 ± 0.2 km/s/kpc with height. In a simple steady model, that implies distributions very close to Gaussian, so the conditional method looks unsuitable for them.
* No paper found applies p(v|x) to separate populations.

## Vertical motion by population

* **Ghosh et al. (2022)** give the only breathing gradients by age found so far: about 1.6, 2.3 and 1.0 km/s/kpc for young, intermediate and old stars. They come from one small region, chosen for its strong signal.
* **Ding et al. (2021)** report breathing of about 5 km/s at 1 kpc height, for 8 to 10 kpc from the Galactic centre. They see little dependence on metallicity except near the Sun.
* **Zhou et al. (2026)** find that stars of 2 to 6 Gyr move upwards about 1.5 ± 0.5 km/s faster than younger stars at 9 to 12 kpc. This averages both sides of the plane, so it is not a measure of breathing.
* No study found uses these differences to test or correct vertical acceleration. The search screened mostly on titles.

## Limits of the searches

An early automated search with Elicit missed the Banik, Sivertsson and Cheng papers. Its three sources compare sky regions, simulated halo tracers, and streams with pulsars. None compares accelerations from separate stellar populations in the Milky Way.

A later novelty search traced the papers citing Banik et al., Sivertsson et al. (2018), Cheng et al., Horta et al. (2024) and Price-Whelan et al. (2025), 216 in all. It did not use NASA ADS, about 100 papers were checked by title and keyword only, and none was read in full.

## What this project would add

No paper found so far completes any of these. Several are partly done, so the claims are limited to what remains. This is provisional until the citation lists are checked in NASA ADS.

1. **Error captured.** Measure how much of the true error the population difference captures in 3D simulations, over many snapshots, with false-alarm rates, selection and measurement errors. Banik et al. measured one 1D case, so the existence of shared error is not a new finding
2. **Flow maps.** Apply the test to 3D acceleration maps made with normalising flows. Buckley et al. (2022), from the ClearPotential group, suggested comparing tracer subpopulations but did not do it
3. **Budget of causes.** Assign a share of each published disagreement to disequilibrium, tilt, selection, the rotation curve and method error, and test the method on mocks. Showing that tilt or the density law does not explain a disagreement is already done
4. **Shared potential.** Fit one shared potential with a constrained disequilibrium term for each population
5. **Phase spiral.** Test whether the difference between a phase-spiral fit and a steady-state fit at the same place measures the error that all populations share
6. **One population against two.** Calibrate a one-population velocity test against known acceleration error, and measure what a second population adds. The one-population test itself is not new
7. **Two-sided averaging.** Measure the error that remains after averaging the two sides, by type of disturbance and local density. Haines et al. showed the effect without measuring the remainder

Item 1 is the strongest claim. Item 2 is the most exposed to another group publishing first.
