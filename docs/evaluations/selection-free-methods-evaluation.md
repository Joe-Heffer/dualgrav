# Methods that avoid the spatial selection function: evaluation

26 December 2026. Evaluates the literature search on Kalda and Green’s conditional Deep Potential. Script: `claude/conditional-method-check.py`.

## Verdict

The conditional method should not replace selection modelling in this project. It removes a purely spatial selection error, but it needs velocity distributions that differ from a Gaussian. Single-abundance disc populations may be too close to Gaussian. In the toy model it also makes disequilibrium errors larger, by about 3 to 7 times at 100 to 300 Myr after a kick.

The search report is good. Its main conclusion holds, and the calculations I repeated agree. Its most useful points for this project are the list of selection effects that conditioning cannot remove, and the comparison by Li and Widrow (2021).

A follow-up on the same day checked the three notes files and both papers. It strengthens the verdict and changes how the project should use Li and Widrow. See “Follow-up checks”.

## Checks on the report

| Claim in the report | Result |
|---|---|
| A Gaussian population with constant dispersion gives no unique answer | Confirmed by derivation. Kalda and Green’s Appendix C covers the general isotropic case, but does not discuss constant dispersion separately |
| Sharing one potential between populations does not remove this | Confirmed for the conditional method, where each population has its own free density |
| Statistical errors for populations with a 10% or 30% spread of σ² | Confirmed: 1.4 and 0.16 for 10,000 stars, in units of σ² |
| “Excess kurtosis” of 0.01 and 0.09 in the same table | Mislabelled. These are values of κ − 1. The standard excess kurtosis is three times larger, 0.03 and 0.27 |
| A 0.1 change in ln n over 1 kpc shifts acceleration by 1% and 5% | Confirmed. It equals the 10% per kpc selection error already in the plan |
| Das et al. (2026): velocity shape carries about 1% of the constraint, density over 96% | Confirmed in the paper. These are 1D parametric fits |
| Li and Widrow (2021): 0.094 against 0.058 M⊙/pc³ | Confirmed. The report does not say that the split is by epicycle energy, which is an orbital property |
| Widmark et al. (2021), 120 samples, listed under “several populations” | Misplaced. The samples are regions of space, not stellar populations |
| Naik et al. (2022): errors of 10%, then 5%, then gone by 500 Myr | Confirmed. The potential was fixed, and only 10% of stars were kicked, by 20 km/s |
| Gaia radial velocity error of 6.4 km/s at G_RVS = 14 | Confirmed. The effect on σ² of 28% and 7% is also right |

The report omits Cheng et al. (2024), which this project already uses. It says that its search for papers citing Kalda and Green is probably incomplete, so its “not found” statements are provisional.

## Toy model test

The report found no test of the conditional method on a disturbed disc. This is a simple one, in one dimension with a fixed potential and no noise. It uses a least-squares fit, with the density gradient and the acceleration both free. “Joint” means that the density is known exactly.

RMS error at 400 pc, in km/s/Myr. The true acceleration is 1.54.

| Kick (5 km/s) | Time (Myr) | 12 km/s: joint | 12 km/s: conditional | 25 km/s: joint | 25 km/s: conditional | Combined: joint | Combined: conditional |
|---|---|---|---|---|---|---|---|
| Uniform | 100 to 300 | 0.181 | 0.711 | 0.075 | 0.362 | 0.120 | 0.427 |
| Uniform | 300 to 600 | 0.083 | 0.170 | 0.020 | 0.050 | 0.059 | 0.104 |
| Uniform | 600 to 1000 | 0.032 | 0.039 | 0.010 | 0.014 | 0.025 | 0.031 |
| Breathing | 100 to 300 | 0.144 | 0.451 | 0.034 | 0.230 | 0.087 | 0.286 |
| Breathing | 300 to 600 | 0.057 | 0.102 | 0.015 | 0.031 | 0.037 | 0.068 |
| Breathing | 600 to 1000 | 0.022 | 0.028 | 0.004 | 0.006 | 0.014 | 0.018 |

* **Spatial selection drops out exactly**, as expected
* **With no kick, the method works for mixed populations.** The combined sample recovers the acceleration. Each single-dispersion population gives no unique answer
* **After a kick, single-dispersion populations do give an answer.** The disturbance supplies the non-Gaussian shape, so the answer rests on the disequilibrium itself. A successful fit is therefore not evidence that the method is working
* **The penalty fades with time.** By 600 to 1,000 Myr, on a finer grid, it is roughly 20 to 45% at 400 pc. It is larger for some cases at 800 pc
* **It may still win where selection dominates.** At 300 to 600 Myr after a breathing kick, a 10% per kpc selection gradient gives the hot joint estimate an error of 0.046, against 0.031 for the conditional one. This ignores noise, which would affect the conditional method more

A neural network adds smoothness, and Deep Potential uses a different loss and requires positive density. These could reduce the error or change it. Three dimensions and self-gravity could also change the result.

## A better use of two species

If two matched populations share the same selection function, its gradient is one shared unknown. Two populations then give two equations for two unknowns:

    a = (σ_hot² a_cold − σ_cold² a_hot) / (σ_hot² − σ_cold²)

For 12 and 25 km/s this is 1.30 a_cold − 0.30 a_hot. It is the σ² fit in the plan, reduced to two populations.

* **It removes shared selection exactly** in the toy model, for gradients of 10% and 30% per kpc
* **It increases the disequilibrium error.** At 400 pc, 100 to 300 Myr after a breathing kick, the error is 0.180, against 0.034 for the hot population alone with no selection error
* **It wins only when selection is strong or the disturbance is old.** With a 30% per kpc gradient, it beats the hot population from 300 Myr at 400 pc (0.069 against 0.109 for the breathing kick)
* **It uses up the comparison.** With two populations, no information is left to test for disequilibrium. At least three are needed to do both

This works only if the populations have the same selection at each position. Differences in luminosity, colour or abundance quality would break it.

## Follow-up checks

### Appendix C of Kalda and Green

The published equations match the report’s, including the fourth-order result. The paper says that a Gaussian isotropic system (κ = 1) requires constant dispersion, and that the fourth-order equation then says nothing about density. It does not say that the density error can then be any function of position. The report is right that this makes the constant-dispersion case the worst one.

The claim that the Milky Way is likely to be well constrained is an expectation. The paper gives no equations or test for it. The notes give a counterexample for rotation, which I agree with.

The paper is now published: ApJL 1002, L47 (7 May 2026).

### Are single-abundance populations close to Gaussian?

Bovy et al. (2012) measured an average dispersion gradient of 0.3 ± 0.2 km/s/kpc in single-abundance groups, or 0.7 ± 0.5 when curvature is allowed. The notes missed this.

For a steady mix of isothermal parts, the gradient is about ε² a / 2σ, where ε is the fractional spread of σ². With σ = 25 km/s and a = 1.7 km/s/Myr, these gradients give ε of about 9% and 14%. That is close to the 10% case, where 1 million stars at one height still leave an error of 0.14 σ² in the potential. The conditional method therefore looks unsuitable for single-abundance populations. This estimate assumes a steady state and ignores tilt.

There is one theoretical counterpoint. Djurić and Schönrich (arXiv:2608.27373) argue that heating by gas clouds produces distributions that are not isothermal. They give no comparison with observed populations. If they are right, the method would do better than this estimate.

### Li and Widrow (2021): the accelerations nearly agree

The midplane densities differ by 60%. The project compares accelerations, so I calculated those from the published central values.

| Height (pc) | Cold (km/s/Myr) | Hot (km/s/Myr) | Cold relative to hot |
|---|---|---|---|
| 100 | 0.467 | 0.318 | +47% |
| 200 | 0.766 | 0.619 | +24% |
| 300 | 0.969 | 0.891 | +9% |
| 400 | 1.133 | 1.129 | 0% |
| 600 | 1.423 | 1.503 | −5% |
| 800 | 1.696 | 1.770 | −4% |
| 1000 | 1.963 | 1.965 | 0% |
| 1400 | 2.492 | 2.238 | +11% |

* **From 400 to 1,000 pc, the two halves agree within about 5%.** The difference lies near the plane and at the top of the range
* **This is not proof that they agree.** The paper does not give the correlations between its fitted values. Treating the errors as independent gives about 20%, which is probably too large
* **The potential has a fixed form with three parameters.** Differences near the plane could partly reflect that form. The authors report a second solution in the full sample that shifts midplane density by 13%
* **Their perturbed mock** kicked about 10% of the stars, and the inferred force came out too low
* **The two dispersions are close**, at 12.0 and 15.1 km/s, so this is a weak test of the method

It should be used as a warning about density near the plane. It is not evidence of a disagreement in acceleration at 400 pc or above.

### Are the “not found” claims reliable?

| Claim | View |
|---|---|
| No paper applies p(v given x) to separate populations | Reasonable. Several relevant queries were run, and three more searches found nothing |
| Only one paper cites Kalda and Green | Supported by a second index, which also lists one |
| No measurement of velocity-dependent selection bias for these methods | Reasonable for disc stars. One further search found none |
| No conditional test on a disturbed disc | Reasonable |

Gaps in the search:

* arXiv queries returned nothing for the degeneracy topic, probably because of rate limits, so arXiv was not searched directly there
* Citations were not traced for the degeneracy or selection topics
* A web query named Cheng et al., but the paper does not appear in the notes
* The report describes the simulated galaxy used by Oeur et al. as disturbed. This project’s earlier reading found that it has no current satellite interaction, so it is a weak test

One small correction: the notes say that a 1.3 km/s velocity error raises σ² by less than 1%. For 12 km/s stars it is 1.2%.

## What the project takes from this

Made in version 2.8 of the plan.

1. Keep modelling selection. Test the conditional method only as an extra arm of the 2D flow test in Stage 3
2. Add a third population wherever selection and disequilibrium must be separated
3. Split null test 2 into steps, so that each selection effect can be measured alone
4. Treat velocity errors as a source of false differences. An uncorrected error of 6.4 km/s raises σ² by 28% for cold stars and 7% for hot ones. Even 1.3 km/s, the median at G_RVS = 12, gives 1.2% and 0.3%, against a precision target of about 0.8 to 0.9%. The effect on vertical velocity depends on direction, because proper motions supply most of it near the plane
5. Add Li and Widrow (2021) to Stage 2, comparing accelerations as well as midplane density (revised in version 2.9)
6. Check for a changing mix of stars with distance, using a fixed absolute magnitude range that is complete over the whole volume

Items not adopted: cluster and dwarf galaxy methods, simulation-based inference for halo masses, and methods trained on known accelerations. They do not address this comparison.

## What was checked

* **Read by automated extraction:** Kalda and Green (2512.02115), Das et al. (2609.09011), Li and Widrow (2101.07080), Naik et al. (2112.07657), Zhang et al. (1209.0256), Widmark et al. (2011.02490), Salomon et al. (2009.04495), Kalda et al. (2310.00040) and Katz et al. (2206.05902). Check figures against the PDFs before quoting them
* **Added in the follow-up, by automated extraction:** Bovy et al. (1202.2819), Djurić and Schönrich (2608.27373, most of the text), and the Gaia DR4 radial velocity paper (2612.05093, without its figures)
* **Abstract only:** Cheng et al. (2309.17405)
* **Not checked:** the other papers in the report, including its figures for ClearPotential, survey targeting, distance bias and binaries
* **Calculated here:** the toy model results, the kurtosis values and the velocity error percentages. On finer grids at 400 pc, the table’s values changed by 0.001 or less up to 600 Myr, and by up to 0.003 at 600 to 1,000 Myr. The smallest late values are therefore approximate. For example, the hot breathing errors of 0.004 and 0.006 become 0.007 and 0.009
