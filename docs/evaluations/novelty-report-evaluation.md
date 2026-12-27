# Novelty search: evaluation of the report

26 December 2026. Evaluates the report produced from `claude/novelty-search-prompt.md`. C1 to C7 match items 1 to 7 under “What this project would add” in the plan.

## Verdict

The report supports continuing. No paper it found completes item 1 or item 3. Both are narrower than the plan said, and the result is provisional because NASA ADS was not searched.

The best remaining claim is item 1, limited to 3D simulations with capture statistics and false-alarm rates. Item 3 is new only as a full budget of causes. Items 2 and 6 are open, but other groups have published the ideas behind them.

## Status of each claim

| Item | Status | What remains |
|---|---|---|
| 1. Error captured | Partly done in 1D by Banik et al. | 3D, many snapshots, false alarms, selection and measurement errors |
| 2. Flow maps by population | Suggested, not found done | Doing it |
| 3. Separating causes | Partly done | A share for each cause, including selection, tested on mocks |
| 4. Time term for each population | Not found | Most of it, but see `claude/uniqueness-evaluation.md` on whether it can work |
| 5. Phase spiral for shared error | Not found as a test | Validating it as an error estimate |
| 6. One population against two | One-population tests proposed, and one applied | Calibration against known error, and the comparison |
| 7. Two-sided averaging | Partly done by Haines et al. | A measured residual by type of disturbance |

## Corrections to the report

1. **Sivertsson et al. (2018).** The report says the gap “stays” when tilt is included. In their Table 2, the gap appears only when tilt is included. Without tilt the two densities nearly agree.

    | Population | Without tilt (GeV/cm³) | With tilt (GeV/cm³) |
    |---|---|---|
    | α-young | 0.48 | 0.46 |
    | α-old | 0.46 | 0.73 |

    The treatment of tilt is therefore a leading suspect for this disagreement. The report says Büdenbender et al. (2015) found the opposite pattern, with inconsistent densities when tilt is left out. That paper was not checked here.
2. **Haines et al. (2019).** The report says north and south can agree and still be biased in both overdense and underdense patches. In overdense patches they agree with each other and are close to the truth. The large bias, up to a factor of 1.5, is in underdense patches.
3. **Li and Widrow (2022).** The report lists this as several populations in one shared potential. It fits thin and thick components to one sample of giants. It does not fit separately selected populations.
4. **Widmark and Naik (2024).** The report stresses that the hotter sample differs. The authors say their four samples agree well overall. They also say hotter samples suffer more from a broken steady state, which is the reverse of the toy model’s usual result.
5. **Background statement.** The report says it needs correcting because Banik et al. measured the effect as well as proposing the test. That applies to the search prompt. The plan already gave the 5% and 20% figures.

## Checks

| Claim | Result |
|---|---|
| Banik et al.: three populations about 20% wrong, differing by about 5% | Confirmed in the PDF, section 4 and Figure 9. One snapshot only |
| Banik et al.: about 5% spread across eight populations, above 10% once | Confirmed, Figure 11 |
| Haines et al.: north and south average is close to the truth at average density | Confirmed, section 4. No table of residuals |
| An et al. (2021): velocity-dependent residuals as a sign of disequilibrium | Confirmed, section 5. Tested only on steady mocks |
| ClearPotential: spread of the residual over velocity, applied to Gaia DR3 | Confirmed, equation 4.1. No calibration against known acceleration error, and no comparison of populations |
| Buckley et al. (2022): comparing tracer subpopulations suggested | Confirmed, conclusions. Not carried out |
| Cheng et al. (2024): tests do not explain the gap | Confirmed. With tilt, the direction of the dark matter discrepancy reverses |
| Li and Widrow (2022): 10 to 30% force difference between hot and cold halves | Confirmed, introduction |
| Sivertsson et al. (2022), section 3.7: suggested, not tested | Confirmed |
| Citation counts, and the other papers | Not checked |

Banik et al. was read as text from the project PDF. The other papers were read by automated extraction, so check them against the PDFs before quoting.

## A problem this raises for the plan

The plan calculated that the two halves of the Li and Widrow (2021) sample agree within about 5% from 400 to 1,000 pc. The same authors later reported a 10 to 30% difference in vertical force. They do not say at which heights in the passage read. The plan’s figure uses central parameter values and has no uncertainty, so it should not be relied on until the fitted samples are available.

## Limits

* NASA ADS was not searched. Other indexes returned 48 papers citing Banik et al., 148 citing Sivertsson et al. (2018) and 13 citing Cheng et al.
* About 100 papers citing Sivertsson et al. were checked by title and keyword only
* No paper was read in full
* Conference talks, theses and work in progress are poorly covered

## Changes made to the plan

Version 2.13 narrows the seven claims, corrects the Sivertsson and Li and Widrow entries, records the Stage 0 result, and adds tests to Stages 1 and 2. The decision thresholds are unchanged.

## References

* [arXiv:1407.4808](https://arxiv.org/abs/1407.4808): Büdenbender et al. (2015)
* [arXiv:1708.07836](https://arxiv.org/abs/1708.07836): Sivertsson et al. (2018)
* [arXiv:1903.00607](https://arxiv.org/abs/1903.00607): Haines et al. (2019)
* [arXiv:2106.05981](https://arxiv.org/abs/2106.05981): An et al. (2021)
* [arXiv:2201.01822](https://arxiv.org/abs/2201.01822): Sivertsson et al. (2022)
* [arXiv:2205.01129](https://arxiv.org/abs/2205.01129): Buckley et al. (2022)
* [arXiv:2207.03516](https://arxiv.org/abs/2207.03516): Li and Widrow (2022)
* [arXiv:2309.17405](https://arxiv.org/abs/2309.17405): Cheng et al. (2024)
* [arXiv:2401.04571](https://arxiv.org/abs/2401.04571): Widmark and Naik (2024)
* [arXiv:2512.09989](https://arxiv.org/abs/2512.09989): Putney et al. (2025), ClearPotential
