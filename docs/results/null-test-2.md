# Null Test 2

This page reports the false difference between two populations in a steady mock, when selection and measurement effects are added. The [method](../methods/null-test-2.md) fixed the inputs and the rule before the run.

!!! warning "Provisional"

    The changing mix of stars is still a planning value. The thresholds are not locked. Everything here is simulated.

* **Selection decides the result.** The error [measured by the selection model](selection-model.md#the-error-that-is-left) is 21 to 108% of the pull, far larger than any other effect
* **The allowance for bias is 27 to 116% of the pull.** It is largest at +400 pc, where the audit found the dust problem. With the 20% loss assumed before, it was 8 to 28%
* **Matching in radius works.** It cuts a false difference of 3 to 9% to 0.5% or less
* **Binaries, velocity errors and the assumed mix of stars add at most 0.6% each**

A difference is the low-α pull minus the high-α pull, as a share of the low-α pull. A positive value means that low-α stars seem to feel the stronger pull.

## The allowance for bias

A real difference is [flagged](../methods/null-test-2.md#threshold) if it is larger than $B + 2.50\,\sigma_\Delta$.

| Height (pc) | Selection error | Sum of effects | Largest combined case | $B$ | $B$ without selection |
|---|---|---|---|---|---|
| −800 | 28% | 33.9% | 8.0% | **33.9%** | 6% |
| −400 | 22% | 29.7% | 9.5% | **29.7%** | 8% |
| +400 | 108% | 116.0% | 17.2% | **116.0%** | 8% |
| +800 | 21% | 27.3% | 5.6% | **27.3%** | 6% |

The sum sets $B$ in every window. All values include two standard errors. In the sum, the measured selection error stands in place of the `selection_left` case. The combined cases still use the assumed 20%.

The [rule](../methods/selection-model.md#the-error-that-is-left) for this replacement was set before the selection error was measured. This run was made after the results with the assumed loss had been seen.

* **The noise in the first pass is larger still.** Its error on the difference is 41 to 44% of this pull, so $2.50\,\sigma_\Delta$ alone is over 100%
* **Do not apply these values to the [first pass](first-pass.md).** They describe a corrected analysis, and the first pass has no correction for selection or radius
* **$B$ alone is larger than the differences sought.** Those are [a few per cent](../study/data.md#precision-needed). More stars cannot reduce it. A better selection model can

## Each effect

What each case adds to the difference, in per cent of the pull, with one standard error.

| Case | −800 pc | −400 pc | +400 pc | +800 pc |
|---|---|---|---|---|
| `none` | 0.0 ± 0.8 | 0.2 ± 0.7 | −0.1 ± 0.6 | −0.3 ± 0.7 |
| `selection_left` | −4.27 ± 0.01 | −4.80 ± 0.01 | 20.18 ± 0.02 | 1.83 ± 0.00 |
| `radius_matched` | 0.2 ± 0.2 | −0.2 ± 0.2 | −0.4 ± 0.3 | 0.5 ± 0.4 |
| `velocity_errors` | 0.10 ± 0.03 | 0.04 ± 0.01 | 0.02 ± 0.01 | 0.08 ± 0.03 |
| `distance_errors` | 0.9 ± 0.5 | 0.3 ± 0.3 | 0.5 ± 0.3 | 0.7 ± 0.5 |
| `zero_point_plus` | 2.3 ± 0.4 | 2.1 ± 0.3 | 2.1 ± 0.2 | 2.1 ± 0.4 |
| `zero_point_minus` | −2.3 ± 0.5 | −2.0 ± 0.3 | −1.2 ± 0.3 | −1.1 ± 0.4 |
| `binaries` | 0.12 ± 0.02 | 0.15 ± 0.02 | 0.12 ± 0.01 | 0.13 ± 0.02 |
| `binaries_more_high` | 0.10 ± 0.03 | 0.12 ± 0.02 | 0.09 ± 0.02 | 0.09 ± 0.03 |
| `stellar_mix_plus` | 0.30 ± 0.04 | 0.51 ± 0.02 | 0.48 ± 0.02 | 0.28 ± 0.04 |
| `stellar_mix_minus` | −0.47 ± 0.04 | −0.63 ± 0.02 | −0.60 ± 0.02 | −0.43 ± 0.04 |
| `wrong_population` | 0.03 ± 0.04 | 0.32 ± 0.08 | 0.35 ± 0.07 | 0.05 ± 0.04 |

Perfect data also give a difference of −0.7% at ±800 pc and −2.7% at ±400 pc, because the two populations weight the heights in a window differently. This is exact and is counted in $B$. It could be calculated and removed from a real comparison, which was not planned.

## Stress tests and uncorrected effects

These do not enter $B$.

| Case | −800 pc | −400 pc | +400 pc | +800 pc |
|---|---|---|---|---|
| `selection` | −21.3 | −24.0 | 97.0 | 9.1 |
| `radius` | −3.6 ± 0.2 | −3.2 ± 0.2 | −9.0 ± 0.3 | −6.6 ± 0.3 |
| `distance_errors_worse` | 1.0 ± 0.5 | 0.4 ± 0.3 | 0.5 ± 0.3 | 0.7 ± 0.5 |
| `distance_errors_at_cut` | 4.1 ± 0.9 | 3.9 ± 0.7 | 5.2 ± 0.6 | 3.3 ± 0.9 |
| `distance_errors_truncated` | −27.1 ± 0.7 | −14.8 ± 0.5 | −12.9 ± 0.4 | −23.7 ± 0.6 |
| `combined_uncorrected` | −20.7 ± 0.5 | −20.8 ± 0.4 | 72.6 ± 0.4 | 4.2 ± 0.5 |

* **Uncorrected selection could hide or imitate any signal.** At +400 pc it removes most of the high-α pull. The dust loss was chosen by hand to give a gradient like the audit’s, so this size is an input more than a finding
* **A parallax cut that removes distant stars is harmful.** An error of 0.05 mas with the 10% cut gives −13 to −27%. Real errors in the slice are much smaller, and over 99% of its stars pass the cut. A fainter sample or a tighter cut could meet this problem

## Checks

* **No effects:** both populations agree with the exact pull within one standard error in every window (Null Test 1)
* **Different radii:** the shares agree with the separate [first-pass calculation](first-pass.md#different-mean-radii), of −3.6, −3.1, −8.8 and −7.0%
* **Adding up:** the signed sum of the single effects is within 1 percentage point of each combined case, except at +400 pc. There it is 2 to 5 points larger, so $B$ is cautious
* **Precision:** the largest standard error among the cases that set $B$ is 0.6%, as planned

## What this does not show

* **It does not show that the selection correction is right.** The measured error covers only [a few other forms](selection-model.md#the-error-that-is-left) of the model
* **It does not cover tilt, disequilibrium or correlated errors.** The [method](../methods/null-test-2.md#what-this-does-not-test) lists what is left out
* **It does not measure the changing mix of stars.** That input has no source outside this project

## How it was made

Run on 29 December 2026 at commit `07098bf`, with no uncommitted changes, random seed 1, 200 repeats and 400,000 stars in each population.

```sh
uv run python scripts/null_test_2.py
```

The column without selection is the sum of effects less the selection error.
