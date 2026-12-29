# Null Test 2

This page reports the false difference between two populations in a steady mock, when selection and measurement effects are added. The [method](../methods/null-test-2.md) fixed the inputs and the rule before the run.

!!! warning "Provisional"

    The thresholds are not locked. The false differences are simulated. The mix of stars and the radii are [measured in the slice](#measured-inputs).

* **Selection decides the result.** The error [measured by the selection model](selection-model.md#the-error-that-is-left) is 21 to 108% of the pull, far larger than any other effect
* **The allowance for bias is 28 to 117% of the pull.** It is largest at +400 pc, where the audit found the dust problem. With the 20% loss assumed before, it was 8 to 28%
* **Matching in radius works.** It cuts a false difference of 3 to 9% to 0.5% or less
* **Binaries and velocity errors add at most 0.2% each.** The measured change in the mix of stars adds at most 1.7%

A difference is the low-α pull minus the high-α pull, as a share of the low-α pull. A positive value means that low-α stars seem to feel the stronger pull.

## The allowance for bias

A real difference is [flagged](../methods/null-test-2.md#threshold) if it is larger than $B + 2.50\,\sigma_\Delta$.

| Height (pc) | Selection error | Sum of effects | Largest combined case | $B$ | $B$ without selection |
|---|---|---|---|---|---|
| −800 | 28% | 35.2% | 8.9% | **35.2%** | 7% |
| −400 | 22% | 30.8% | 10.1% | **30.8%** | 9% |
| +400 | 108% | 116.9% | 18.0% | **116.9%** | 9% |
| +800 | 21% | 28.2% | 5.9% | **28.2%** | 7% |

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
| `radius_matched` | 0.4 ± 0.2 | −0.2 ± 0.2 | −0.3 ± 0.3 | 0.4 ± 0.4 |
| `velocity_errors` | 0.10 ± 0.03 | 0.04 ± 0.01 | 0.02 ± 0.01 | 0.08 ± 0.03 |
| `distance_errors` | 0.9 ± 0.5 | 0.3 ± 0.3 | 0.5 ± 0.3 | 0.7 ± 0.5 |
| `zero_point_plus` | 2.3 ± 0.4 | 2.1 ± 0.3 | 2.1 ± 0.2 | 2.1 ± 0.4 |
| `zero_point_minus` | −2.3 ± 0.5 | −2.0 ± 0.3 | −1.2 ± 0.3 | −1.1 ± 0.4 |
| `binaries` | 0.12 ± 0.02 | 0.15 ± 0.02 | 0.12 ± 0.01 | 0.13 ± 0.02 |
| `binaries_more_high` | 0.10 ± 0.03 | 0.12 ± 0.02 | 0.09 ± 0.02 | 0.09 ± 0.03 |
| `stellar_mix_plus` | 0.52 ± 0.07 | 1.01 ± 0.05 | 0.98 ± 0.05 | 0.49 ± 0.07 |
| `stellar_mix_minus` | −1.45 ± 0.12 | −1.69 ± 0.05 | −1.59 ± 0.06 | −1.35 ± 0.12 |
| `wrong_population` | 0.03 ± 0.04 | 0.32 ± 0.08 | 0.35 ± 0.07 | 0.05 ± 0.04 |

Perfect data also give a difference of −0.7% at ±800 pc and −2.7% at ±400 pc, because the two populations weight the heights in a window differently. This is exact and is counted in $B$. It could be calculated and removed from a real comparison, which was not planned.

## Stress tests and uncorrected effects

These do not enter $B$.

| Case | −800 pc | −400 pc | +400 pc | +800 pc |
|---|---|---|---|---|
| `selection` | −21.3 | −24.0 | 97.0 | 9.1 |
| `radius` | −3.1 ± 0.2 | −3.4 ± 0.2 | −8.5 ± 0.3 | −6.4 ± 0.3 |
| `distance_errors_worse` | 1.0 ± 0.5 | 0.4 ± 0.3 | 0.5 ± 0.3 | 0.7 ± 0.5 |
| `distance_errors_at_cut` | 4.1 ± 0.9 | 3.9 ± 0.7 | 5.2 ± 0.6 | 3.3 ± 0.9 |
| `distance_errors_truncated` | −27.1 ± 0.7 | −14.8 ± 0.5 | −12.9 ± 0.4 | −23.7 ± 0.6 |
| `combined_uncorrected` | −20.1 ± 0.5 | −20.4 ± 0.4 | 74.7 ± 0.4 | 4.6 ± 0.5 |

* **Uncorrected selection could hide or imitate any signal.** At +400 pc it removes most of the high-α pull. The dust loss was chosen by hand to give a gradient like the audit’s, so this size is an input more than a finding
* **A parallax cut that removes distant stars is harmful.** An error of 0.05 mas with the 10% cut gives −13 to −27%. Real errors in the slice are much smaller, and over 99% of its stars pass the cut. A fainter sample or a tighter cut could meet this problem

## Checks

* **No effects:** both populations agree with the exact pull within one standard error in every window (Null Test 1)
* **Different radii:** the shares agree with the separate [first-pass calculation](first-pass.md#different-mean-radii), of −3.6, −3.1, −8.8 and −7.0%, to within 0.6 points. That calculation matches the mean radius only
* **Adding up:** the signed sum of the single effects is within 1 percentage point of each combined case, except at +400 pc. There it is 2 to 5 points larger, so $B$ is cautious
* **Precision:** the largest standard error among the cases that set $B$ is 0.6%, as planned

## Measured inputs

Both were [set out](../methods/null-test-2.md#measured-inputs-from-the-slice) after the results with the planning values had been seen, and before they were measured. The run used commit `0f9e56b`, random seed 1 and 1,000 draws.

* **Radii:** the mock is weighted to the measured distributions. No real star lies in a step that the mock cannot reach
* **Mix of low-α stars:** −0.16 ± 0.16 per kpc, so no change is detected. The value used is its size plus two errors, 0.48, in place of 0.20

| Windows | Stars | Gradient per kpc |
|---|---|---|
| All, used | 41,033 | −0.16 ± 0.16 |
| −800 pc | 2,298 | −0.24 ± 0.78 |
| −400 pc | 15,192 | −0.23 ± 0.29 |
| +400 pc | 20,053 | −0.27 ± 0.22 |
| +800 pc | 3,490 | 1.22 ± 0.74 |

### Two checks on the first pass

* **Corrected radial velocity errors** change no pull by more than 0.002 km/s/Myr
* **A 5% parallax error limit** in place of 10% removes 11 stars of over 44,000. The largest change in a pull is 0.04 km/s/Myr, for low-α stars at −800 pc, where the sampling error is 0.22

Neither tests distances from a Bayesian prior.

## What this does not show

* **It does not show that the selection correction is right.** The measured error covers only [a few other forms](selection-model.md#the-error-that-is-left) of the model
* **It does not cover tilt, disequilibrium or correlated errors.** The [method](../methods/null-test-2.md#what-this-does-not-test) lists what is left out
* **The mix of stars is only limited, not measured well.** It rests on the spread of velocities, and would miss a change that leaves the spread alone

## How it was made

Run on 29 December 2026 at commit `1dd8627`, with no uncommitted changes, random seed 1, 200 repeats and 400,000 stars in each population.

```sh
uv run python scripts/slice_inputs.py
uv run python scripts/null_test_2.py --measured-radii data
```

The column without selection is the sum of effects less the selection error.
