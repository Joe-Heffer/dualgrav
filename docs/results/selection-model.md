# Selection model

This page reports a model of the stars lost to missing XP spectra and to dust, in the development slice. The [method](../methods/selection-model.md) fixed the model, the pass marks and the measure of error before the dust map was used. The first run had two faults in the code, which were [corrected after its results had been seen](../methods/selection-model.md#what-had-been-seen).

* **All three pass marks are met.** Position on the sky explains the loss before chemistry, and dust predicts the loss of high-α stars
* **Few high-α stars are seen where dust is thick.** Behind E of 0.28 to 0.55, the model keeps 30% of them. Behind more dust, it keeps 16%
* **The corrected difference is still uncertain by 21 to 28% of the pull, and by 108% at +400 pc.** The planning value in Null Test 2 allowed 2 to 20%
* **At +400 pc the answer depends on the form of the model.** The pass marks do not test this

The correction is not good enough to look for a difference of [a few per cent](../study/data.md#precision-needed).

## Pass marks

| Mark | Result | Met |
|---|---|---|
| 1. Share kept before chemistry, by height | 20 ratios from 0.99 to 1.07, all within 3 standard errors of 1 | Yes |
| 2. Dust improves the prediction for high-α stars | Log likelihood better by 142 ± 34 | Yes |
| 3. Predictions by class of dust | 10 ratios from 1.00 to 1.02, all within 3 standard errors of 1 | Yes |

Mark 3 is weak for high-α stars behind the most dust, where the standard error is 21%. In mark 1, the ratios at 200 to 300 pc and 500 to 600 pc are 2.9 and 2.8 standard errors from 1. That is more than chance would usually give in 20 ratios, so the loss may depend slightly on height as well. Both are within 2% of 1.

## Share kept behind dust

Mean of the modelled chance that a star is kept and labelled as each population, compared with the least dusty class at the same place.

| Dust, E | Low-α | High-α |
|---|---|---|
| Below 0.07 | 1.00 | 1.00 |
| 0.07 to 0.14 | 1.01 | 0.97 |
| 0.14 to 0.28 | 1.01 | 0.80 |
| 0.28 to 0.55 | 1.08 | 0.30 |
| Above 0.55 | 1.27 | 0.16 |

Low-α stars seem to gain where high-α stars are lost. That would follow if dust makes some high-α stars look like low-α stars. It would also follow if the true mix differs between dusty and clear places at the same height and radius. The model assumes that it does not, and these data cannot tell the two apart.

## Effect on the pulls

Pull towards the plane in km/s/Myr, from `jeans_central` with weighted stars, for Tier 2. Errors are sampling noise only.

| Height (pc) | Population | No correction | Before chemistry | Dust | Both |
|---|---|---|---|---|---|
| −800 | Low-α | 1.65 ± 0.23 | 1.39 ± 0.24 | 1.65 ± 0.23 | 1.39 ± 0.24 |
| −400 | Low-α | 1.39 ± 0.06 | 1.26 ± 0.06 | 1.37 ± 0.06 | 1.24 ± 0.06 |
| +400 | Low-α | 1.45 ± 0.05 | 1.47 ± 0.05 | 1.39 ± 0.05 | 1.41 ± 0.05 |
| +800 | Low-α | 1.63 ± 0.15 | 1.63 ± 0.15 | 1.60 ± 0.15 | 1.60 ± 0.15 |
| −800 | High-α | 2.90 ± 0.76 | 1.70 ± 0.94 | 2.93 ± 0.77 | 1.76 ± 0.93 |
| −400 | High-α | 1.12 ± 0.60 | 0.68 ± 0.60 | 1.85 ± 0.62 | 1.36 ± 0.62 |
| +400 | High-α | −0.41 ± 0.62 | −0.43 ± 0.62 | 0.93 ± 0.77 | 0.94 ± 0.78 |
| +800 | High-α | 1.46 ± 0.74 | 1.43 ± 0.74 | 1.89 ± 0.81 | 1.87 ± 0.81 |

* **The dust correction gives high-α stars a pull towards the plane at +400 pc.** Without it, the estimate points away from the plane. The change is in the direction that the [count audit](count-audit.md#dust-and-the-high-α-share) suggested
* **After both corrections, the populations agree within the noise in every window.** The noise is 50 to 70% of the pull, so this is a weak statement. It is not evidence that they feel the same pull

**These do not replace the [first-pass estimates](first-pass.md).**

## The error that is left

In per cent of the low-α pull in the toy potential. The first column is how much both corrections move the difference between the populations. The next three are the further changes with other versions of the dust step.

| Height (pc) | Both corrections | Catalogue’s own dust | Constant for the side | Smooth trend | Error of the correction | **Error left** |
|---|---|---|---|---|---|---|
| −800 | 48 | 3 | −1 | −6 | 11 | **28** |
| −400 | −27 | 10 | 0 | −3 | 6 | **22** |
| +400 | −96 | 8 | −2 | −79 | 14 | **108** |
| +800 | −25 | 13 | −1 | 2 | 4 | **21** |

The error left is the largest of the three changes plus two standard errors of the correction. It is 59 to 112% of the correction itself, where the planning value assumed 20% of the loss.

**The smooth trend sets the value at +400 pc.** It gives a few high-α stars behind the most dust very large weights. Twelve of the 1,283 stars in that window hold 18% of the total weight, and one counts as 77 stars. This version was chosen before the run, so it stays in the rule. Without it the error left would be about 37%, which is still too large. Part of every change is also noise, because few high-α stars are seen behind thick dust.

## What it means for Null Test 2

The marks are met, so by the [rule set beforehand](../methods/selection-model.md#the-error-that-is-left) these values replace the planning value in the sum that sets $B$. Worked out by hand from the [provisional table](null-test-2.md#the-allowance-for-bias):

| Height (pc) | $B$ with the planning value | $B$ with the measured error, roughly |
|---|---|---|
| −800 | 10% | 34% |
| −400 | 12% | 30% |
| +400 | 28% | 116% |
| +800 | 8% | 27% |

**The thresholds are not locked.** With these values, the uncertainty in selection alone would hide a difference of a few per cent in Tier 2. `scripts/null_test_2.py` still uses the planning value, and has not been run again.

## The dust map

* **Reach:** the 2 kpc map ends at 1,995 pc. 8% of first-pass stars are beyond it and take the dust out to its edge
* **Agreement:** where the main map also reaches, the two have a correlation of 0.995 and a median difference of 0.01 in E. They share data and method, so this is not an independent check
* **Stars outside the fit:** 6,674 of the 51,841 first-pass stars lie outside the parent sample’s limits in colour and brightness. They are corrected, but the model was not fitted or tested on such stars

## What this does not show

* **Meeting the marks does not show that the correction is right.** They test how well the model predicts which stars are seen. They do not test its assumption that the true mix is the same behind dust
* **It does not say why high-α stars are lost.** Wrong labels, missing chemistry and cuts in the red clump catalogue would look alike here
* **It covers Tier 2 only,** and none of the losses in Tier 1

## What could reduce the error

None of these has been tried.

* **Leave out dusty sky for both populations.** At +400 pc, 141 of the 1,283 high-α stars are behind E above 0.28. This needs a limit fixed in advance, and a check that it does not add its own slope with height
* **Get labels that do not depend on dust,** or first test whether dust changes them. The first-pass sample has [too few APOGEE stars behind dust](errors-and-selection.md#stars-in-the-wrong-population) for that, so a [test with more giants](../methods/dust-labels.md) is proposed

Any new version would be chosen with these results in view, and its page must say so.

## How it was made

Run on 29 December 2026 at commit `aa751f8`, with no uncommitted changes, random seed 1 and 200 draws. The run’s record lists the hash of every data file.

```sh
uv run python scripts/fetch_development_slice.py --dust
uv run python scripts/selection_model.py
```

The share kept by class, the counts by class and the largest weights came from separate short checks of the same fits, which are not in the repository. The values of $B$ and the 37% were worked out by hand.
