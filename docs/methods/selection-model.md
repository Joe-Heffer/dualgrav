# The selection model

This page sets out a model of the stars that the first-pass sample loses to missing XP spectra and to dust, for [issue 185](https://github.com/Joe-Heffer/dualgrav/issues/185). It uses the [development slice](sample.md#the-development-slice) only. The [results](../results/selection-model.md) are on their own page.

It follows the [count audit](../results/count-audit.md), which found both losses but had no measure of dust from outside the red clump catalogue. It also replaces a planning value in [Null Test 2](null-test-2.md), that 20% of the loss is left after correction.

**Everything on this page was fixed before any star was joined to the dust map,** except where marked. What had been seen is [listed at the end](#what-had-been-seen).

## The dust map

[Edenhofer et al. (2024)](https://arxiv.org/abs/2308.01295) map the dust around the Sun in three dimensions, from the extinction of 54 million stars.

* **Which version:** the auxiliary map, which reaches 2 kpc from less data. The main map stops at 1.25 kpc, and is used as a check where both reach. The authors advise caution with small structures at large distances in the auxiliary map
* **What is transferred:** only the cells that touch the slice, of 0.23° each. The server sends chosen parts of a file, so nothing else is downloaded
* **Dust of a star:** the sum along the line of sight to the star’s distance, in the map’s unit E. The paper gives A_V = 2.8 E. The dust nearer than the map’s inner edge is left out. The authors think most of it is not real
* **Stars beyond the map:** they take the dust out to its edge. They are over 170 pc from latitude zero there, above most of the dust. Their share is reported
* **Not independent of Gaia:** the map uses Gaia XP spectra, as the star types do. It does not use the red clump catalogue or its extinctions

## The stars

The model is fitted to the audit’s [parent sample](../results/count-audit.md#where-stars-are-lost): giants in the same volume with the colour and brightness of the red clump, before any quality cut. It gives a share kept, because it holds stars that the catalogues lost.

## Step 1: before chemistry

This is the share of parent stars that pass every cut up to having an XP spectrum.

* **Assumption:** the loss depends on position on the sky, because it comes from how Gaia scanned. It does not depend on height or chemistry at one position
* **Model:** the share kept in each HEALPix cell of 3.7° (nside 16). It is pulled towards the share in the surrounding cell of 7.3°, with the weight of 10 stars

## Step 2: dust

This uses the parent stars that pass step 1, with or without chemistry. For each population, it models the chance that a star is in Tier 2, has chemistry and is labelled as that population. A star lost at any of these steps counts as lost.

* **Form:** a logistic regression. The terms are one constant for each 100 pc of distance from the plane, distance from the Galactic centre and its square, and one constant for each class of dust
* **Classes of dust:** E of 0 to 0.07, 0.07 to 0.14, 0.14 to 0.28, 0.28 to 0.55, and more. These are close to the audit’s limits in A_Ks, taking A_Ks to be about a tenth of A_V
* **Share kept:** the modelled chance with the star’s dust, over the chance at the same place in the lowest class
* **Assumption:** at the same distance from the plane and the centre, the true mix of stars does not depend on dust. The disc is the same on both sides of the plane

## The correction

Each star in the first-pass sample gets the weight 1 / (share kept in step 1 × share kept in step 2). The estimate is `jeans_central` with these weights.

**This does not replace the first-pass estimates.** It is a candidate for the locked analysis.

## Pass marks

| Mark | Test | Limit |
|---|---|---|
| 1 | Share kept in step 1, fitted to a random half of the stars, against the other half, in layers of 100 pc | Every ratio of found to predicted within 3 standard errors of 1 |
| 2 | Step 2 for high-α stars, fitted without a fifth of the sky at a time. Its log likelihood on the fifth left out, against the same model without dust | Better by more than 2 standard errors |
| 3 | The same held-out predictions, by class of dust and population | Every ratio of found to predicted within 3 standard errors of 1 |

The sky is divided into cells of 7.3° (nside 8). They are kept whole when the sky is split, and errors come from the scatter between them, because stars in one cell share their dust. Step 1 has a map cell for each place, so whole cells cannot be left out there.

## The error that is left

The correction can be wrong in ways that the pass marks do not size. In each window, the **selection error left** in the population difference is the sum of:

* the largest change in the corrected difference, among three other versions of step 2:
    * **the red clump catalogue’s own dust,** in cells, with the classes of the audit. Stars in cells without a value have their own constant and get no correction for dust
    * **a constant for the side of the plane,** which allows the two sides to differ
    * **dust as a smooth trend,** linear in E and in its square, in place of classes
* two standard errors of the correction. Both steps are fitted 200 times. Step 1 is fitted to random draws of stars, because its map needs stars in every cell. Step 2 is fitted to random draws of the 7.3° cells. The stars being corrected stay the same

It is given as a share of the low-α pull in the toy potential. It replaces `selection_left` in the sum that sets $B$ in [Null Test 2](null-test-2.md#threshold), **if all three marks pass**. If any fails, the number is reported and the planning value stays.

## A dust limit

**Added on 29 December 2026, after the results of this model and of the [test of labels](dust-labels.md) had been seen,** and before any estimate with a limit had been made. The test was [undecided](../results/dust-labels.md), so dusty sky is treated as unusable for now.

* **Limit:** stars of both populations with E above 0.28 are left out. This is the limit of thick dust in that test, and a limit between classes here
* **Model:** unchanged, and still fitted to the whole parent sample. Only the stars that are corrected change
* **Error left:** the [same rule](#the-error-that-is-left), for the stars that remain
* **Check for a new slope with height:** the limit removes more stars near the plane. Low-α stars lose little to dust, so their corrected pull should not change. The change in it is reported in each window, with the standard error from the same 200 draws. A change above 3 standard errors means that the limit moves the pull by itself

The limit does not replace the model above, and nothing adopts it. Whether the locked analysis uses it is the project owner’s choice.

## What this does not cover

* **A loss that depends on chemistry and height together,** apart from dust
* **Losses in Tier 1,** whose share kept changes with height for reasons that are not known
* **Stars that the parent sample lacks.** Its own limits in brightness and colour are taken to lose no stars because of dust
* **The change in the mix of low-α stars with distance,** the other planning value

## What had been seen

The [first pass](../results/first-pass.md), the count audit and the provisional [Null Test 2 results](../results/null-test-2.md) had been seen. The audit’s dust classes, and its finding that dust hides high-α stars, shaped this model, so the pass marks are not a blind test of that finding. No star had been joined to the dust map, and no value in the map had been looked at apart from its headers and shell distances.

**Two faults were corrected after a first run, whose results had been seen.** The model, the dust classes, the pass marks and the rule for the error left did not change.

* The code left out 6,674 of the 51,841 first-pass stars, because they lie outside the parent sample’s limits in colour and brightness. This page says that each star gets a weight, so the code now corrects them too
* Step 1 was drawn with whole-number weights. In 4 of 200 draws, one sparse cell then had no kept stars, which gave no error at +400 pc. The draws now use smooth random weights with a mean of one
