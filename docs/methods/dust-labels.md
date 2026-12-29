# Does dust change the labels?

This page sets out a test of whether dust makes AspGap give high-α stars the wrong label, for [issue 185](https://github.com/Joe-Heffer/dualgrav/issues/185). It compares AspGap with APOGEE in the [development slice](sample.md#the-development-slice).

!!! warning "Proposed. The test has not been run"

    The project owner has not yet agreed the choices here. No AspGap label has been compared with APOGEE by the dust classes on this page.

## Why it is needed

The [selection model](../results/selection-model.md#share-kept-behind-dust) keeps only 27% of high-α stars behind thick dust, on average. It cannot say why. There are three possible causes, and each needs a different answer:

* **Wrong labels:** AspGap calls some high-α stars low-α when dust is in front. Low-α stars then gain false members, and one weight for each star cannot repair both populations
* **Lost stars:** they are missing from AspGap or from the red clump catalogue. Weights are then the right tool
* **A different true mix:** fewer high-α stars are there. The model’s main assumption is then wrong, and its correction creates a false signal

This test is about the first. AspGap has a reason to fail: it is fitted to Gaia’s low-resolution spectra and [does not model dust](https://arxiv.org/abs/2309.14294). Its authors expect difficulty where there is much dust, but found more scatter and no overall offset. APOGEE observes in the infrared, where dust matters much less.

## The stars

An [earlier check](../results/errors-and-selection.md#stars-in-the-wrong-population) could not test dust, because only one suitable high-α star lay behind it. That check used first-pass stars only. This one uses more:

* **Giants in the slice with good APOGEE chemistry and APOGEE log g below 3.5,** which are in the Gaia table used for the first pass. That table needs a radial velocity, G_RVS below 13, RUWE below 1.4, a parallax over 8 times its error and a latitude over 5°
* **No cut on height, distance or type of giant.** They need not be in the red clump catalogue
* **The true population is APOGEE’s,** by the same [dividing line](sample.md#the-line) and gap

| Dust, E | High-α, APOGEE S/N up to 200 | High-α, S/N above 200 |
|---|---|---|
| Clear, below 0.14 | 1,637 | 1,783 |
| Medium, 0.14 to 0.28 | 64 | 113 |
| Thick, above 0.28 | 37, in 14 patches of sky | 53, in 21 patches |

These are limits of the [selection model](selection-model.md#step-2-dust), with its two lowest and two highest classes joined. Dust comes from the same map. A third of these giants are beyond the map, and take the dust out to its edge.

### Stars that AspGap learned from

AspGap was trained on APOGEE labels, so agreement on its training stars proves little. [Its paper](https://arxiv.org/abs/2309.14294) used only stars with an APOGEE signal-to-noise ratio above 200 for training. **The main test uses stars at or below 200,** which cannot have been training stars. The others are reported beside them and do not decide the result.

## The measure

$R$ is the share of true high-α stars that AspGap also labels high-α behind thick dust, divided by the share for clear stars of the same chemistry. It uses stars that have AspGap chemistry. $R = 1$ means that dust does not matter.

* **Same chemistry:** stars near the dividing line change label easily, and dusty stars may be nearer to it. A logistic regression has terms for a constant, APOGEE [M/H], APOGEE [α/M] above the line, medium dust and thick dust. $R$ is the mean modelled chance of the thick-dust stars, over their mean chance with the dust terms set to zero
* **Interval:** the middle 95% of 1,000 random draws of 7.3° cells of the sky, with the fit repeated each time. Stars in one cell share their dust

## How the result will be read

If wrong labels caused the whole loss, $R$ would be about 0.27. If they caused none of it, $R$ would be 1. The half-way point is 0.64.

| 95% interval of $R$ | Reading | What follows |
|---|---|---|
| All below 0.64 | Wrong labels are the main cause | The weights of the selection model are the wrong tool. Leave out dusty sky, or find labels that allow for dust |
| All above 0.64 | Wrong labels are not the main cause | The loss lies in the catalogues or in the true mix. The secondary counts may show which |
| Includes 0.64 | Undecided | Treat dusty sky as unusable until there is more evidence |

With 37 stars, the interval should be about ±0.2 wide, from star numbers and a rough allowance for shared dust. So the test can tell 0.27 from 1, and may not decide a value between 0.45 and 0.85.

No cut, weight or threshold changes because of this test alone.

## Also reported

These do not decide the reading.

* $R$ for medium dust, where the selection model keeps 80%, and for stars with S/N above 200
* where the relabelled stars go: to low-α or to the gap
* the share of APOGEE high-α and low-α stars with no AspGap chemistry, by dust
* the share of AspGap low-α stars that APOGEE calls high-α, by dust. It depends on which stars APOGEE chose to observe
* the share of true high-α stars in the [parent sample](selection-model.md#the-stars) that are in Tier 2, by dust. Only 34 are behind thick dust, so this will be rough

## What this will not show

* **The rate in the first-pass sample.** These giants include other types and reach further, so many are fainter, with noisier spectra. A low $R$ could come partly from that. $R$ is therefore repeated with a term for the brightness in G
* **Whether the true mix changes behind dust.** APOGEE chose its fields and targets, so its counts cannot measure the mix
* **Errors in APOGEE’s own labels.** They are larger at low signal-to-noise. The clear stars have the same cut, which removes most of the effect from $R$

## What had been seen

* The results of the [selection model](../results/selection-model.md), the [count audit](../results/count-audit.md) and the earlier [comparison with APOGEE](../results/errors-and-selection.md#stars-in-the-wrong-population), which included a split by the red clump catalogue’s own dust
* The counts in the table above, and the same counts for low-α stars and for smaller samples. They use APOGEE’s labels, dust and signal-to-noise only. They were used to choose the sample, to join the dust classes and to check that the test could work. **AspGap’s labels were not read**
