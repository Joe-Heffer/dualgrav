# Dust and labels

This page reports whether dust makes AspGap give high-α stars the wrong label, in the development slice. The [method](../methods/dust-labels.md) fixed the sample, the measure and the way of reading it before any AspGap label was compared by these dust classes.

**The answer is undecided.** Behind thick dust, high-α stars keep their label 0.81 times as often as in clear sky. The 95% interval, 0.58 to 1.11, includes the half-way point of 0.64. Only 34 stars decide it.

## The share that keeps its label

$R$ is 1 if dust does not matter, and about 0.27 if wrong labels cause the whole loss seen by the [selection model](selection-model.md#share-kept-behind-dust). Only the first row decides the reading.

| APOGEE S/N | Dust | Same brightness | Stars | $R$ | 95% interval |
|---|---|---|---|---|---|
| Up to 200 | Thick | No | 34 | **0.81** | 0.58 to 1.11 |
| Up to 200 | Thick | Yes | 34 | 0.85 | 0.62 to 1.17 |
| Up to 200 | Medium | No | 55 | 0.96 | 0.82 to 1.10 |
| Up to 200 | Medium | Yes | 55 | 0.98 | 0.83 to 1.13 |
| Above 200 | Thick | No | 52 | 0.87 | 0.78 to 0.95 |
| Above 200 | Thick | Yes | 52 | 0.87 | 0.77 to 0.94 |
| Above 200 | Medium | No | 106 | 0.83 | 0.72 to 0.92 |
| Above 200 | Medium | Yes | 106 | 0.83 | 0.71 to 0.92 |

The stars with S/N above 200 may have trained AspGap. Their intervals lie above 0.64 and below 1, so dust seems to change some labels even for these.

## Where the stars go

Shares for stars with S/N up to 200, with standard errors from the scatter between patches of sky.

| Share | Clear | Medium | Thick |
|---|---|---|---|
| True high-α called low-α | 3 ± 1% | 9 ± 4% | 26 ± 9% |
| True high-α put in the gap | 12 ± 1% | 13 ± 5% | 12 ± 6% |
| True high-α without chemistry | 15 ± 3% | 14 ± 7% | 8 ± 3% |
| True low-α called high-α | 6 ± 1% | 3 ± 1% | 3 ± 1% |
| AspGap low-α that are truly high-α | 5 ± 1% | 1 ± 1% | 4 ± 1% |
| True high-α parent stars in Tier 2 | 52 ± 3% | 61 ± 7% | 41 ± 7% |

The share of high-α stars called low-α rises with dust: 9 of 34 behind thick dust. That alone is not enough to explain a loss of 70% or more.

## What follows

By the [rule set beforehand](../methods/dust-labels.md#how-the-result-will-be-read), dusty sky is treated as unusable until there is more evidence. A [dust limit](../methods/selection-model.md#a-dust-limit) is the next thing to try.

## What this does not show

* It does not show that dust leaves labels alone. An $R$ of 0.6 is still allowed
* It does not measure the rate in the first-pass sample. These giants include other types and reach further
* It does not say whether the true mix of stars differs behind dust

## How it was made

Run on 29 December 2026 at commit `07098bf`, with no uncommitted changes, random seed 1 and 1,000 draws. The run’s record lists the hash of every data file.

```sh
uv run python scripts/fetch_development_slice.py --apogee
uv run python scripts/dust_labels.py
```
