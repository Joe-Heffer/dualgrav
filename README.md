# Stellar populations and the Milky Way’s gravity

[![CI](https://github.com/Joe-Heffer/dualgrav/actions/workflows/ci.yml/badge.svg)](https://github.com/Joe-Heffer/dualgrav/actions/workflows/ci.yml)
[![References](https://github.com/Joe-Heffer/dualgrav/actions/workflows/references.yml/badge.svg)](https://github.com/Joe-Heffer/dualgrav/actions/workflows/references.yml)
[![DeepWiki](https://img.shields.io/badge/DeepWiki-Joe--Heffer%2Fdualgrav-blue.svg?logo=data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAACwAAAAyCAYAAAAnWDnqAAAAAXNSR0IArs4c6QAAA05JREFUaEPtmUtyEzEQhtWTQyQLHNak2AB7ZnyXZMEjXMGeK/AIi+QuHrMnbChYY7MIh8g01fJoopFb0uhhEqqcbWTp06/uv1saEDv4O3n3dV60RfP947Mm9/SQc0ICFQgzfc4CYZoTPAswgSJCCUJUnAAoRHOAUOcATwbmVLWdGoH//PB8mnKqScAhsD0kYP3j/Yt5LPQe2KvcXmGvRHcDnpxfL2zOYJ1mFwrryWTz0advv1Ut4CJgf5uhDuDj5eUcAUoahrdY/56ebRWeraTjMt/00Sh3UDtjgHtQNHwcRGOC98BJEAEymycmYcWwOprTgcB6VZ5JK5TAJ+fXGLBm3FDAmn6oPPjR4rKCAoJCal2eAiQp2x0vxTPB3ALO2CRkwmDy5WohzBDwSEFKRwPbknEggCPB/imwrycgxX2NzoMCHhPkDwqYMr9tRcP5qNrMZHkVnOjRMWwLCcr8ohBVb1OMjxLwGCvjTikrsBOiA6fNyCrm8V1rP93iVPpwaE+gO0SsWmPiXB+jikdf6SizrT5qKasx5j8ABbHpFTx+vFXp9EnYQmLx02h1QTTrl6eDqxLnGjporxl3NL3agEvXdT0WmEost648sQOYAeJS9Q7bfUVoMGnjo4AZdUMQku50McDcMWcBPvr0SzbTAFDfvJqwLzgxwATnCgnp4wDl6Aa+Ax283gghmj+vj7feE2KBBRMW3FzOpLOADl0Isb5587h/U4gGvkt5v60Z1VLG8BhYjbzRwyQZemwAd6cCR5/XFWLYZRIMpX39AR0tjaGGiGzLVyhse5C9RKC6ai42ppWPKiBagOvaYk8lO7DajerabOZP46Lby5wKjw1HCRx7p9sVMOWGzb/vA1hwiWc6jm3MvQDTogQkiqIhJV0nBQBTU+3okKCFDy9WwferkHjtxib7t3xIUQtHxnIwtx4mpg26/HfwVNVDb4oI9RHmx5WGelRVlrtiw43zboCLaxv46AZeB3IlTkwouebTr1y2NjSpHz68WNFjHvupy3q8TFn3Hos2IAk4Ju5dCo8B3wP7VPr/FGaKiG+T+v+TQqIrOqMTL1VdWV1DdmcbO8KXBz6esmYWYKPwDL5b5FA1a0hwapHiom0r/cKaoqr+27/XcrS5UwSMbQAAAABJRU5ErkJggg==)](https://deepwiki.com/Joe-Heffer/dualgrav)

**Can two groups of stars tell us when we have measured the Milky Way’s gravity wrongly?**

We can’t see dark matter, but we can see how stars move. Stars near the Sun bob up and down through the disc of the Milky Way, and their motion shows how strongly gravity pulls them back. From that, astronomers can estimate how much matter is there, including dark matter.

Most of these estimates assume that the Galaxy has settled into a steady state ([de Salas and Widmark (2021)](https://arxiv.org/abs/2012.11477)). It hasn’t. Something has disturbed the disc, and its stars are still moving in response ([Antoja et al. (2018)](https://arxiv.org/abs/1804.10196)). That can throw the estimates off ([Haines et al. (2019)](https://arxiv.org/abs/1903.00607)), and it is hard to tell by how much.

> [!NOTE]
> Please get in touch or use the [interactive documentation](https://deepwiki.com/Joe-Heffer/dualgrav) to ask questions.

## What is a disturbance?

Here, a disturbance is anything that leaves the stars’ vertical motions out of balance with the gravity acting on them now. The disc may move up or down as a whole, which is called bending. Its two sides may move away from the plane and back, which is called breathing. A passing dwarf galaxy ([Widrow et al. (2014)](https://arxiv.org/abs/1404.4069)) or a spiral arm ([Ghosh et al. (2022)](https://arxiv.org/abs/2009.02343)) could cause motions like these.

The models in this project stand in for a disturbance with a ‘kick’, a sudden change in the vertical velocity of every star. The kicks do not reproduce any particular event and are not fitted to the Milky Way. The [models page](docs/methods/toy-models.md) describes them.

A poor choice of stars or a flaw in the method can also make estimates wrong. This project does not count these as disturbances.

## The idea

Take two groups of stars in the same place: a ‘cold’ group with slow vertical motions and a ‘hot’ group with faster ones. Both feel the same gravity, so both should give the same answer. If they disagree, something has gone wrong. The disturbance could be to blame, or the way the stars were selected, or the method itself.

There is a catch. Both groups can be wrong by the same amount, and then they agree on the wrong answer.

This project asks how much of the disagreement comes from the disturbance and how much of the error the comparison misses. [Banik, Widrow and Dodelson (2017)](https://doi.org/10.1093/mnras/stw2603) proposed using disagreement between populations to reveal disequilibrium, building on the multiple-population method of [Bovy and Rix (2013)](https://doi.org/10.1088/0004-637X/779/2/115). Their one-dimensional example also showed that populations can agree closely while all being wrong.

## The aim

**The aim is to find out how far this test can be trusted, and to apply it to real Gaia data.** We run it on simulated discs, where the true gravity is known, to measure the errors that it catches and misses. In parallel, we apply the same Jeans-based comparison to Gaia DR3 and DR4, after controlling for dust, selection, tilt and radial offsets.

The main output will be one combined paper covering both the simulation calibration (with tables showing how wrong an estimate can be when two populations agree) and the real Gaia analysis (or upper limits), pulsar cross-check and local dark matter uncertainty range. The code, simulated data and analysis pipeline will be released with it. Normalising-flow maps and a joint disequilibrium fit are conditional follow-ups. The [question page](docs/project/question.md#purpose) says more.

## Try it

Install [uv](https://docs.astral.sh/uv/), then run:

```sh
git clone https://github.com/Joe-Heffer/dualgrav.git
cd dualgrav
uv sync
uv run python scripts/toy_reference_table.py
```

This takes a few seconds. It saves a chart, `toy_reference.png`, in the `results/` folder, along with the numbers behind it. The [getting started guide](docs/code/getting-started.md) covers the other models, the output files and the tests. [Reproducing the results](docs/code/reproducing.md) regenerates them all with one command.

## Find out more

* [Documentation site](https://joe-heffer.github.io/dualgrav/), with figures and a code reference
* [Working draft paper](https://joe-heffer.github.io/dualgrav/paper/) ([PDF](https://joe-heffer.github.io/dualgrav/paper/dualgrav-paper.pdf), [EPUB](https://joe-heffer.github.io/dualgrav/paper/dualgrav-paper.epub)), rebuilt from `main`
* [The question](docs/project/question.md), with the scientific background
* [Stages and decisions](docs/study/stages.md)
* [Planned work](https://github.com/Joe-Heffer/dualgrav/issues)
* [How to contribute](CONTRIBUTING.md)
* [Instructions for coding agents](AGENTS.md)

## Use of AI

AI tools, mainly Anthropic’s Claude, help with this project, including its code and documentation. I am responsible for everything in this repository. AI assistance is not independent review, and the results have not been peer reviewed. See [how AI is used](docs/code/ai-use.md).

## Licence

The code is released under the [MIT Licence](LICENSE).

The documentation and figures, including the README, the pages in `docs/` and the figures drawn from the code, are released under the [Creative Commons Attribution 4.0 International Licence (CC BY 4.0)](https://creativecommons.org/licenses/by/4.0/). Code samples within them are also available under the MIT Licence.

Please credit Joe Salvador Thornhill Heffer, using the details in [CITATION.cff](CITATION.cff). Cited papers and survey data remain under their own terms.
