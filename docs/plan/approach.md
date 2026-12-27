# Working approach

The project lives in one repository and grows in layers. Papers are written from it when a layer answers a question. Start with a thin version of the whole chain, review the draft output, and then improve the weakest step.

## First pass

1. **Data:** a small Gaia DR3 sample of red clump stars near the Sun, split into two populations by chemistry
2. **Method:** a simple Jeans estimate of vertical acceleration for each population
3. **Check:** the same code run on a toy mock with a known answer
4. **Output:** one figure and a data table showing the difference between populations, with rough error bars
5. **Draft:** a short write-up with a list of what is not yet trusted

The first pass does not model selection properly and supports no claim about gravity. The [Stage 1 decision rules](stages.md#stage-1-decision) still govern any move to normalising flows.

## Development slice

The slice is a small part of the Gaia data used to build and debug the analysis. Use only this slice until the analysis choices are fixed, and leave it out of the final result, so that early looks cannot tune the answer.

It is Galactic longitude 60° to 120°. The cuts are in the [development slice specification](../specs/development-slice.md), and the sample is in the [first-pass sample specification](../specs/first-pass-sample.md).

## Layers

1. Forward model: 1D discs, fixed and self-gravitating, with kicks and forcing
2. Estimators: Jeans and pointwise methods
3. Errors and selection: noise, tilt and incompleteness
4. Experiments: the Stage 1 comparisons
5. Extensions: 3D simulations, flows and the full Gaia data

A data layer runs alongside these from the start. Each layer has tests, and later work depends only on tested parts.

## Outputs

* Code and a simulation suite, from the first pass
* A documented star sample with population labels and selection functions
* Maps of where populations disagree, once the method has passed its tests
* New observations, such as spectra to check velocities or abundances. Choose targets after Stage 2 shows which error matters most. Check existing survey archives first

## Publication

* A paper after Stage 1 or 2, and a second after Stage 5. Include the uniqueness argument in the first as a short theory section
* Release the code, simulated data and trained models
* Preprint, then a journal such as MNRAS or Physical Review D
