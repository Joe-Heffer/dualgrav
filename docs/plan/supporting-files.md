# Supporting files

The plan draws on scripts and notes from an earlier folder. All the files listed here are now in this repository. The scripts are the original versions, and are not covered by the tests.

## Scripts

| Script | What it does |
|---|---|
| [`dual-species-toy-simulation.py`](https://github.com/Joe-Heffer/dualgrav/blob/main/archive/dual-species-toy-simulation.py) | The original particle simulation |
| [`dual-species-diagnostic-checks.py`](https://github.com/Joe-Heffer/dualgrav/blob/main/archive/dual-species-diagnostic-checks.py) | The noise-free check, false-signal estimates and $\sigma^2$ fit |
| [`phase-winding-check.py`](https://github.com/Joe-Heffer/dualgrav/blob/main/archive/phase-winding-check.py) | How far the spiral should wind at each velocity dispersion |
| [`abundance-contour-check.py`](https://github.com/Joe-Heffer/dualgrav/blob/main/archive/abundance-contour-check.py) | Pointwise errors for each population, and an abundance-based estimate |
| [`baseline-population-check.py`](https://github.com/Joe-Heffer/dualgrav/blob/main/archive/baseline-population-check.py) | Error against velocity dispersion, with selection, tilt and noise added |
| [`driven-disturbance-check.py`](https://github.com/Joe-Heffer/dualgrav/blob/main/archive/driven-disturbance-check.py) | Errors under a continuing spiral-like force |
| [`north-south-averaging-checks.py`](https://github.com/Joe-Heffer/dualgrav/blob/main/archive/north-south-averaging-checks.py) | Averaging the two sides of the plane, with and without self-gravity |
| [`conditional-method-check.py`](https://github.com/Joe-Heffer/dualgrav/blob/main/archive/conditional-method-check.py) | Fits with the density left free, and two populations with shared selection |
| [`li-widrow-force-check.py`](https://github.com/Joe-Heffer/dualgrav/blob/main/archive/li-widrow-force-check.py) | Accelerations from the published cold and hot fits |
| [`observed-breathing-check.py`](https://github.com/Joe-Heffer/dualgrav/blob/main/archive/observed-breathing-check.py) | Errors and population differences for weak breathing and realistic dispersions |
| [`dr4-velocity-error-check.py`](https://github.com/Joe-Heffer/dualgrav/blob/main/archive/dr4-velocity-error-check.py) | False population differences from Gaia DR4 velocity errors |
| [`self-gravity-decay-check.py`](https://github.com/Joe-Heffer/dualgrav/blob/main/archive/self-gravity-decay-check.py) | How self-gravity changes the decay of errors. Also needs `numba` |

## Notes

The [evaluations](../evaluations/index.md) are kept as written.

| File | Supports |
|---|---|
| [`baseline-population-evaluation.md`](../evaluations/baseline-population-evaluation.md) | [Which population is best](toy-results.md#which-population-is-best) |
| [`novelty-report-evaluation.md`](../evaluations/novelty-report-evaluation.md) | [Limits of the searches](prior-work.md#limits-of-the-searches) |
| [`orbital-torus-imaging-evaluation.md`](../evaluations/orbital-torus-imaging-evaluation.md) | [Orbital Torus Imaging](prior-work.md#orbital-torus-imaging) |
| [`phase-spiral-methods-evaluation.md`](../evaluations/phase-spiral-methods-evaluation.md) | [Methods that use the phase spiral](prior-work.md#methods-that-use-the-phase-spiral) |
| [`population-vertical-motion-evaluation.md`](../evaluations/population-vertical-motion-evaluation.md) | [Vertical motion by population](prior-work.md#vertical-motion-by-population) |
| [`selection-free-methods-evaluation.md`](../evaluations/selection-free-methods-evaluation.md) | [Methods that avoid the spatial selection function](prior-work.md#methods-that-avoid-the-spatial-selection-function) |
| [`uniqueness-evaluation.md`](../evaluations/uniqueness-evaluation.md) | [When one snapshot fixes the acceleration](theory.md#when-one-snapshot-fixes-the-acceleration) |
| [`phase-spiral-references.bib`](https://github.com/Joe-Heffer/dualgrav/blob/main/docs/literature/phase-spiral-references.bib) | [Phase-spiral papers](related-work.md#phase-spiral-methods) |
