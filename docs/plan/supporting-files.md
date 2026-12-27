# Supporting files

The plan draws on scripts and notes from an earlier folder. Only two of the scripts are in this repository so far. Results that rest on the others cannot yet be reproduced from their original code.

## Scripts

| Script | What it does | In the repository |
|---|---|---|
| `dual-species-toy-simulation.py` | The original particle simulation | [Yes](https://github.com/Joe-Heffer/dualgrav/blob/main/archive/dual-species-toy-simulation.py) |
| `dual-species-diagnostic-checks.py` | The noise-free check, false-signal estimates and $\sigma^2$ fit | [Yes](https://github.com/Joe-Heffer/dualgrav/blob/main/archive/dual-species-diagnostic-checks.py) |
| `phase-winding-check.py` | How far the spiral should wind at each velocity dispersion | No |
| `abundance-contour-check.py` | Pointwise errors for each population, and an abundance-based estimate | No |
| `baseline-population-check.py` | Error against velocity dispersion, with selection, tilt and noise added | No |
| `driven-disturbance-check.py` | Errors under a continuing spiral-like force | No |
| `north-south-averaging-checks.py` | Averaging the two sides of the plane, with and without self-gravity | No |
| `conditional-method-check.py` | Fits with the density left free, and two populations with shared selection | No |
| `li-widrow-force-check.py` | Accelerations from the published cold and hot fits | No |
| `observed-breathing-check.py` | Errors and population differences for weak breathing and realistic dispersions | No |
| `dr4-velocity-error-check.py` | False population differences from Gaia DR4 velocity errors | No |

## Notes

The report on population disagreement is in the repository:

* [`report.md`](../evaluations/population-disagreement/report.md) and [`citing-papers.md`](../evaluations/population-disagreement/citing-papers.md) support [Comparing populations](prior-work.md#comparing-populations) and [Limits of the searches](prior-work.md#limits-of-the-searches)

None of these is in the repository:

| File | Supports |
|---|---|
| `baseline-population-evaluation.md` | [Which population is best](toy-results.md#which-population-is-best) |
| `novelty-report-evaluation.md` | [Limits of the searches](prior-work.md#limits-of-the-searches) |
| `orbital-torus-imaging-evaluation.md` | [Orbital Torus Imaging](prior-work.md#orbital-torus-imaging) |
| `phase-spiral-methods-evaluation.md` | [Methods that use the phase spiral](prior-work.md#methods-that-use-the-phase-spiral) |
| `population-vertical-motion-evaluation.md` | [Vertical motion by population](prior-work.md#vertical-motion-by-population) |
| `selection-free-methods-evaluation.md` | [Methods that avoid the spatial selection function](prior-work.md#methods-that-avoid-the-spatial-selection-function) |
| `uniqueness-evaluation.md` | [When one snapshot fixes the acceleration](theory.md#when-one-snapshot-fixes-the-acceleration) |
| `phase-spiral-references.bib` | [Phase-spiral papers](related-work.md#phase-spiral-methods) |

When a file is found, put scripts in `archive/`, notes in `docs/evaluations/` and `.bib` files in `docs/literature/`.
