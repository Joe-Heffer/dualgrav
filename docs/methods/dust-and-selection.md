# Packages for dust and selection effects

This page answers [issue 129](https://github.com/Joe-Heffer/dualgrav/issues/129). It was written after the [first pass](../results/first-pass.md) and the [count audit](../results/count-audit.md) had been seen. It changes no cut, method or result. No dust map or survey data were downloaded.

## Recommendation

* **Do not add `gaiaunlimited`.** It cannot describe our main losses without extra work, and the [count audit](../results/count-audit.md) already measures the loss of XP spectra in the sample volume
* **Test one dust map in a script, as an exploratory check.** Use the [Edenhofer et al. (2023)](https://arxiv.org/abs/2308.01295) 2 kpc map, reading only the slice. It gives an estimate of dust that does not come from the red clump catalogue
* **Keep both out of the package and its runtime dependencies** until the check shows a use for them

Both belong in the real-data track that runs alongside Stage 1 inside the development slice. That check is needed before locking real-data analysis choices, leaving the slice, or making any claim that rests on real stars.

## What each can describe

| Loss or cut | `gaiaunlimited` | Dust map |
|---|---|---|
| RUWE, parallax error, XP spectrum present | Can estimate each from counts in the Gaia archive | No |
| Radial velocity present | Has a precomputed all-sky function | No |
| AspGap chemistry | Could estimate its presence. Almost no stars with XP spectra lack it | No |
| Red clump catalogue (Tier 1 and 2) | Cannot without our own table of candidates and members | No |
| Wrong [α/M] or star type behind dust | No | Gives dust classes to test against |
| Stars too faint because of dust | No | Gives the extinction along each line of sight |

`gaiaunlimited` bins by sky position, brightness and colour. It does not bin by distance or height, which our estimates need. A dust map corrects nothing by itself. It would repeat the audit’s dust weighting with a second measure of dust.

## Packages

Versions were checked on PyPI on 27 December 2026.

| Package | Version | Licence | Notes |
|---|---|---|---|
| `gaiaunlimited` | 0.3.4 | MIT | Needs `healpy`, `pandas`, `xarray`, `scipy`, `astropy`, `astroquery` and more |
| `dustmaps` | 1.0.14 | GPL-2.0 or BSD-2-Clause | Needs `healpy`, `astropy`, `h5py` and `scipy` |
| `mwdust` | 1.8 | BSD | Similar needs. Not examined further |

`healpy`, which all three need, is GPL-2.0. This matters if it becomes a dependency of our MIT package.

## Keeping to the slice

* **`gaiaunlimited` precomputed functions** are made from all-sky data. Using them needs the project owner’s agreement
* **Its function for a chosen subset** queries the whole sky by default. Longitude limits can be added through its bins, but the result then fails when queried, because it expects every sky pixel. This was tried with invented counts
* **`dustmaps` downloads** are whole files. The Edenhofer 2 kpc mean map in HEALPix form is 4.1 GB. The server accepts requests for parts of a file (tried on the 1.25 kpc map), so a script could read only the slice, as `scripts/fetch_development_slice.py` does for AspGap. It would not use the package’s own download
* **The Bayestar web query** asks for chosen positions only. Its server, `argonaut.skymaps.info`, returned error 503 on every try

## Which dust map

| Map | Reach | Access on 27 December 2026 |
|---|---|---|
| Edenhofer et al. (2023), main | 1.25 kpc | Zenodo, parts of files can be read |
| Edenhofer et al. (2023), auxiliary | 2 kpc, from less data | Zenodo |
| Bayestar 2019 | Several kpc, declination above −30°, so all of the slice | Web query unavailable. The file download from Harvard Dataverse was refused (403) |

Our stars lie up to 2 kpc along the plane and 1.2 kpc from it, or about 2.3 kpc from the Sun. No Edenhofer map covers the far corners. Report the share of stars that are left out. The map’s authors call the 2 kpc version a validation run, so compare it with the main map where both reach.

The reach and footprint figures come from the packages and data notes. The papers have not been checked.

## Before running the check

The check has been made. Its [method](selection-model.md) and [results](../results/selection-model.md) have their own pages.

* Fix the dust classes and the way of reading the result, and write them here
* Note that the thresholds in the audit were chosen after a first look at the data
* Do not reuse the limits in A_Ks without converting units. Edenhofer uses its own measure of extinction
