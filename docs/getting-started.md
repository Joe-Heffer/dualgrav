# Getting started

Install [uv](https://docs.astral.sh/uv/), then run:

```sh
git clone https://github.com/Joe-Heffer/dualgrav.git
cd dualgrav
uv sync
uv run python scripts/toy_reference_table.py
```

This takes a few seconds and writes three files to `results/`:

* `toy_reference.csv`: RMS errors by kick, height, time window, estimator and population
* `toy_reference.png`: error against time for both populations
* `toy_reference.json`: parameters, random seed, git commit and package versions

## Self-gravity

To run the model where the disc moves in its own gravity:

```sh
uv run python scripts/self_gravity_table.py
```

This takes about a minute and writes two files to `results/`:

* `self_gravity.csv`: RMS errors on each side of the plane and averaged, by kick, estimator and time window. The rows with no kick show the numerical error
* `self_gravity.json`: parameters, random seed, git commit and package versions

## Mock star samples

To make mock star samples with a known acceleration, run:

```sh
uv run python scripts/make_mock.py
```

This takes about a minute. It draws a million stars for each population, in a steady state and 200 Myr after a uniform or breathing kick. It writes:

* `mock.npz`: height in pc and vertical velocity in km/s of every star
* `mock.csv`: Jeans estimates from the stars, with standard errors, next to the noise-free and true values
* `mock.json`: parameters, random seed, git commit and package versions

## The first-pass sample

To fetch the red clump stars in the development slice and count them, run:

```sh
uv run python scripts/fetch_development_slice.py
uv run python scripts/select_first_pass_sample.py
```

The first script streams up to about 2.5 GB and keeps about 260 MB in `data/`. It took about ten minutes. It fetches no velocities. The second writes `first_pass_counts.csv` and `first_pass_counts.json` to `results/`, and the selected stars to `data/`. The choices and counts are in the [first-pass sample specification](specs/first-pass-sample.md).

## Figures that explain the method

To draw figures that explain the method, run:

```sh
uv run python scripts/explain_figures.py
```

It reads no survey data, and writes:

* `explain_slice.png`: the development slice, from above and from the side
* `explain_selection.png`: how the two populations of real stars are chosen, with the star counts
* `explain_populations.png`: the two populations in the toy model
* `explain_toy.png`: simulated stars after a breathing kick, and the error in each population over time
* `explain_figures.json`: parameters, git commit and package versions

The [figures page](figures.md) shows them.

## Checks

```sh
uv run ruff check .
uv run ruff format --check .
uv run pytest
```

## This site

To preview the site at <http://127.0.0.1:8000/dualgrav/>, run:

```sh
uv run --group docs mkdocs serve
```
