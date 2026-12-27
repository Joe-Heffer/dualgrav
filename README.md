# dualgrav

When stellar populations disagree about the Milky Way’s gravity, how much of the disagreement is caused by disequilibrium, and how much of the true error does it miss?

Most methods for measuring the Galaxy’s gravity assume that its stars are in a steady state. The Galaxy has been disturbed, so the answers contain an error. Two populations at the same place feel the same gravity. A difference between their estimates must therefore come from disequilibrium, selection effects or the method. Any error they share stays hidden.

## Status

**Nothing here yet supports a claim about gravity.** The repository contains a tested 1D toy model, and scripts that fetch and select a small sample of real stars. No gravity has been estimated from them.

The model follows a cold (12 km/s) and a hot (25 km/s) population in a fixed potential after a sudden kick. It measures the error in two steady-state estimates of vertical acceleration: a least-squares fit and the Jeans equation.

## Install and run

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

To make mock star samples with a known acceleration, run:

```sh
uv run python scripts/make_mock.py
```

This takes about a minute. It draws a million stars for each population, in a steady state and 200 Myr after a uniform or breathing kick. It writes:

* `mock.npz`: height in pc and vertical velocity in km/s of every star
* `mock.csv`: Jeans estimates from the stars, with standard errors, next to the noise-free and true values
* `mock.json`: parameters, random seed, git commit and package versions

To fetch the red clump stars in the development slice and count them, run:

```sh
uv run python scripts/fetch_development_slice.py
uv run python scripts/select_first_pass_sample.py
```

The first script streams up to about 2.5 GB and keeps about 260 MB in `data/`. It took about ten minutes. It fetches no velocities. The second writes `first_pass_counts.csv` and `first_pass_counts.json` to `results/`, and the selected stars to `data/`. The choices and counts are in [decision 0003](docs/decisions/0003-first-pass-sample.md).

To run the checks:

```sh
uv run ruff check .
uv run ruff format --check .
uv run pytest
```

## What the results do not show

* **The model leaves out self-gravity.** The plan reports that with self-gravity, both populations have the same error after a uniform kick, so their difference disappears.
* **It has one dimension.** It leaves out coupling between vertical and horizontal motion.
* **It has no selection effects or measurement errors.** Only the mock samples have sampling noise.
* **The kicks are idealised.** Their size and shape are not fitted to the Milky Way.
* **A small difference between populations does not mean a small error.** They can agree and both be wrong.

## Find out more

* [Project plan](docs/plan.md)
* [Guide to the documents](docs/README.md)
* [Planned work](https://github.com/Joe-Heffer/dualgrav/issues)
* [Instructions for coding agents](AGENTS.md)

## Licence

Undecided. No licence has been granted yet.
