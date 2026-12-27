# Stellar populations and the Milky Way’s gravity

When stellar populations disagree about the Milky Way’s gravity, how much of the disagreement is caused by disequilibrium, and how much of the true error does it miss?

Most methods for measuring the Galaxy’s gravity assume that its stars are in a steady state. The Galaxy has been disturbed, so the answers contain an error. Two populations at the same place feel the same gravity. A difference between their estimates must therefore come from disequilibrium, selection effects or the method. Any error they share stays hidden.

## Status

**Nothing here yet supports a claim about gravity.** The repository contains two tested 1D toy models, and scripts that fetch and select a small sample of real stars. No gravity has been estimated from them.

The first model follows a cold (12 km/s) and a hot (25 km/s) population in a fixed potential after a sudden kick. It measures the error in two steady-state estimates of vertical acceleration: a least-squares fit and the Jeans equation.

In the second model, the two populations supply the disc’s gravity, so the mid-plane moves with the stars. Only the dark matter halo is fixed.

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

For the model with self-gravity, run:

```sh
uv run python scripts/self_gravity_table.py
```

This takes about a minute and writes two files to `results/`:

* `self_gravity.csv`: RMS errors on each side of the plane and averaged, by kick, estimator and time window. The rows with no kick show the numerical error
* `self_gravity.json`: parameters, random seed, git commit and package versions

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

The first script streams up to about 2.5 GB and keeps about 260 MB in `data/`. It took about ten minutes. It fetches no velocities. The second writes `first_pass_counts.csv` and `first_pass_counts.json` to `results/`, and the selected stars to `data/`. The choices and counts are in the [first-pass sample specification](docs/specs/first-pass-sample.md).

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
To fetch the red clump stars in the development slice and count them, run:

```sh
uv run python scripts/fetch_development_slice.py
uv run python scripts/select_first_pass_sample.py
```

The first script streams up to about 2.5 GB and keeps about 260 MB in `data/`. It took about ten minutes. It fetches no velocities. The second writes `first_pass_counts.csv` and `first_pass_counts.json` to `results/`, and the selected stars to `data/`. The choices and counts are in the [first-pass sample specification](docs/specs/first-pass-sample.md).

To run the checks:

```sh
uv run ruff check .
uv run ruff format --check .
uv run pytest
```

## What the results do not show

* **The fixed potential exaggerates the difference after a uniform kick.** With self-gravity and the least-squares estimator, both populations have the same error, so their difference disappears. With the Jeans estimator used here, a difference remains, because the disc’s own motion adds to ⟨v²⟩.
* **One published figure is not reproduced.** For the mixed kick, the plan gives a cold–hot difference of 0.074 km/s/Myr. This model gives 0.087 north of the plane and 0.070 south. The cause is unknown.
* **The halo does not respond.** Its density is uniform and it stays still.
* **The models have one dimension.** They leave out coupling between vertical and horizontal motion.
* **They have no selection effects or measurement errors.** Only the mock samples have sampling noise. They use the fixed potential, without self-gravity.
* **The kicks are idealised.** Their size and shape are not fitted to the Milky Way.
* **A small difference between populations does not mean a small error.** They can agree and both be wrong.

## Find out more

* [Documentation site](https://joe-heffer.github.io/dualgrav/)
* [Project plan](docs/plan.md)
* [Guide to the documents](docs/README.md)
* [Planned work](https://github.com/Joe-Heffer/dualgrav/issues)
* [Instructions for coding agents](AGENTS.md)

## Licence

Undecided. No licence has been granted yet.
