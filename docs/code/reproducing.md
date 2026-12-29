# Reproducing the results

## Regenerate everything

```sh
git clone https://github.com/Joe-Heffer/dualgrav.git
cd dualgrav
uv sync --locked
scripts/reproduce.sh
```

This runs every script that needs no survey data, and writes to `results/`. It takes about four hours on four cores. The Stage 1 training runs at the held-out settings need about 12 GB of memory. `--list` shows the steps and `--output-dir` changes the folder. It carries on after a failure, and lists the failures at the end. [Getting started](getting-started.md) says what each script writes.

It never runs the [locked Stage 1 held-out runs](../methods/stage1-design.md#what-is-settled-and-what-is-left), and it downloads no data.

To repeat a published result, check out the commit that it records first.

## Use the container image

Each [release](https://github.com/Joe-Heffer/dualgrav/releases) publishes an image to the GitHub container registry. It holds the code at that release, the locked Python packages, uv, Pandoc and XeLaTeX. To regenerate the results without a network:

```sh
docker run --rm --network none -v "$PWD/results:/dualgrav/results" ghcr.io/joe-heffer/dualgrav:TAG
```

Replace `TAG` with the release tag. Add `paper/build.sh` after the tag to build the paper instead. To build the image from a checkout, run `docker build --tag dualgrav .`.

The image is for Linux on 64-bit x86. It holds no survey data. For results from real stars, mount your `data/` folder at `/dualgrav/data` and add `scripts/reproduce.sh --real` after the tag.

To get the same image later, use its digest in place of the tag. The `Dockerfile` alone may give a different image, because the Debian packages in it are not pinned.

## Results from real stars

Download the data with the [commands for real stars](getting-started.md#sample-of-real-stars), then run:

```sh
scripts/reproduce.sh --real
```

The data are not committed, and an archive or catalogue file can change. Each result records the SHA-256 hash of every data file that it read, under `input_sha256`. If two runs have different hashes, they started from different data.

## Compare two runs

```sh
scripts/reproduce.sh --output-dir results/first
scripts/reproduce.sh --output-dir results/second
uv run python scripts/results_manifest.py compare results/first results/second
```

The comparison reads the CSV files and the JSON files that hold results. It skips timings and run records. Two numbers agree if they differ by less than 1 part in 10⁶, or by less than 10⁻⁹. These limits allow for rounding on different machines. They were set before any two runs were compared. Do not loosen them to make a comparison pass.

## What is recorded

Each result has a JSON record of:

* the git commit, and whether there were uncommitted changes
* the command, its parameters and the random seed
* the hashes of `uv.lock` and of the data files read
* the operating system, processor type and versions of Python and the runtime packages

`scripts/reproduce.sh` also writes `manifest.json`, with the hash of every output file.

## What this does not cover

* No check compares the numbers written in `docs/results/` with the output of the scripts. Compare them by hand
* Outside the container, `uv.lock` fixes the Python packages only. It does not fix the operating system, its maths libraries, uv, Pandoc or XeLaTeX
* The container does not fix the processor
* The number of threads changes the order of some sums in the C kernels, so results can differ by rounding
* The same numbers from two runs show that the code is repeatable. They do not show that it is correct
