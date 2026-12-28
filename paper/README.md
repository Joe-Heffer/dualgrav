# Working Draft Paper

This directory holds the first working draft of a short paper summarising the
current `dualgrav` results. The source is written in Pandoc Markdown and cites
records directly from [`docs/references.json`](../docs/references.json).

## Source files

* `paper.md`: main manuscript text, equations, tables, and figure references
* `metadata.yaml`: Pandoc title, author, date, bibliography, and PDF settings
* `preamble.tex`: XeLaTeX preamble for PDF output
* `style.css`: shared stylesheet for HTML and EPUB outputs
* `build.sh`: script that generates figures and builds HTML, EPUB, and PDF

Generated outputs are written to `paper/build/`, which is ignored by git.

## Requirements

Python dependencies are managed by `uv` (`uv sync --locked`). Document
conversion requires Pandoc and XeLaTeX. On Ubuntu 24.04:

```sh
sudo apt-get update
sudo apt-get install -y --no-install-recommends \
  pandoc \
  texlive-xetex \
  texlive-latex-recommended \
  texlive-latex-extra \
  texlive-fonts-recommended \
  lmodern
```

## Building

From the repository root, run:

```sh
./paper/build.sh
```

This generates the simulated figures in `paper/build/figures/` and writes:

* `paper/build/dualgrav-paper.html` (standalone HTML with embedded images and MathML)
* `paper/build/dualgrav-paper.epub` (EPUB 3 with MathML)
* `paper/build/dualgrav-paper.pdf` (PDF via XeLaTeX)

When iterating on the text only, reuse the existing figures with:

```sh
./paper/build.sh --no-figures
```

## Automated builds

GitHub Actions builds all three formats automatically in
[`.github/workflows/paper.yml`](../.github/workflows/paper.yml) and uploads
them as the `dualgrav-paper` workflow artifact. Pushes to `main` also build
and publish them via [`.github/workflows/docs.yml`](../.github/workflows/docs.yml)
to [GitHub Pages](https://joe-heffer.github.io/dualgrav/paper/) (`index.html`,
`dualgrav-paper.pdf`, and `dualgrav-paper.epub`).
