# Repository

The project grows in layers inside one repository. Later work needs to vary the potential, the dispersion and the height, and must depend only on tested code.

* Keep one installable package in `src/dualgrav/`, with a module for each part of the model. Add layers as new modules
* Use `uv`, `ruff` and `pytest`, with `numpy` and `matplotlib` as the only runtime dependencies
* Put the shared “kick and follow” step in `simulation.py`, because scripts and tests both need it
* Put run metadata in `provenance.py`, because every result must record how it was made. Regenerate results from the commit that they record
* Keep agent instructions in `AGENTS.md`. `CLAUDE.md` only imports that file
* Describe current choices in `docs/specs/`, and edit them in place
* Plan work in GitHub issues, with no roadmap file
* The site build draws figures and animation frames with the scripts, through `docs_hooks/figures.py`. Animations are drawn in the browser by `docs/javascripts/animations.js`, with no library. Each has a pause button, does not start on its own if the reader asks for reduced motion, and falls back to a still figure
* Write maths in docs as `$…$` and `$$…$$`, which both the site and GitHub render. MathJax draws it on the site. The `privacy` plugin copies MathJax into the built site
* Keep paper summaries in `docs/literature/`, one file per paper, so that they are in the repository and on the site. The folder is flat because a paper can bear on several topics
* Keep original scripts unmodified in `archive/`
* Keep PDFs, survey data, generated results and personal data out of git. The one exception is `docs/images/`, which holds figures of real stars and their metadata. The site build cannot draw them without survey data. They hold binned counts, not catalogue rows
