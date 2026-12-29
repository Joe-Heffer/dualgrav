# Repository and conventions

## Repository

The project grows in layers inside one repository. Later work needs to vary the potential, the dispersion and the height, and must depend only on tested code.

* Keep one installable package in `src/dualgrav/`, with a module for each part of the model. Add layers as new modules
* Use `uv`, `ruff`, `mypy` and `pytest`, with `numpy`, `scipy`, `matplotlib` and `gaiadr3-zeropoint` as the only runtime dependencies
* Use Hypothesis, a development dependency, to test exact rules on generated inputs. Fix its choices, so that CI repeats the same run
* `mypy` checks `src/`, `scripts/`, `docs_hooks/` and `.claude/hooks/` for interface mistakes, including untyped definitions, implicit re-exports and possibly undefined names. It does not check units or physics
* `tests/test_repo_checks.py` checks repository conventions, Lean module imports and theorem names, documentation navigation, code-reference and `AGENTS.md` module coverage, internal Markdown links, `deptry` script lists, `archive/` immutability, the development-slice constant, provenance metadata keys and script provenance imports, deterministic Hypothesis tests, no roadmap files, and script CLI `--help` output
* Put the shared ‘kick and follow’ step in `simulation.py`, because scripts and tests both need it
* Put run metadata in `provenance.py`, because every result must record how it was made. Regenerate results from the commit that they record
* Keep agent instructions in `AGENTS.md`. `CLAUDE.md` only imports that file
* Describe current choices in `docs/`, and edit them in place
* Plan work in GitHub issues, with no roadmap file
* The site build draws figures and animation frames with the scripts, through `docs_hooks/figures.py`. Animations are drawn in the browser by `docs/javascripts/animations.js`, with no library. Each has a pause button, does not start on its own if the reader asks for reduced motion, and falls back to a still figure
* Write maths in docs as `$…$` and `$$…$$`, which both the site and GitHub render. MathJax draws it on the site. The `privacy` plugin copies MathJax into the built site
* Keep paper summaries in `docs/literature/`, one file per paper, so that they are in the repository and on the site. The folder is flat because a paper can bear on several topics
* Give each fact one home in `docs/`, and link to it from elsewhere. `project/` holds the question and what is known, `study/` what will be done, `methods/` how the work is done now, `results/` what has been found and `code/` how to run it
* Keep original scripts unmodified in `archive/`
* Keep PDFs, survey data, generated results and personal data out of git. The one exception is `docs/images/`, which holds figures of real stars and their metadata. The site build cannot draw them without survey data. They hold binned counts, not catalogue rows

## Automated checks

| Check | Fails when | Set in |
|---|---|---|
| `ruff` | Code has a likely bug, unused argument, stray `print` in the package, too much complexity, or wrong formatting | `pyproject.toml` |
| `mypy` | Types do not agree, a definition is untyped, a re-export is implicit, or a name may be undefined | `pyproject.toml` |
| `lint-imports` | A module imports from its own layer or a higher one, or has no layer | `pyproject.toml` |
| `deptry` | An import is not declared, or a dependency is not used | `pyproject.toml` |
| `uv lock --check` | `uv.lock` does not match `pyproject.toml` | `.pre-commit-config.yaml` and `scripts/check.py` |
| `actionlint`, `zizmor` | A workflow is wrong or unsafe | `.pre-commit-config.yaml` and `scripts/check.py` |
| File hooks | A file is private, too large, badly formed, has a case conflict, has invalid JavaScript, or must not be committed | `.pre-commit-config.yaml` |
| `tests/test_repo_checks.py` | A repository convention is broken, a warning or check is newly silenced, a test is newly skipped or non-deterministic, an internal link is broken, or a runtime dependency is added | the file itself |
| Coverage | Less than 95% of the package is run by the tests. It was 97% when the floor was set | `pyproject.toml` |

CI runs all of these. Lean and the reference lookup have their own workflows.

Claude Code also runs the hooks set in `.claude/settings.json`:

* At the start of a session, it installs the dependencies and git hooks
* Before an edit, it refuses changes to `archive/` and `uv.lock`, and asks the user before changes to the research definition, the reference values, the hooks, `.pre-commit-config.yaml` and `.github/workflows/`
* Before a shell command, it refuses a push to `main` (including `refs/heads/main` and deletions), force-pushes (including `--force-with-lease`), `core.hooksPath` overrides, `SKIP=` on commit or push, `--no-verify`, and `git commit -n`
* After an edit, it formats and checks Python files with `ruff`, and checks edited workflow files with `actionlint` and `zizmor`
* Before the agent finishes, it runs `scripts/check.py`, and sends back any failure once

These catch mistakes and do not stop a determined agent. A shell command can edit a file without the edit rules seeing it. No check can tell whether a tolerance was loosened for a good reason, so review changes to tests and to `pyproject.toml`.

## Making a release

1. In a pull request, set the new version in `pyproject.toml`, `CITATION.cff` and `lean/lakefile.toml`, run `uv lock`, and merge it
2. Tag that commit on `main` and push the tag:

```sh
git switch main && git pull
git tag -a v0.2.0 -m v0.2.0
git push origin v0.2.0
```

The release workflow stops if the tag does not match all three versions or is not on `main`. It runs the CI checks on one Python version, builds the paper, publishes a GitHub release with the paper attached and publishes the [container image](reproducing.md#use-the-container-image). A tag with a suffix, such as `v0.2.0rc1`, makes a pre-release. The whole repository has one version and one tag, because the code, paper and proofs describe the same results. The release does not run the Lean or reference lookup workflows.

## Changing the documents

* Edit the page in place, in the same pull request as the code that it affects. Say why in the commit message
* Keep one page per topic. Add a page only for a new topic, and add it to `mkdocs.yml`
* Give the reason for each choice next to it
* Past versions are in the git history. For example, `git log -p --follow docs/methods/sample.md`
* The separate specification pages and numbered decision records that these replaced are also there. Use `git log -p -- docs/specs/ docs/decisions/`

Some choices protect the result from being tuned. Being able to edit these pages does not relax the research rules:

* Decision thresholds are fixed before runs, and are never adjusted after seeing a result
* If a method or a cut changes after any data or result has been seen, say so on the page. State what had been seen and what changed. The git history alone is not enough, because a reader of the result may not look there

## References

[`docs/references.json`](../references.json) lists every paper cited by arXiv identifier or DOI, in [CSL-JSON](https://github.com/citation-style-language/schema). Zotero and Pandoc can read it.

### Adding a citation

Link to the paper in the text, as `https://arxiv.org/abs/...` or `https://doi.org/...`. Then run:

```sh
uv run python scripts/update_references.py
```

### What CI checks

| Check | Fails when |
|---|---|
| Tests | A cited identifier has no record, or a record is not cited |
| Tests | An author and year in the text fit no record |
| Tests | A line links one arXiv paper but names a different first author or year |
| `scripts/verify_references.py` | A record’s paper does not exist, or its title, authors or year differ from the source |

The last check needs the network, so it has its own workflow, `.github/workflows/references.yml`. It runs when the records or the checking scripts change on a pull request or on `main`, and by hand. It does not run on a schedule, so a change at a source is found only on the next such run. It can fail when a source is unavailable, or when a paper’s title or authors change. In the second case, delete the record and run the update script again.

### What CI does not check

* Whether a paper supports the sentence that cites it, including any figure quoted from it
* A named source with no arXiv identifier or DOI, where it is listed in `UNCHECKED` in `tests/test_references.py`
* A citation written in another form, such as a name without a year

### What a record holds

* `id` is the arXiv identifier or the DOI
* For arXiv papers, `issued` is the year of the preprint. It can be earlier than the journal year used in the text
* `DOI` on an arXiv record is the published version, where the authors had given it to arXiv when the record was made
