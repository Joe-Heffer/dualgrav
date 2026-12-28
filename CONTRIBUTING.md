# Contributing

Questions, bug reports and corrections are welcome. So are small fixes to the code and documentation.

## Before you start

* [Open an issue](https://github.com/Joe-Heffer/dualgrav/issues) before a large change, or one that affects the method or the results
* The [question](docs/project/question.md) and the [study design](docs/study/stages.md) set the scientific direction. Suggest changes to them in an issue
* Do not put personal data, survey data, PDFs or generated results in a commit. See the [repository conventions](docs/code/contributing.md)
* If you work with real data, use only the [development slice](docs/methods/sample.md#the-development-slice)

## Making a change

Set up the project as described in [getting started](docs/code/getting-started.md). Work on a branch and open a pull request against `main`.

Install the git hooks once. They check each commit, and run the tests before a push:

```sh
uv run pre-commit install
```

Before you open a pull request, run every test and build the site:

```sh
uv run python scripts/check.py --full
```

## Code and writing

* A new physics function needs a test against a known answer or a limiting case
* If a test fails, find the cause. Do not loosen a tolerance or change a reference value to make it pass
* Ask before adding a runtime dependency
* Update the relevant page in [`docs/`](docs/) in the same pull request as the code
* After adding a citation, follow the [reference steps](docs/code/contributing.md#references)
* Write in plain British English with short sentences. State what a result does not show

[AGENTS.md](AGENTS.md) has the full conventions, including units and research rules. They apply to people as well as coding agents.

## Use of AI

You may use AI tools. You are responsible for what you submit. Name the tool in a `Co-Authored-By` line in the commit. See [how AI is used](docs/code/ai-use.md).

## Licence

By contributing, you agree that your code is released under the [MIT Licence](LICENSE), and your documentation and figures under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
