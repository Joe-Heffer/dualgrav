# Specifications

These pages describe how the project works now. The [project plan](../plan.md) remains the source of truth for the research.

* [Repository](repository.md): structure, tools and what stays out of git
* [Development slice](development-slice.md): the part of the sky that may be used, and what is held back
* [First-pass sample](first-pass-sample.md): the cuts, the data sources, the dividing line and the star counts
* [References](references.md): the machine-readable list of cited papers
* [Use of AI](ai-use.md): the tools, who is responsible and what has been checked
* [Numerical convergence](convergence.md): the largest acceptable change with resolution, and how it is measured
* [Jeans estimator](jeans-estimator.md): the two forms, which one decides, and why
* [First-pass Jeans estimate](first-pass-jeans.md): how the estimate is made from real stars, and the mock that checks it
* [Count audit](count-audit.md): where the sample loses stars, and why high-α counts are flat at +400 pc

## Changing a specification

* Edit the page in place, in the same pull request as the code that it affects. Say why in the commit message
* Keep one page per topic. Add a page only for a new topic
* Give the reason for each choice next to it
* Past versions are in the git history. For example, `git log -p docs/specs/development-slice.md`
* The numbered decision records that these pages replaced are also there. Use `git log -p -- docs/decisions/`

Some choices protect the result from being tuned. Being able to edit these pages does not relax the research rules:

* Decision thresholds are fixed before runs, and are never adjusted after seeing a result
* If a method or a cut changes after any data or result has been seen, say so on the page. State what had been seen and what changed. The git history alone is not enough, because a reader of the result may not look there
