# References

[`docs/references.json`](../references.json) lists every paper cited by arXiv identifier or DOI, in [CSL-JSON](https://github.com/citation-style-language/schema). Zotero and Pandoc can read it.

## Adding a citation

Link to the paper in the text, as `https://arxiv.org/abs/...` or `https://doi.org/...`. Then run:

```sh
uv run python scripts/update_references.py
```

## What CI checks

| Check | Fails when |
|---|---|
| Tests | A cited identifier has no record, or a record is not cited |
| Tests | An author and year in the text fit no record |
| Tests | A line links one arXiv paper but names a different first author or year |
| `scripts/verify_references.py` | A record’s paper does not exist, or its title, authors or year differ from the source |

The last check needs the network, so it has its own workflow, `.github/workflows/references.yml`. It runs when the records or the checking scripts change on a pull request or on `main`, once a week, and by hand. It can fail when a source is unavailable, or when a paper’s title or authors change. In the second case, delete the record and run the update script again.

## What CI does not check

* Whether a paper supports the sentence that cites it, including any figure quoted from it
* A named source with no arXiv identifier or DOI, where it is listed in `UNCHECKED` in `tests/test_references.py`
* A citation written in another form, such as a name without a year

## What a record holds

* `id` is the arXiv identifier or the DOI
* For arXiv papers, `issued` is the year of the preprint. It can be earlier than the journal year used in the text
* `DOI` on an arXiv record is the published version, where the authors had given it to arXiv when the record was made
