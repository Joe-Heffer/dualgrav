"""Every cited work has a record in docs/references.json, and the reverse."""

import importlib.util
import re
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "update_references.py"
spec = importlib.util.spec_from_file_location("update_references", SCRIPT)
references = importlib.util.module_from_spec(spec)
spec.loader.exec_module(references)


def test_records_are_complete_and_unique():
    records = references.load()
    ids = [r["id"] for r in records]
    assert len(ids) == len(set(ids))
    for r in records:
        assert all(
            r.get(name) for name in ("type", "title", "author", "issued", "URL")
        ), r["id"]


def test_records_match_citations():
    records = references.load()
    arxiv = {r["number"].removeprefix("arXiv:") for r in records if "number" in r}
    dois = {r["DOI"].lower() for r in records if "DOI" in r}
    cited_arxiv, cited_dois = references.cited()

    hint = "run scripts/update_references.py"
    assert not cited_arxiv - arxiv, hint
    assert not cited_dois - dois, hint
    unused = [
        r["id"]
        for r in records
        if r.get("number", "").removeprefix("arXiv:") not in cited_arxiv
        and r.get("DOI", "").lower() not in cited_dois
    ]
    assert not unused, "records that nothing cites"


# "Surname et al. (2024)", "Surname and Other (2024)" or "A, B and C (2024)"
MENTION = re.compile(
    r"(\b[A-Z][\w’'-]+)"
    r"(?: et al\.|(?:, [A-Z][\w’'-]+)* and [A-Z][\w’'-]+)? \(((?:19|20)\d\d)"
)

# Named in the text with no arXiv identifier or DOI, so nothing checks them.
# Do not add to this list without reading the source.
UNCHECKED = {"ClearPotential (2025)", "Hunt (2021)", "Price-Whelan (2025)"}

# Collaboration papers that are cited by the name of a lead author.
ALIASES = {("arXiv:1804.09380", "Katz")}


def matches(record: dict, name: str, year: str) -> bool:
    """Say whether a name and year in the text fit a record."""
    first = record["author"][0]
    family = first.get("family") or first.get("literal", "")
    # The journal year can be up to two years after the preprint.
    gap = int(year) - int(record["issued"]["date-parts"][0][0])
    named = name in family or (record["id"], name) in ALIASES
    return named and 0 <= gap <= 2


def lines():
    """Yield every line of every file that may cite a paper."""
    for path in references.documents():
        yield from path.read_text(encoding="utf-8").splitlines()


def test_authors_named_in_text_have_records():
    """A named author and year must fit a record, so a citation cannot be made up."""
    records = references.load()
    unmatched = {
        f"{name} ({year})"
        for line in lines()
        for name, year in MENTION.findall(line)
        if not any(matches(r, name, year) for r in records)
    }
    assert unmatched - UNCHECKED == set()


def test_authors_fit_the_paper_linked_beside_them():
    """A line that links one arXiv paper and names an author must name its author."""
    records = {r["id"]: r for r in references.load()}
    wrong = []
    for line in lines():
        identifiers = set(references.ARXIV.findall(line))
        mention = MENTION.search(line)
        if len(identifiers) == 1 and mention:
            record = records.get(f"arXiv:{identifiers.pop()}")
            if record and not matches(record, *mention.groups()):
                wrong.append(line)
    assert wrong == []
