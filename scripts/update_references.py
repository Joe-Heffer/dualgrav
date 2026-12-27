"""Add a CSL-JSON record to docs/references.json for every work cited in the repository.

Records that already exist are left alone, so corrections made by hand are kept.
arXiv papers come from DataCite (authors, title, year) and the arXiv API (DOI of
the published version). Other DOIs come from doi.org.
"""

import json
import re
import time
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
REFERENCES = ROOT / "docs" / "references.json"

ARXIV = re.compile(r"(?:arxiv\.org/(?:abs|pdf)/|arXiv:)(\d{4}\.\d{4,5})", re.IGNORECASE)
DOI = re.compile(r"(?:doi\.org/|doi:)(10\.\d{4,9}/[^\s\])>\"']+)", re.IGNORECASE)


def documents() -> list[Path]:
    """Return the files that may cite a paper."""
    paths = [*ROOT.glob("*.md")]
    for folder, pattern in (("docs", "*.md"), ("src", "*.py"), ("scripts", "*.py")):
        paths += (ROOT / folder).rglob(pattern)
    return paths


def cited() -> tuple[set[str], set[str]]:
    """Return the arXiv identifiers and DOIs cited in the documents and code."""
    paths = documents()
    text = "\n".join(path.read_text(encoding="utf-8") for path in paths)
    return set(ARXIV.findall(text)), {
        doi.rstrip(".,;:").lower() for doi in DOI.findall(text)
    }


def load() -> list[dict]:
    """Read the records."""
    return (
        json.loads(REFERENCES.read_text(encoding="utf-8"))
        if REFERENCES.exists()
        else []
    )


def fetch(url: str, accept: str = "*/*") -> bytes:
    """Download a URL."""
    request = urllib.request.Request(
        url, headers={"Accept": accept, "User-Agent": "dualgrav"}
    )
    with urllib.request.urlopen(request, timeout=60) as response:
        return response.read()


def csl(doi: str) -> dict:
    """Fetch the CSL-JSON record for a DOI."""
    return json.loads(
        fetch(f"https://doi.org/{doi}", "application/vnd.citationstyles.csl+json")
    )


def published_dois(identifiers: list[str]) -> dict[str, str]:
    """Ask arXiv for the published DOI of each paper, where the authors gave one."""
    url = "https://export.arxiv.org/api/query?max_results=1000&id_list=" + ",".join(
        identifiers
    )
    names = {"a": "http://www.w3.org/2005/Atom", "x": "http://arxiv.org/schemas/atom"}
    dois = {}
    for entry in ET.fromstring(fetch(url)).findall("a:entry", names):
        identifier = ARXIV.search(entry.findtext("a:id", "", names))
        doi = entry.findtext("x:doi", None, names)
        if identifier and doi:
            dois[identifier[1]] = doi.split()[0]
    return dois


def record(key: str, source: dict, **extra: str) -> dict:
    """Build a record from a source and our own fields."""
    kept = {
        name: source[name] for name in ("title", "author", "issued") if name in source
    }
    # Drop affiliations and other fields that CSL-JSON does not allow in a name.
    kept["author"] = [
        {k: v for k, v in author.items() if k in ("family", "given", "literal")}
        for author in kept.get("author", [])
    ]
    kept["title"] = " ".join(kept["title"].split())
    return {"id": key, **kept, **extra}


def main() -> None:
    """Add records for newly cited works."""
    records = load()
    have_arxiv = {r["number"].removeprefix("arXiv:") for r in records if "number" in r}
    have_doi = {r["DOI"].lower() for r in records if "DOI" in r}

    arxiv, dois = cited()
    new = sorted(arxiv - have_arxiv)
    published = published_dois(new) if new else {}
    for identifier in new:
        extra = {
            "type": "article",
            "publisher": "arXiv",
            "number": f"arXiv:{identifier}",
            "URL": f"https://arxiv.org/abs/{identifier}",
        }
        if identifier in published:
            extra["DOI"] = published[identifier]
        source = csl(f"10.48550/arXiv.{identifier}")
        records.append(record(f"arXiv:{identifier}", source, **extra))
        time.sleep(1)

    have_doi |= {doi.lower() for doi in published.values()}
    for doi in sorted(dois - have_doi):
        source = csl(doi)
        extra = {"type": "article-journal", "DOI": doi, "URL": f"https://doi.org/{doi}"}
        for name in ("container-title", "volume", "issue", "page"):
            if source.get(name):
                extra[name] = source[name]
        records.append(record(f"doi:{doi}", source, **extra))

    records.sort(key=lambda r: r["id"])
    REFERENCES.write_text(
        json.dumps(records, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    print(f"{len(records)} records in {REFERENCES.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
