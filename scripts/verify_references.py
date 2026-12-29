"""Check every record in docs/references.json against its source. Needs the network.

A record for a paper that does not exist, or whose title, authors, year or DOI
differ from the source, makes this fail.
"""

import sys
import time
import urllib.error

from update_references import csl, load, published_dois

ATTEMPTS = 3


def summary(source: dict) -> tuple:
    """Return the fields that identify a paper."""
    authors = [a.get("family") or a.get("literal") for a in source.get("author", [])]
    year = source["issued"]["date-parts"][0][0]
    return " ".join(source["title"].split()).casefold(), authors, int(year)


def fetch_source(doi: str) -> dict | None:
    """Return the source record, or None if the DOI does not exist.

    A 404 is tried again like any other error, because doi.org can give one for
    a DOI that exists.
    """
    for attempt in range(1, ATTEMPTS + 1):
        try:
            return csl(doi)
        except OSError as error:  # includes HTTPError and TimeoutError
            if isinstance(error, urllib.error.HTTPError):
                error.close()
                if attempt == ATTEMPTS and error.code == 404:
                    return None
            if attempt == ATTEMPTS:
                raise
        time.sleep(10 * attempt)
    return None


def main() -> int:
    """Report every record that does not match its source."""
    records = load()
    identifiers = [r["number"].removeprefix("arXiv:") for r in records if "number" in r]
    published = published_dois(identifiers)
    failures = []
    for r in records:
        identifier = r.get("number", "").removeprefix("arXiv:")
        doi = f"10.48550/arXiv.{identifier}" if identifier else r["DOI"]
        source = fetch_source(doi)
        if source is None:
            failures.append(f"{r['id']}: does not exist")
        elif summary(source) != summary(r):
            failures.append(f"{r['id']}: title, authors or year differ from the source")
        elif identifier and "DOI" in r and published.get(identifier) != r["DOI"]:
            failures.append(f"{r['id']}: arXiv does not give the DOI {r['DOI']}")
        time.sleep(1)
    print("\n".join(failures) or f"{len(records)} records match their sources")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
