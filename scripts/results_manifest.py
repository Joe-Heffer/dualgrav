"""Record a set of results, or compare two sets.

``write`` saves ``manifest.json`` in the output folder, with the commit, the
environment and a hash of every file there. ``compare`` checks that two runs give
the same numbers. See docs/code/reproducing.md.

Usage: uv run python scripts/results_manifest.py write [--output-dir results]
       uv run python scripts/results_manifest.py compare FIRST SECOND
"""

import argparse
import csv
import json
import math
from pathlib import Path
from typing import Any

from dualgrav.provenance import file_sha256, run_metadata

# Two runs agree if each number agrees to this relative or absolute difference.
# Set in docs/code/reproducing.md.
RELATIVE_TOLERANCE = 1e-6
ABSOLUTE_TOLERANCE = 1e-9
# Parts of a JSON result that differ between any two runs.
VOLATILE_KEYS = {"provenance"}


def write(folder: Path) -> Path:
    """Write the manifest of a folder of results and return its path."""
    manifest = folder / "manifest.json"
    record = run_metadata({}, seed=None)
    record["output_sha256"] = {
        str(path.relative_to(folder)): file_sha256(path)
        for path in sorted(folder.rglob("*"))
        if path.is_file() and path.name not in {"manifest.json", "README.md"}
    }
    manifest.write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")
    return manifest


def differences(first: Any, second: Any, where: str) -> list[str]:
    """Return where two values differ by more than the tolerances."""
    if isinstance(first, dict) and isinstance(second, dict):
        keys = sorted((first.keys() | second.keys()) - VOLATILE_KEYS)
        return [
            found
            for key in keys
            for found in differences(first.get(key), second.get(key), f"{where}.{key}")
        ]
    if isinstance(first, list) and isinstance(second, list):
        if len(first) != len(second):
            return [f"{where}: {len(first)} and {len(second)} items"]
        return [
            found
            for index, pair in enumerate(zip(first, second, strict=True))
            for found in differences(*pair, f"{where}[{index}]")
        ]
    try:
        numbers = float(first), float(second)
    except (TypeError, ValueError):
        return [] if first == second else [f"{where}: {first!r} and {second!r}"]
    if all(map(math.isnan, numbers)) or math.isclose(
        *numbers, rel_tol=RELATIVE_TOLERANCE, abs_tol=ABSOLUTE_TOLERANCE
    ):
        return []
    return [f"{where}: {first} and {second}"]


def read_result(path: Path) -> Any:
    """Read a CSV or JSON result."""
    text = path.read_text(encoding="utf-8")
    if path.suffix == ".json":
        return json.loads(text)
    return list(csv.reader(text.splitlines()))


def compared_files(folder: Path) -> set[str]:
    """Return the results to compare: CSV files, and JSON files that hold results.

    A JSON file beside a CSV file of the same name only records the run. Timing
    files differ between any two runs.
    """
    found = set()
    for path in folder.rglob("*"):
        if path.suffix not in {".csv", ".json"} or path.name == "manifest.json":
            continue
        if "timing" in path.stem:
            continue
        if path.suffix == ".json" and "parameters" in read_result(path):
            continue
        found.add(str(path.relative_to(folder)))
    return found


def compare(first: Path, second: Path) -> list[str]:
    """Return every difference between two folders of results."""
    names = [compared_files(folder) for folder in (first, second)]
    if not names[0] | names[1]:
        return ["No results to compare."]
    found = [f"{name}: only in one folder" for name in sorted(names[0] ^ names[1])]
    for name in sorted(names[0] & names[1]):
        found += differences(
            read_result(first / name), read_result(second / name), name
        )
    return found


def main() -> int:
    """Write a manifest, or compare two folders. Return 1 if they differ."""
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    write_command = commands.add_parser("write")
    write_command.add_argument("--output-dir", type=Path, default=Path("results"))
    compare_command = commands.add_parser("compare")
    compare_command.add_argument("first", type=Path)
    compare_command.add_argument("second", type=Path)
    args = parser.parse_args()
    if args.command == "write":
        print(f"Wrote {write(args.output_dir)}")
        return 0
    found = compare(args.first, args.second)
    for line in found:
        print(line)
    print(f"{len(found)} differences")
    return 1 if found else 0


if __name__ == "__main__":
    raise SystemExit(main())
