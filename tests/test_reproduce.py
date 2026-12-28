"""Checks on the script that regenerates results, and on their comparison."""

import json
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

from results_manifest import compare, write

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"

# Scripts that reproduce.sh does not run as steps, each for a reason.
NOT_STEPS = {
    "check.py",  # runs the code checks
    "fetch_development_slice.py",  # downloads survey data
    "results_manifest.py",  # run at the end, not as a step
    "stage1_held_out.py",  # locked, and run once
    "update_references.py",  # edits the reference records
    "verify_references.py",  # looks up the reference records
}


def test_every_script_is_a_step_or_excluded():
    shell = (SCRIPTS / "reproduce.sh").read_text(encoding="utf-8")
    steps = set(re.findall(r"^ *step (\w+\.py)", shell, re.MULTILINE))
    scripts = {path.name for path in SCRIPTS.glob("*.py")}
    assert not steps & NOT_STEPS
    assert steps | NOT_STEPS == scripts


def results(folder: Path, value: str, seconds: int) -> Path:
    folder.mkdir()
    (folder / "table.csv").write_text(f"name,error\ncold,{value}\n", encoding="utf-8")
    record = {"parameters": {}, "created_utc": seconds}
    (folder / "table.json").write_text(json.dumps(record), encoding="utf-8")
    found = {"provenance": {"created_utc": seconds}, "force": [1.0, 2.0]}
    (folder / "forces.json").write_text(json.dumps(found), encoding="utf-8")
    return folder


def test_runs_that_agree_within_rounding_match(tmp_path):
    first = results(tmp_path / "a", "0.25", 1)
    second = results(tmp_path / "b", "0.2500000001", 2)
    assert compare(first, second) == []


def test_a_changed_number_is_reported(tmp_path):
    first = results(tmp_path / "a", "0.25", 1)
    second = results(tmp_path / "b", "0.26", 1)
    assert compare(first, second) == ["table.csv[1][1]: 0.25 and 0.26"]


def test_a_missing_result_is_reported(tmp_path):
    first = results(tmp_path / "a", "0.25", 1)
    second = results(tmp_path / "b", "0.25", 1)
    (second / "forces.json").unlink()
    assert compare(first, second) == ["forces.json: only in one folder"]


def test_empty_folders_do_not_count_as_a_match(tmp_path):
    assert compare(tmp_path, tmp_path) == ["No results to compare."]


def test_manifest_hashes_each_result(tmp_path):
    folder = results(tmp_path / "a", "0.25", 1)
    record = json.loads(write(folder).read_text(encoding="utf-8"))
    assert sorted(record["output_sha256"]) == [
        "forces.json",
        "table.csv",
        "table.json",
    ]
