"""Compare the Stage 1 training runs at the coarse and the held-out settings.

Reads the two files that ``stage1_training_design.py`` writes, and runs nothing. The
held-out settings also save forced and self-gravity runs more often, which gives
those runs more weight in every score. So each score is given for all the records,
and again for the records that both files have. Factors are fitted again each time.
"""

import argparse
import json
from pathlib import Path
from typing import Any

import numpy as np
from stage1_training_design import (
    OUTPUT_DIR,
    Records,
    decision_reports,
    model8_scores,
    training_file,
)

from dualgrav.provenance import run_metadata

LATE_WINDOWS = ((100.0, 600.0), (600.0, 1200.0), (1200.0, 1500.0))
"""Times in Myr. A record at a boundary belongs to the earlier window. The first
window also holds its own start."""
CHANGED_FIELDS = (
    "signed_difference",
    "signed_err_model9",
    "window_difference",
    "window_err_model9",
)
RecordKey = tuple[str, str, str, float]


def by_key(records: Records) -> dict[RecordKey, dict[str, float | str]]:
    """Index records by disturbance, pair, height and time."""
    out = {
        (
            str(r["disturbance"]),
            str(r["pair"]),
            str(r["height_pc"]),
            float(r["time_myr"]),
        ): r
        for r in records
    }
    if len(out) != len(records):
        raise ValueError("Two records have the same disturbance, pair, height and time")
    return out


def shared_records(coarse: Records, fine: Records) -> tuple[Records, Records]:
    """Return the records that both runs have, in the same order."""
    first, second = by_key(coarse), by_key(fine)
    keys = [key for key in first if key in second]
    return [first[key] for key in keys], [second[key] for key in keys]


def largest_changes(coarse: Records, fine: Records) -> list[dict[str, object]]:
    """Return the largest change in each quantity, by type of run and time.

    The inputs are matched records, as ``shared_records`` returns. Values are
    fractions of the true acceleration. The size in the fine run is given beside each
    change, because a change matters only next to the signal.
    """
    rows: list[dict[str, object]] = []
    groups = sorted({(str(r["gravity"]), str(r["kind"])) for r in fine})
    for gravity, kind in groups:
        for i, (start, end) in enumerate(LATE_WINDOWS):
            first = start if i == 0 else None
            pairs = [
                (a, b)
                for a, b in zip(coarse, fine, strict=True)
                if (b["gravity"], b["kind"]) == (gravity, kind)
                and (start < float(b["time_myr"]) <= end or b["time_myr"] == first)
            ]
            if not pairs:
                continue
            row: dict[str, object] = {
                "gravity": gravity,
                "kind": kind,
                "window_myr": [start, end],
                "n_records": len(pairs),
            }
            for name in CHANGED_FIELDS:
                old = np.array([float(a[name]) for a, _ in pairs])
                new = np.array([float(b[name]) for _, b in pairs])
                row[name] = {
                    "largest_change": float(np.max(np.abs(new - old))),
                    "rms_change": float(np.sqrt(np.mean((new - old) ** 2))),
                    "largest_in_fine": float(np.max(np.abs(new))),
                }
            rows.append(row)
    return rows


def short_scores(records: Records) -> dict[str, dict[str, dict[str, object]]]:
    """Return the main scores of every report and pair, with factors fitted here."""
    out: dict[str, dict[str, dict[str, object]]] = {}
    for name, report in decision_reports(records).items():
        out[name] = {}
        for pair, row in report.items():
            detection = row["detection"]
            if not isinstance(detection, dict):
                raise TypeError("Unexpected structure of the detection scores.")
            everything = detection["all"]
            out[name][pair] = {
                "coefficient": row["coefficient"],
                "error_reduction": row["error_reduction"],
                "error_reduction_with_noise": row["error_reduction_with_noise"],
                "reduction_passes": row["reduction_passes"],
                "median_threshold": row["median_threshold"],
                "steady_false_alarm_rate": row["steady_false_alarm_rate"],
                **{
                    key: everything[key]
                    for key in (
                        "n_cases",
                        "n_high",
                        "n_disturbances_high",
                        "detection_rate",
                        "disturbed_false_alarm_rate",
                        "verdict",
                    )
                },
            }
    return out


def verdict_changes(
    before: dict[str, dict[str, dict[str, object]]],
    after: dict[str, dict[str, dict[str, object]]],
) -> list[str]:
    """Name every verdict that differs between two sets of ``short_scores``."""
    return [
        f"{name} {pair} {key}: {row[key]} -> {after[name][pair][key]}"
        for name, report in before.items()
        for pair, row in report.items()
        for key in ("reduction_passes", "verdict")
        if row[key] != after[name][pair][key]
    ]


def compare(coarse: Records, fine: Records) -> dict[str, Any]:
    """Compare the scores and the records of two sets of training runs."""
    shared_coarse, shared_fine = shared_records(coarse, fine)
    sets = {
        "coarse": coarse,
        "coarse_shared": shared_coarse,
        "fine_shared": shared_fine,
        "fine": fine,
    }
    scores = {name: short_scores(records) for name, records in sets.items()}
    return {
        "n_records": {name: len(records) for name, records in sets.items()},
        "scores": scores,
        "model8_comparison": {n: model8_scores(records) for n, records in sets.items()},
        "verdict_changes": verdict_changes(scores["coarse"], scores["fine"]),
        "verdict_changes_shared": verdict_changes(
            scores["coarse_shared"], scores["fine_shared"]
        ),
        "largest_changes": largest_changes(shared_coarse, shared_fine),
    }


def main() -> None:
    """Compare the two files, print the main scores and write JSON output."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--coarse", type=Path, default=OUTPUT_DIR / training_file("coarse")
    )
    parser.add_argument(
        "--fine", type=Path, default=OUTPUT_DIR / training_file("held_out")
    )
    parser.add_argument(
        "--output-dir", type=Path, default=Path("results/stage1_settings_comparison")
    )
    args = parser.parse_args()
    coarse = json.loads(args.coarse.read_text(encoding="utf-8"))
    fine = json.loads(args.fine.read_text(encoding="utf-8"))
    result = compare(coarse["records"], fine["records"])
    payload = {
        **result,
        # The inputs' records go inside "provenance", which the comparison of two
        # reproductions ignores: they hold times and paths.
        "provenance": run_metadata(parameters={"split": "train"}, seed=None)
        | {"coarse_from": coarse["provenance"], "fine_from": fine["provenance"]},
    }
    args.output_dir.mkdir(parents=True, exist_ok=True)
    out_path = args.output_dir / "stage1_settings_comparison.json"
    out_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result["n_records"]))
    for report in ("decision", "decision_without_late_self_gravity"):
        for name, scores in result["scores"].items():
            for pair, row in scores[report].items():
                print(report, name, pair, json.dumps(row))
    print("Changed verdicts, all records:", result["verdict_changes"])
    print("Changed verdicts, shared records:", result["verdict_changes_shared"])
    print(f"Wrote {out_path}")


if __name__ == "__main__":
    main()
