"""Run the held-out 1D Stage 1 simulations, once, and apply the decision rules.

The runs are locked. This script refuses unless the tag ``v0.2.0`` is in the
history of HEAD, nothing that affects the result has changed since that tag, and
the working tree is clean. It takes the correction factors fitted on training
runs from the JSON that ``stage1_training_design.py --settings held_out`` wrote.
"""

import argparse
import json
from dataclasses import asdict
from pathlib import Path
from typing import Any

from stage1_training_design import (
    DECISION_REPORTS,
    HELD_OUT_SETTINGS,
    OUTPUT_DIR,
    decision_reports,
    envelope_scores,
    extract_records,
    gain_scores,
    model8_scores,
    population_scores,
    run_configs,
    training_file,
    window_envelope_scores,
)

from dualgrav.calibration import build_stage1_1d_design, filter_runs_by_split
from dualgrav.provenance import lock_reasons, run_metadata

TAG = "v0.2.0"
FROZEN_PATHS = ("src", "scripts", "docs/study", "uv.lock")
ROOT = Path(__file__).resolve().parents[1]


def training_reasons(training: dict[str, Any]) -> list[str]:
    """Return why the factors in a training file may not be used.

    They must come from training runs at the settings of the held-out runs. An empty
    list means that they do.
    """
    parameters = training["provenance"]["parameters"]
    reasons = []
    if parameters.get("split") != "train":
        reasons.append("The correction factors are not from training runs.")
    if parameters.get("settings") != asdict(HELD_OUT_SETTINGS):
        reasons.append("The training runs did not use the held-out settings.")
    return reasons


def main() -> None:
    """Check the lock, run the held-out simulations and write the scores."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--training-json",
        type=Path,
        default=OUTPUT_DIR / training_file("held_out"),
    )
    parser.add_argument(
        "--output-dir", type=Path, default=Path("results/stage1_held_out")
    )
    args = parser.parse_args()

    reasons = lock_reasons(TAG, FROZEN_PATHS, ROOT)
    if reasons:
        parser.exit(1, "Held-out runs are locked:\n" + "\n".join(reasons) + "\n")

    training = json.loads(args.training_json.read_text(encoding="utf-8"))
    reasons = training_reasons(training)
    if reasons:
        parser.exit(1, "Wrong training file:\n" + "\n".join(reasons) + "\n")
    coefficients = {
        name: {pair: float(row["coefficient"]) for pair, row in training[name].items()}
        for name in DECISION_REPORTS
    }
    specs = filter_runs_by_split(
        build_stage1_1d_design(), "held_out", allow_held_out=True
    )
    records, _ = extract_records(specs, run_configs(specs, HELD_OUT_SETTINGS))
    payload = {
        **decision_reports(records, coefficients),
        "population_errors": population_scores(records),
        "gain_over_model8": gain_scores(records, training["gain_over_model8"]),
        "model8_comparison": model8_scores(records),
        "envelope": envelope_scores(records),
        "window_envelope": window_envelope_scores(records),
        "records": records,
        "coefficients_from": training["provenance"],
        "provenance": run_metadata(
            parameters={"split": "held_out", **asdict(HELD_OUT_SETTINGS)},
            seed=None,
        ),
    }
    args.output_dir.mkdir(parents=True, exist_ok=True)
    out_path = args.output_dir / "stage1_held_out.json"
    out_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    for name in (*DECISION_REPORTS, "model8_comparison", "gain_over_model8"):
        print(name, json.dumps(payload[name], indent=2))
    print(f"Wrote {out_path}")


if __name__ == "__main__":
    main()
