"""Run the held-out 1D Stage 1 simulations, once, and apply the decision rules.

The runs are locked. This script refuses unless the tag ``v0.2.0`` is in the
history of HEAD, nothing that affects the result has changed since that tag, and
the working tree is clean. It takes the correction factors fitted on training
runs from the JSON that ``stage1_training_design.py`` wrote.
"""

import argparse
import json
from dataclasses import asdict
from pathlib import Path

from stage1_training_design import (
    RunSettings,
    decision_scores,
    envelope_scores,
    extract_records,
    model8_scores,
    run_configs,
    without_late_self_gravity,
)

from dualgrav.calibration import build_stage1_1d_design, filter_runs_by_split
from dualgrav.provenance import lock_reasons, run_metadata
from dualgrav.simulation import Grid

TAG = "v0.2.0"
FROZEN_PATHS = ("src", "scripts", "docs/study", "uv.lock")
ROOT = Path(__file__).resolve().parents[1]

# Settings from docs/methods/convergence.md, for the Jeans estimators only. The fixed
# potential meets the limit on numerical error. Self-gravity misses it from 1,200 Myr,
# and is run under the conditions in docs/methods/stage1-design.md, which also has the
# check of window_n_v.
HELD_OUT_SETTINGS = RunSettings(
    fixed=Grid(t_max=1500.0, t_output=20.0),
    forced=Grid(t_max=1500.0, t_output=20.0),
    self_gravity=Grid(dt=0.25, dz=1.0, n_v=9601, t_max=1500.0, t_output=20.0),
    n_particles=1_600_000,
    window_n_v=601,
    table_spacing_pc=2.5,
)


def main() -> None:
    """Check the lock, run the held-out simulations and write the scores."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--training-json",
        type=Path,
        default=Path("results/stage1_training_design/stage1_training_design.json"),
    )
    parser.add_argument(
        "--output-dir", type=Path, default=Path("results/stage1_held_out")
    )
    args = parser.parse_args()

    reasons = lock_reasons(TAG, FROZEN_PATHS, ROOT)
    if reasons:
        parser.exit(1, "Held-out runs are locked:\n" + "\n".join(reasons) + "\n")

    training = json.loads(args.training_json.read_text(encoding="utf-8"))
    coefficients = {
        name: {pair: float(row["coefficient"]) for pair, row in training[name].items()}
        for name in ("decision", "decision_without_late_self_gravity")
    }
    specs = filter_runs_by_split(
        build_stage1_1d_design(), "held_out", allow_held_out=True
    )
    records, _ = extract_records(specs, run_configs(specs, HELD_OUT_SETTINGS))
    payload = {
        "decision": decision_scores(records, coefficients["decision"]),
        "decision_without_late_self_gravity": decision_scores(
            without_late_self_gravity(records),
            coefficients["decision_without_late_self_gravity"],
        ),
        "model8_comparison": model8_scores(records),
        "envelope": envelope_scores(records),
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
    for name in ("decision", "decision_without_late_self_gravity"):
        print(name, json.dumps(payload[name], indent=2))
    print("model8_comparison", json.dumps(payload["model8_comparison"], indent=2))
    print(f"Wrote {out_path}")


if __name__ == "__main__":
    main()
