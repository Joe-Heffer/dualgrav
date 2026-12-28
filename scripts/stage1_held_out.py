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
    STRESS_SETTINGS,
    RunSettings,
    decision_scores,
    extract_records,
    run_configs,
    stress_scores,
    without_late_self_gravity,
)

from dualgrav.calibration import (
    build_stage1_1d_design,
    build_stage1_stress_design,
    filter_runs_by_split,
)
from dualgrav.provenance import lock_reasons, run_metadata
from dualgrav.simulation import Grid

TAG = "v0.2.0"
FROZEN_PATHS = ("src", "scripts", "docs/study", "uv.lock")
ROOT = Path(__file__).resolve().parents[1]

# Settings from docs/methods/convergence.md, for the Jeans estimators only. The fixed
# potential meets the limit on numerical error. Self-gravity misses it from 1,200 Myr,
# and is run under the conditions in docs/methods/stage1-design.md.
HELD_OUT_SETTINGS = RunSettings(
    fixed=Grid(t_max=1500.0, t_output=20.0),
    # Wider and finer than the default, for spiral-like forces close to resonance.
    # scripts/stage1_forcing_convergence.py checks the accuracy.
    forced=Grid(v_max=360.0, n_v=3601, dz=0.5, dt=0.5, t_max=1500.0, t_output=20.0),
    self_gravity=Grid(dt=0.25, dz=1.0, n_v=9601, t_max=1500.0, t_output=20.0),
    n_particles=1_600_000,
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
    stress_specs = filter_runs_by_split(
        build_stage1_stress_design(), "held_out", allow_held_out=True
    )
    stress, _ = extract_records(
        stress_specs, run_configs(stress_specs, STRESS_SETTINGS)
    )
    payload = {
        "decision": decision_scores(records, coefficients["decision"]),
        "decision_without_late_self_gravity": decision_scores(
            without_late_self_gravity(records),
            coefficients["decision_without_late_self_gravity"],
        ),
        "stress_test": stress_scores(stress, coefficients["decision"]),
        "records": records,
        "stress_records": stress,
        "coefficients_from": training["provenance"],
        "provenance": run_metadata(
            parameters={
                "split": "held_out",
                **asdict(HELD_OUT_SETTINGS),
                "stress_forced": asdict(STRESS_SETTINGS.forced),
            },
            seed=None,
        ),
    }
    args.output_dir.mkdir(parents=True, exist_ok=True)
    out_path = args.output_dir / "stage1_held_out.json"
    out_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    for name in ("decision", "decision_without_late_self_gravity", "stress_test"):
        print(name, json.dumps(payload[name], indent=2))
    print(f"Wrote {out_path}")


if __name__ == "__main__":
    main()
