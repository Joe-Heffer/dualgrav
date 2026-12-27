"""Run the self-gravitating disc and write its table of errors and metadata.

The disc receives no kick, or a uniform, breathing or mixed kick. The script
measures errors on each side of the plane, their two-sided average, and the
difference between the cold and hot populations. The run with no kick shows the
numerical error.

Usage: uv run python scripts/self_gravity_table.py [--output-dir results]
"""

import argparse
import csv
import json
from dataclasses import asdict
from pathlib import Path

import numpy as np

from dualgrav.disturbances import breathing_kick, mixed_kick, no_kick, uniform_kick
from dualgrav.estimators import ESTIMATORS, acceleration_error
from dualgrav.metrics import windowed_rms
from dualgrav.populations import COLD_SIGMA_KMS, HOT_SIGMA_KMS
from dualgrav.provenance import run_metadata
from dualgrav.selfgravity import (
    SELF_GRAVITY_GRID,
    SelfGravitatingDisc,
    Table,
    simulate_self_gravitating,
)
from dualgrav.simulation import Grid

HEIGHT = 400.0
WINDOWS = ((0.0, 100.0), (100.0, 300.0))
KICK_AMPLITUDE_KMS = 5.0
BREATHING_SCALE_HEIGHT = 500.0
N_PARTICLES = 400_000
KICKS = {
    "none": no_kick,
    "uniform": uniform_kick(KICK_AMPLITUDE_KMS),
    "breathing": breathing_kick(KICK_AMPLITUDE_KMS, BREATHING_SCALE_HEIGHT),
    "mixed": mixed_kick(KICK_AMPLITUDE_KMS, BREATHING_SCALE_HEIGHT),
}


def main() -> None:
    """Run every case and write the results."""
    parser = argparse.ArgumentParser(description="Run the self-gravitating disc.")
    parser.add_argument("--output-dir", type=Path, default=Path("results"))
    output_dir = parser.parse_args().output_dir
    output_dir.mkdir(parents=True, exist_ok=True)

    disc, table = SelfGravitatingDisc(), Table()
    grid = Grid(**{**asdict(SELF_GRAVITY_GRID), "t_max": WINDOWS[-1][1]})
    rows = []
    for kick_name, kick in KICKS.items():
        run = simulate_self_gravitating(
            disc, kick, [-HEIGHT, HEIGHT], grid, table, N_PARTICLES
        )
        times = run.snapshots[HOT_SIGMA_KMS].times
        for estimator in ESTIMATORS:
            cold, hot = (
                acceleration_error(
                    run.snapshots[sigma], run.true_acceleration, estimator
                )
                for sigma in (COLD_SIGMA_KMS, HOT_SIGMA_KMS)
            )
            quantities = {
                "cold_error": cold,
                "hot_error": hot,
                "cold_minus_hot": cold - hot,
            }
            for quantity, (south, north) in (
                (name, values.T) for name, values in quantities.items()
            ):
                # Gravity reverses across the plane, so the south is subtracted.
                sides = np.column_stack([south, north, (north - south) / 2])
                for window in WINDOWS:
                    values = (f"{x:.4f}" for x in windowed_rms(sides, times, window))
                    rows.append([kick_name, estimator, quantity, *window, *values])

    metadata = run_metadata(
        {
            "disc": asdict(disc),
            "grid": asdict(grid),
            "table": asdict(table),
            "particles_per_population": N_PARTICLES,
            "height_pc": HEIGHT,
            "kicks": list(KICKS),
            "kick_amplitude_kms": KICK_AMPLITUDE_KMS,
            "breathing_scale_height_pc": BREATHING_SCALE_HEIGHT,
            "estimators": list(ESTIMATORS),
            "time_windows_myr": WINDOWS,
        },
        seed=None,
    )
    path = output_dir / "self_gravity.csv"
    with path.open("w", newline="", encoding="utf-8") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(
            [
                "kick",
                "estimator",
                "quantity",
                "window_start_myr",
                "window_stop_myr",
                "rms_south_kms_per_myr",
                "rms_north_kms_per_myr",
                "rms_averaged_kms_per_myr",
            ]
        )
        writer.writerows(rows)
    record = output_dir / "self_gravity.json"
    record.write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    for output in (path, record):
        print(f"Wrote {output}")


if __name__ == "__main__":
    main()
