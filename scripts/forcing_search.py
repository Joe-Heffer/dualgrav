"""Look for the cause of the mismatch with the early table for a continuing force.

This was written after the planned comparison in ``forcing_table.py`` had failed.
Its matches are not independent evidence. See "Continuing force" in
docs/results/toy-models.md.

Usage: uv run python scripts/forcing_search.py [--output-dir results]
"""

import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict
from pathlib import Path

import numpy as np
from forcing_table import (
    AMPLITUDE_KMS,
    CORRELATION_TOLERANCE,
    EARLY_COLUMNS,
    EARLY_TABLE,
    HEIGHTS,
    POTENTIAL,
    RMS_TOLERANCE_KMS,
    correlation,
    write_csv,
)

from dualgrav.compute import available_cpus
from dualgrav.disturbances import no_kick, spiral_forcing
from dualgrav.estimators import acceleration_error
from dualgrav.metrics import rms
from dualgrav.populations import COLD_SIGMA_KMS, HOT_SIGMA_KMS
from dualgrav.provenance import run_metadata
from dualgrav.simulation import Grid, forcing_history, simulate

RAMPS = (0.0, 600.0)
WINDOW = (600.0, 900.0)
GRID = Grid(n_v=1201, dt=0.5, t_output=10.0, t_max=900.0)


def run(period: float, ramp: float) -> list[dict]:
    """Return one row per height and figure in the early table."""
    forcing = spiral_forcing(AMPLITUDE_KMS, period, POTENTIAL.scale_height, ramp=ramp)
    errors = []
    for sigma in (COLD_SIGMA_KMS, HOT_SIGMA_KMS):
        snapshots = simulate(sigma, no_kick, POTENTIAL, HEIGHTS, GRID, forcing)
        times = snapshots.times
        truth = POTENTIAL.acceleration(HEIGHTS) + forcing_history(
            forcing, HEIGHTS, times
        )
        inside = (times >= WINDOW[0]) & (times < WINDOW[1])
        errors.append(acceleration_error(snapshots, truth, "least_squares")[inside])
    cold, hot = errors
    rows = []
    for i, height in enumerate(HEIGHTS):
        values = [float(rms(x[:, i])) for x in (cold, hot, cold - hot)]
        values.append(correlation(cold[:, i], hot[:, i]))
        tolerances = [RMS_TOLERANCE_KMS] * 3 + [CORRELATION_TOLERANCE]
        for name, early, value, tolerance in zip(
            EARLY_COLUMNS, EARLY_TABLE[period, height], values, tolerances, strict=True
        ):
            rows.append(
                {
                    "ramp_myr": ramp,
                    "period_myr": period,
                    "height_pc": height,
                    "quantity": name,
                    "early": early,
                    "this_model": round(value, 5),
                    "within_tolerance": bool(abs(value - early) <= tolerance),
                }
            )
    return rows


def main() -> None:
    """Run every case and write the results."""
    parser = argparse.ArgumentParser(description="Search for a gradual start.")
    parser.add_argument("--output-dir", type=Path, default=Path("results"))
    parser.add_argument("--workers", type=int, default=available_cpus())
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)

    periods = np.unique([period for period, _ in EARLY_TABLE]).tolist()
    cases = [(period, ramp) for ramp in RAMPS for period in periods]
    with ProcessPoolExecutor(args.workers) as pool:
        results = list(pool.map(run, *zip(*cases, strict=True)))
    write_csv(
        args.output_dir / "forcing_search.csv",
        [row for rows in results for row in rows],
    )
    metadata = run_metadata(
        {
            "potential": asdict(POTENTIAL),
            "grid": asdict(GRID),
            "periods_myr": periods,
            "ramps_myr": RAMPS,
            "time_window_myr": WINDOW,
            "amplitude_kms_per_myr": AMPLITUDE_KMS,
            "estimator": "least_squares",
        },
        seed=None,
    )
    record = args.output_dir / "forcing_search.json"
    record.write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {record}")


if __name__ == "__main__":
    main()
