"""Compare a weak breathing kick and close populations with an early table.

The disc moves in its own gravity. The assumptions, tolerances and rules are in
docs/methods/toy-models.md, under "Realistic breathing". They were fixed before the
first run.

Usage: uv run python scripts/realistic_breathing.py [--output-dir results]
"""

import argparse
import csv
import json
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict, replace
from pathlib import Path

import numpy as np
from numpy.typing import NDArray

from dualgrav.compute import available_cpus
from dualgrav.disturbances import breathing_kick, no_kick
from dualgrav.estimators import ESTIMATORS, acceleration_error
from dualgrav.metrics import TIME_WINDOWS, windowed_rms
from dualgrav.mixing import mean_velocity
from dualgrav.provenance import run_metadata
from dualgrav.selfgravity import (
    SELF_GRAVITY_GRID,
    SelfGravitatingDisc,
    Table,
    simulate_self_gravitating,
)
from dualgrav.units import KMS_TO_PC_PER_MYR

KICK_AMPLITUDE_KMS = 2.0
BREATHING_SCALE_HEIGHT = 500.0
HEIGHTS = (400.0, 800.0)
PAIRS = ((12.0, 25.0), (16.0, 21.0), (19.0, 37.0))
SURFACE_DENSITY_EACH = 26.5
GRID = replace(SELF_GRAVITY_GRID, n_v=2401, t_max=600.0)
TABLE = Table(z_max=8000.0, n_z=3201)
"""The default spacing, with more reach. The default ends too soon for 37 km/s."""

N_PARTICLES = 400_000
WINDOWS = TIME_WINDOWS

RMS_TOLERANCE_KMS = 0.002
ROUNDING_PERCENT = 0.05
GRADIENT_TOLERANCE = 0.05
"""Tolerances for the early table. Never change these after a run."""

EARLY_SHARES = {
    (400.0, 100.0): (4.8, 1.9, 2.6),
    (400.0, 300.0): (1.7, 0.5, 0.5),
    (800.0, 100.0): (7.0, 2.8, 4.6),
    (800.0, 300.0): (4.5, 1.5, 1.5),
}
"""Difference as a percentage of the true acceleration, by height and start of the
time window, for each of ``PAIRS``. From docs/results/early-checks.md."""

EARLY_GRADIENTS = (0.5, 2.0)
"""Smallest and largest breathing gradient in km/s/kpc, for 12 to 25 km/s."""

SHARED = "shared"
"""Name of the case in which 12 and 25 km/s stars supply all the gravity."""


def make_disc(gravity: str) -> SelfGravitatingDisc:
    """Return the disc for the main case, or for a pair such as "16_21"."""
    if gravity == SHARED:
        tracers = tuple(sigma for pair in PAIRS[1:] for sigma in pair)
        return SelfGravitatingDisc(tracer_sigmas_kms=tracers)
    pair = tuple(float(sigma) for sigma in gravity.split("_"))
    return SelfGravitatingDisc(pair, (SURFACE_DENSITY_EACH,) * 2)


def run(gravity: str, kicked: bool) -> dict[str, list[dict]]:
    """Return the differences, and the errors and breathing gradients, of one disc."""
    disc = make_disc(gravity)
    kick = (
        breathing_kick(KICK_AMPLITUDE_KMS, BREATHING_SCALE_HEIGHT)
        if kicked
        else no_kick
    )
    result = simulate_self_gravitating(disc, kick, HEIGHTS, GRID, TABLE, N_PARTICLES)
    times = next(iter(result.snapshots.values())).times
    truth = result.true_acceleration / KMS_TO_PC_PER_MYR
    kick_kms = KICK_AMPLITUDE_KMS if kicked else 0.0
    label = {"gravity": gravity, "kick_kms": kick_kms}
    rows: dict[str, list[dict]] = {"differences": [], "errors": []}

    def add(kind: str, extra: dict, values: NDArray[np.float64]) -> None:
        for window in WINDOWS:
            sizes = windowed_rms(values, times, window)
            pulls = windowed_rms(truth, times, window)
            for height, size, pull in zip(HEIGHTS, sizes, pulls, strict=True):
                rows[kind].append(
                    {
                        **label,
                        **extra,
                        "height_pc": height,
                        "window_start_myr": window[0],
                        "window_stop_myr": window[1],
                        "rms": round(float(size), 5),
                        "percent_of_true": round(100 * float(size / pull), 3),
                        "true_kms_per_myr": round(float(pull), 4),
                    }
                )

    for estimator in ESTIMATORS:
        errors = {
            sigma: acceleration_error(shots, result.true_acceleration, estimator)
            for sigma, shots in result.snapshots.items()
        }
        for cold, hot in PAIRS:
            if cold in errors and hot in errors:
                extra = {"estimator": estimator, "cold_kms": cold, "hot_kms": hot}
                add("differences", extra, errors[cold] - errors[hot])
        for sigma, values in errors.items():
            add("errors", {"quantity": estimator, "sigma_kms": sigma}, values)
    for sigma, shots in result.snapshots.items():
        flow = mean_velocity(shots) / KMS_TO_PC_PER_MYR
        gradient = flow / (np.array(HEIGHTS) / 1000)
        extra = {"quantity": "breathing_gradient_kms_per_kpc", "sigma_kms": sigma}
        add("errors", extra, gradient)
    return rows


def compare_early(rows: dict[str, list[dict]]) -> list[dict]:
    """Set every case beside the early table."""
    comparison = []
    for row in rows["differences"]:
        key = (row["height_pc"], row["window_start_myr"])
        if key not in EARLY_SHARES or row["kick_kms"] == 0:
            continue
        early = EARLY_SHARES[key][PAIRS.index((row["cold_kms"], row["hot_kms"]))]
        allowed = 100 * RMS_TOLERANCE_KMS / row["true_kms_per_myr"] + ROUNDING_PERCENT
        comparison.append(
            {
                **{name: row[name] for name in list(row)[:8]},
                "early_percent": early,
                "this_model_percent": row["percent_of_true"],
                "tolerance_percent": round(allowed, 3),
                "matches": abs(row["percent_of_true"] - early) <= allowed,
                "planned": row["gravity"] == SHARED
                and row["estimator"] == "least_squares",
            }
        )
    return comparison


def compare_gradients(rows: dict[str, list[dict]]) -> list[dict]:
    """Compare the range of breathing gradients with the early range."""
    found = [
        row["rms"]
        for row in rows["errors"]
        if row["quantity"].startswith("breathing")
        and row["gravity"] == SHARED
        and row["kick_kms"] > 0
        and row["window_start_myr"] == 100
        and row["sigma_kms"] in PAIRS[0]
    ]
    return [
        {
            "quantity": name,
            "early_kms_per_kpc": early,
            "this_model_kms_per_kpc": value,
            "matches": abs(value - early) <= GRADIENT_TOLERANCE,
        }
        for name, early, value in zip(
            ("smallest", "largest"),
            EARLY_GRADIENTS,
            (min(found), max(found)),
            strict=True,
        )
    ]


def write_csv(path: Path, rows: list[dict]) -> None:
    """Write rows that share the same columns."""
    with path.open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(f"Wrote {path}")


def main() -> None:
    """Run every case and write the results."""
    parser = argparse.ArgumentParser(description="Compare weak breathing kicks.")
    parser.add_argument("--output-dir", type=Path, default=Path("results"))
    parser.add_argument("--workers", type=int, default=available_cpus())
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)

    cases = [(SHARED, True), (SHARED, False), ("16_21", True), ("19_37", True)]
    with ProcessPoolExecutor(args.workers) as pool:
        results = list(pool.map(run, *zip(*cases, strict=True)))
    rows = {
        kind: [row for result in results for row in result[kind]]
        for kind in ("differences", "errors")
    }
    for kind, table in rows.items():
        write_csv(args.output_dir / f"realistic_breathing_{kind}.csv", table)
    write_csv(
        args.output_dir / "realistic_breathing_early_table.csv", compare_early(rows)
    )
    write_csv(
        args.output_dir / "realistic_breathing_gradients.csv", compare_gradients(rows)
    )
    metadata = run_metadata(
        {
            "discs": {name: asdict(make_disc(name)) for name, _ in cases},
            "grid": asdict(GRID),
            "table": asdict(TABLE),
            "particles_per_population": N_PARTICLES,
            "heights_pc": HEIGHTS,
            "pairs_kms": PAIRS,
            "kick_amplitude_kms": KICK_AMPLITUDE_KMS,
            "breathing_scale_height_pc": BREATHING_SCALE_HEIGHT,
            "estimators": list(ESTIMATORS),
            "time_windows_myr": WINDOWS,
            "rms_tolerance_kms_per_myr": RMS_TOLERANCE_KMS,
            "rounding_percent": ROUNDING_PERCENT,
            "gradient_tolerance_kms_per_kpc": GRADIENT_TOLERANCE,
        },
        seed=None,
    )
    record = args.output_dir / "realistic_breathing.json"
    record.write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {record}")


if __name__ == "__main__":
    main()
