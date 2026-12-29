"""Measure errors under a continuing spiral-like force, and compare an early table.

Both 1D models start in a steady state and then feel a force that repeats. The
assumptions, tolerances and rules are in docs/methods/toy-models.md, under
"Continuing force". They were fixed before the first run.

Usage: uv run python scripts/forcing_table.py [--output-dir results]
"""

import argparse
import csv
import json
from collections.abc import Iterator
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict, dataclass, replace
from pathlib import Path

import numpy as np
from numpy.typing import NDArray

from dualgrav.compute import available_cpus
from dualgrav.disturbances import no_kick, spiral_forcing
from dualgrav.estimators import ESTIMATORS, acceleration_error
from dualgrav.metrics import TIME_WINDOWS, windowed_rms
from dualgrav.populations import COLD_SIGMA_KMS, HOT_SIGMA_KMS
from dualgrav.potentials import DiscHaloPotential
from dualgrav.provenance import run_metadata
from dualgrav.selfgravity import (
    SELF_GRAVITY_GRID,
    SelfGravitatingDisc,
    Table,
    simulate_self_gravitating,
)
from dualgrav.simulation import forcing_history, simulate
from dualgrav.units import KMS_TO_PC_PER_MYR, G

LIMIT_KMS = 0.002
"""Largest acceptable numerical change in km/s/Myr. Never change this after a run."""

RMS_TOLERANCE_KMS = 0.002
CORRELATION_TOLERANCE = 0.02
"""Tolerances for the early table. Never change these after a run."""

HEIGHTS = (400.0, 800.0)
PERIODS = (100.0, 150.0, 200.0, 300.0, 600.0)
PHASES_DEG = (0.0, 90.0)
STRENGTH = 0.1
"""Force as a share of the disc's own pull."""

WINDOWS = (*TIME_WINDOWS, (0.0, 600.0))
MODELS = ("fixed", "self_gravity")
N_PARTICLES = 400_000
POTENTIAL = DiscHaloPotential()
DISC = SelfGravitatingDisc()
AMPLITUDE_KMS = STRENGTH * 2 * np.pi * G * POTENTIAL.surface_density / KMS_TO_PC_PER_MYR

EARLY_CASE = {
    "model": "fixed",
    "phase_deg": 0.0,
    "estimator": "least_squares",
    "window_start_myr": 300.0,
    "window_stop_myr": 600.0,
}
"""The case chosen before the first run to compare with the early table."""

EARLY_COLUMNS = (
    "cold_error",
    "hot_error",
    "cold_minus_hot",
    "cold_hot_correlation",
)
EARLY_TABLE = {
    (100.0, 400.0): (0.074, 0.084, 0.089, 0.61),
    (100.0, 800.0): (0.101, 0.232, 0.238, 0.29),
    (150.0, 400.0): (0.015, 0.016, 0.005, 0.94),
    (150.0, 800.0): (0.034, 0.037, 0.018, 0.87),
    (300.0, 400.0): (0.003, 0.003, 0.001, 1.00),
    (300.0, 800.0): (0.007, 0.006, 0.001, 1.00),
}
"""Values in docs/results/early-checks.md by (period, height). A difference given
there as "under 0.001" is entered as 0.001."""


@dataclass(frozen=True)
class Case:
    """One run. ``finer`` divides every step by that factor."""

    model: str
    period: float
    phase_deg: float
    finer: int = 1


def run(case: Case) -> tuple[NDArray, NDArray, dict[tuple[str, str], NDArray]]:
    """Return times, the spiral's own pull and the errors.

    The pull is in km/s/Myr by (time, height). The errors are against the total
    acceleration, by (estimator, population).
    """
    forcing = spiral_forcing(
        AMPLITUDE_KMS,
        case.period,
        POTENTIAL.scale_height,
        np.radians(case.phase_deg),
    )
    grid = replace(
        SELF_GRAVITY_GRID,
        dt=SELF_GRAVITY_GRID.dt / case.finer,
        dz=SELF_GRAVITY_GRID.dz / case.finer,
        n_v=(SELF_GRAVITY_GRID.n_v - 1) * case.finer + 1,
    )
    sigmas = {"cold": COLD_SIGMA_KMS, "hot": HOT_SIGMA_KMS}
    if case.model == "fixed":
        snapshots = {
            name: simulate(sigma, no_kick, POTENTIAL, HEIGHTS, grid, forcing)
            for name, sigma in sigmas.items()
        }
        times = snapshots["hot"].times
        pull = forcing_history(forcing, HEIGHTS, times)
        truth = POTENTIAL.acceleration(HEIGHTS) + pull
    else:
        table = Table(n_z=(Table().n_z - 1) * case.finer + 1)
        result = simulate_self_gravitating(
            DISC,
            no_kick,
            HEIGHTS,
            grid,
            table,
            N_PARTICLES * case.finer,
            forcing,
        )
        snapshots = {name: result.snapshots[sigma] for name, sigma in sigmas.items()}
        times = snapshots["hot"].times
        pull = forcing_history(forcing, HEIGHTS, times)
        truth = result.true_acceleration
    errors = {
        (estimator, name): acceleration_error(snapshots[name], truth, estimator)
        for estimator in ESTIMATORS
        for name in sigmas
    }
    return times, pull / KMS_TO_PC_PER_MYR, errors


def correlation(a: NDArray, b: NDArray) -> float:
    """Return the Pearson correlation over time."""
    return float(np.corrcoef(a, b)[0, 1])


def rows_for(case: Case, default: tuple, finer: tuple | None) -> Iterator[dict]:
    """Yield one row per estimator, height and time window."""
    times, pull, errors = default
    for estimator in ESTIMATORS:
        series = {f"{name}_error": errors[estimator, name] for name in ("cold", "hot")}
        series["cold_minus_hot"] = series["cold_error"] - series["hot_error"]
        # The smooth part leaves out the spiral, so its pull counts as error.
        for name in ("cold", "hot"):
            series[f"{name}_error_smooth"] = series[f"{name}_error"] + pull
        changes: dict[str, NDArray] | None = None
        if finer is not None:
            changes = {
                name: errors[estimator, name] - finer[2][estimator, name]
                for name in ("cold", "hot")
            }
            changes["difference"] = changes["cold"] - changes["hot"]
        for i, height in enumerate(HEIGHTS):
            for window in WINDOWS:
                inside = (times >= window[0]) & (times < window[1]) & (times > 0)
                row = {
                    "model": case.model,
                    "period_myr": case.period,
                    "phase_deg": case.phase_deg,
                    "estimator": estimator,
                    "height_pc": height,
                    "window_start_myr": window[0],
                    "window_stop_myr": window[1],
                }
                for name, values in series.items():
                    row[name] = round(float(windowed_rms(values, times, window)[i]), 5)
                row["cold_hot_correlation"] = round(
                    correlation(
                        series["cold_error"][inside, i], series["hot_error"][inside, i]
                    ),
                    4,
                )
                if changes is not None:
                    change = max(
                        windowed_rms(values, times, window)[i]
                        for values in changes.values()
                    )
                    row["largest_change_when_finer"] = f"{change:.2e}"
                    row["numerically_converged"] = bool(change < LIMIT_KMS)
                yield row


def compare_early(rows: list[dict]) -> list[dict]:
    """Set the chosen case beside each figure in the early table."""
    comparison = []
    for (period, height), published in EARLY_TABLE.items():
        wanted = {**EARLY_CASE, "period_myr": period, "height_pc": height}
        (row,) = [r for r in rows if all(r[k] == v for k, v in wanted.items())]
        for name, value in zip(EARLY_COLUMNS, published, strict=True):
            if name == "cold_hot_correlation":
                tolerance = CORRELATION_TOLERANCE
            else:
                tolerance = RMS_TOLERANCE_KMS
            comparison.append(
                {
                    "period_myr": period,
                    "height_pc": height,
                    "quantity": name,
                    "early": value,
                    "this_model": row[name],
                    "tolerance": tolerance,
                    "matches": bool(abs(row[name] - value) <= tolerance),
                }
            )
    return comparison


def write_csv(path: Path, rows: list[dict]) -> None:
    """Write rows that share the same columns."""
    with path.open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(f"Wrote {path}")


def main() -> None:
    """Run every case and write the results."""
    parser = argparse.ArgumentParser(description="Measure errors under forcing.")
    parser.add_argument("--output-dir", type=Path, default=Path("results"))
    parser.add_argument("--workers", type=int, default=available_cpus())
    parser.add_argument(
        "--check",
        action="store_true",
        help="repeat every case with settings twice as fine, which is slow",
    )
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)

    cases = [
        Case(model, period, phase)
        for model in MODELS
        for period in PERIODS
        for phase in PHASES_DEG
    ]
    with ProcessPoolExecutor(args.workers) as pool:
        finer = [pool.submit(run, replace(c, finer=2)) for c in cases if args.check]
        default = [pool.submit(run, case) for case in cases]
        rows = [
            row
            for i, case in enumerate(cases)
            for row in rows_for(
                case, default[i].result(), finer[i].result() if finer else None
            )
        ]

    write_csv(args.output_dir / "forcing.csv", rows)
    write_csv(args.output_dir / "forcing_early_table.csv", compare_early(rows))
    metadata = run_metadata(
        {
            "potential": {"type": type(POTENTIAL).__name__, **asdict(POTENTIAL)},
            "disc": asdict(DISC),
            "grid": asdict(SELF_GRAVITY_GRID),
            "table": asdict(Table()),
            "particles_per_population": N_PARTICLES,
            "heights_pc": HEIGHTS,
            "periods_myr": PERIODS,
            "phases_deg": PHASES_DEG,
            "strength": STRENGTH,
            "amplitude_kms_per_myr": AMPLITUDE_KMS,
            "forcing_scale_height_pc": POTENTIAL.scale_height,
            "estimators": list(ESTIMATORS),
            "time_windows_myr": WINDOWS,
            "limit_kms_per_myr": LIMIT_KMS,
            "early_case": EARLY_CASE,
            "early_rms_tolerance_kms_per_myr": RMS_TOLERANCE_KMS,
            "early_correlation_tolerance": CORRELATION_TOLERANCE,
            "checked_with_finer_settings": args.check,
        },
        seed=None,
    )
    record = args.output_dir / "forcing.json"
    record.write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {record}")


if __name__ == "__main__":
    main()
