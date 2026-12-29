"""Measure how both 1D models change with numerical resolution.

Each setting is made coarser and finer with the others at their defaults. One
more run makes them all finer together. The limit and the rules are in
docs/methods/convergence.md. The limit was fixed before the first run.

Usage: uv run python scripts/convergence_table.py [--output-dir results]
"""

import argparse
import csv
import json
from collections.abc import Callable, Iterable
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict, dataclass, replace
from pathlib import Path

import numpy as np
from numpy.typing import NDArray

from dualgrav.compute import available_cpus
from dualgrav.disturbances import breathing_kick, uniform_kick
from dualgrav.estimators import ESTIMATORS, acceleration_error
from dualgrav.metrics import TIME_WINDOWS, observed_order, windowed_rms
from dualgrav.populations import COLD_SIGMA_KMS, HOT_SIGMA_KMS
from dualgrav.potentials import DiscHaloPotential
from dualgrav.provenance import run_metadata
from dualgrav.selfgravity import (
    SELF_GRAVITY_GRID,
    GravityHistory,
    SelfGravitatingDisc,
    Table,
    evolve,
    follow_populations,
)
from dualgrav.simulation import Grid, simulate

LIMIT_KMS = 0.002
"""Largest acceptable change in km/s/Myr. Never change this after a run."""

KICK_AMPLITUDE_KMS = 5.0
BREATHING_SCALE_HEIGHT = 500.0
KICKS = ("uniform", "breathing")
N_PARTICLES = 400_000
POPULATIONS = {"cold": COLD_SIGMA_KMS, "hot": HOT_SIGMA_KMS}
HEIGHTS = {
    "fixed": (400.0, 800.0),
    "self_gravity": (-800.0, -400.0, 400.0, 800.0),
}
LEVELS = {
    "dt": (0.125, 0.25, 0.5, 1, 2, 4),
    "dz": (0.25, 0.5, 1, 2, 4),
    "velocity_step": (0.25, 0.5, 1, 2, 4),
    "table_spacing": (0.25, 0.5, 1, 2, 4),
    "table_reach": (0.5, 1, 2),
    "particles": (0.25, 0.5, 1, 2, 4),
}
"""How many times finer than the default each setting is made. For the reach and
the number of particles, it is how many times larger."""

SETTINGS = {
    "fixed": ("dt", "dz", "velocity_step"),
    "self_gravity": tuple(LEVELS),
}
COMBINED = "all_but_reach"

Errors = dict[tuple[str, str], NDArray[np.float64]]
"""Errors in km/s/Myr by (estimator, quantity), with axes (time, height)."""


@dataclass(frozen=True)
class Resolution:
    """Refinement of every setting. 1 is the default."""

    dt: float = 1
    dz: float = 1
    velocity_step: float = 1
    table_spacing: float = 1
    table_reach: float = 1
    particles: float = 1

    def grid(self, default: Grid) -> Grid:
        """Return the grid settings."""
        return replace(
            default,
            dt=default.dt / self.dt,
            dz=default.dz / self.dz,
            n_v=round((default.n_v - 1) * self.velocity_step) + 1,
            t_max=TIME_WINDOWS[-1][1],
        )

    def table(self) -> Table:
        """Return the height table. A longer reach keeps the same spacing."""
        default = Table()
        intervals = (default.n_z - 1) * self.table_spacing * self.table_reach
        return Table(default.z_max * self.table_reach, round(intervals) + 1)

    def n_particles(self) -> int:
        """Return the number of particles per population."""
        return round(N_PARTICLES * self.particles)

    def history_key(self) -> "Resolution":
        """Return the settings that affect the disc's gravity."""
        return replace(self, dz=1, velocity_step=1)


def make_kick(name: str) -> Callable:
    """Return a kick by name."""
    if name == "uniform":
        return uniform_kick(KICK_AMPLITUDE_KMS)
    return breathing_kick(KICK_AMPLITUDE_KMS, BREATHING_SCALE_HEIGHT)


def resolution(model: str, setting: str, level: float) -> Resolution:
    """Refine one setting, or all of them."""
    if setting == COMBINED:
        names = [name for name in SETTINGS[model] if name != "table_reach"]
        return Resolution(**dict.fromkeys(names, level))
    return Resolution(**{setting: level})


def summarise(snapshots: dict, truth: NDArray[np.float64]) -> Errors:
    """Return the cold and hot errors and their difference."""
    errors: Errors = {}
    for estimator in ESTIMATORS:
        cold, hot = (
            acceleration_error(snapshots[name], truth, estimator)
            for name in POPULATIONS
        )
        errors[estimator, "cold_error"] = cold
        errors[estimator, "hot_error"] = hot
        errors[estimator, "cold_minus_hot"] = cold - hot
    return errors


def run_fixed(kick_name: str, level: Resolution) -> Errors:
    """Run the fixed potential."""
    potential, heights = DiscHaloPotential(), HEIGHTS["fixed"]
    snapshots = {
        name: simulate(
            sigma, make_kick(kick_name), potential, heights, level.grid(Grid())
        )
        for name, sigma in POPULATIONS.items()
    }
    return summarise(snapshots, potential.acceleration(heights))


def run_history(kick_name: str, level: Resolution) -> GravityHistory:
    """Move the self-gravitating disc forwards."""
    grid = level.grid(SELF_GRAVITY_GRID)
    n_steps = round(grid.t_max / grid.dt)
    return evolve(
        SelfGravitatingDisc(),
        make_kick(kick_name),
        grid.dt,
        n_steps,
        level.table(),
        level.n_particles(),
    )


def run_self_gravity(
    kick_name: str, level: Resolution, history: GravityHistory
) -> Errors:
    """Trace the self-gravitating populations back through a stored history."""
    run = follow_populations(
        SelfGravitatingDisc(),
        make_kick(kick_name),
        history,
        HEIGHTS["self_gravity"],
        level.grid(SELF_GRAVITY_GRID),
    )
    snapshots = {name: run.snapshots[sigma] for name, sigma in POPULATIONS.items()}
    return summarise(snapshots, run.true_acceleration)


def run_all(workers: int) -> dict[tuple[str, str, Resolution], Errors]:
    """Run every distinct case, by (model, kick, resolution)."""
    cases = {
        (model, kick, resolution(model, setting, level))
        for model, settings in SETTINGS.items()
        for kick in KICKS
        for setting in (*settings, COMBINED)
        for level in ((2,) if setting == COMBINED else (1, *LEVELS[setting]))
    }
    with ProcessPoolExecutor(workers) as pool:
        # Settings that only affect the second stage share one history.
        histories = {
            key: pool.submit(run_history, *key)
            for key in {(k, r.history_key()) for m, k, r in cases if m != "fixed"}
        }
        runs = {}
        for model, kick, level in cases:
            if model == "fixed":
                future = pool.submit(run_fixed, kick, level)
            else:
                history = histories[kick, level.history_key()].result()
                future = pool.submit(run_self_gravity, kick, level, history)
            runs[model, kick, level] = future
        return {case: future.result() for case, future in runs.items()}


def comparisons() -> Iterable[tuple[str, str, float, float]]:
    """Yield (model, setting, level, level to compare it with)."""
    for model, settings in SETTINGS.items():
        for setting in settings:
            *others, finest = LEVELS[setting]
            for level in others:
                yield model, setting, level, finest
        yield model, COMBINED, 1, 2


def write_csv(path: Path, rows: list[dict]) -> None:
    """Write rows that share the same columns."""
    with path.open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(f"Wrote {path}")


def change_rows(runs: dict) -> list[dict]:
    """Return one row per comparison, kick, estimator, quantity, height and window."""
    rows = []
    for model, setting, level, finest in comparisons():
        for kick in KICKS:
            tested = runs[model, kick, resolution(model, setting, level)]
            reference = runs[model, kick, resolution(model, setting, finest)]
            for (estimator, quantity), values in tested.items():
                step = TIME_WINDOWS[-1][1] / (len(values) - 1)
                times = np.arange(len(values), dtype=float) * step
                best = reference[estimator, quantity]
                for window in TIME_WINDOWS:
                    columns = zip(
                        HEIGHTS[model],
                        windowed_rms(values, times, window),
                        windowed_rms(best, times, window),
                        windowed_rms(values - best, times, window),
                        strict=True,
                    )
                    for height, rms_error, rms_finest, change in columns:
                        rows.append(
                            {
                                "model": model,
                                "setting": setting,
                                "refinement": level,
                                "compared_with": finest,
                                "kick": kick,
                                "estimator": estimator,
                                "quantity": quantity,
                                "height_pc": height,
                                "window_start_myr": window[0],
                                "window_stop_myr": window[1],
                                "rms_kms_per_myr": f"{rms_error:.6f}",
                                "rms_compared_kms_per_myr": f"{rms_finest:.6f}",
                                "change_kms_per_myr": f"{change:.3e}",
                            }
                        )
    return rows


def summary_rows(rows: list[dict]) -> list[dict]:
    """Return the largest change for each setting and level, and where it is."""
    summary = []
    for model, setting, level, finest in comparisons():
        matching = [
            row
            for row in rows
            if (row["model"], row["setting"], row["refinement"])
            == (model, setting, level)
        ]
        worst = max(matching, key=lambda row: float(row["change_kms_per_myr"]))
        largest = float(worst["change_kms_per_myr"])
        over = sum(float(r["change_kms_per_myr"]) >= LIMIT_KMS for r in matching)
        summary.append(
            {
                "model": model,
                "setting": setting,
                "refinement": level,
                "compared_with": finest,
                "largest_change_kms_per_myr": f"{largest:.3e}",
                "passes": largest < LIMIT_KMS,
                "cases_over_limit": over,
                "cases": len(matching),
                **{
                    f"worst_{name}": worst[name]
                    for name in (
                        "kick",
                        "estimator",
                        "quantity",
                        "height_pc",
                        "window_start_myr",
                    )
                },
            }
        )
    return summary


def order_rows(runs: dict) -> list[dict]:
    """Return the observed order of leapfrog for each set of three time steps."""
    levels = LEVELS["dt"]
    rows = []
    for model, default in (("fixed", Grid()), ("self_gravity", SELF_GRAVITY_GRID)):
        for three in zip(levels, levels[1:], levels[2:], strict=False):
            orders: list[np.ndarray] = []
            for kick in KICKS:
                results = [runs[model, kick, Resolution(dt=level)] for level in three]
                # The start is left out, because no steps have been taken.
                orders.extend(
                    observed_order(*(r[key][1:] for r in results)) for key in results[0]
                )
            low, middle, high = np.quantile(orders, (0, 0.5, 1))
            rows.append(
                {
                    "model": model,
                    "coarsest_dt_myr": default.dt / three[0],
                    "finest_dt_myr": default.dt / three[-1],
                    "order_min": f"{low:.3f}",
                    "order_median": f"{middle:.3f}",
                    "order_max": f"{high:.3f}",
                }
            )
    return rows


def main() -> None:
    """Run every case and write the results."""
    parser = argparse.ArgumentParser(description="Measure numerical convergence.")
    parser.add_argument("--output-dir", type=Path, default=Path("results"))
    parser.add_argument("--workers", type=int, default=available_cpus())
    arguments = parser.parse_args()
    output_dir = arguments.output_dir
    output_dir.mkdir(parents=True, exist_ok=True)

    metadata = run_metadata(
        {
            "limit_kms_per_myr": LIMIT_KMS,
            "fixed": {
                "potential": asdict(DiscHaloPotential()),
                "default_grid": asdict(Resolution().grid(Grid())),
            },
            "self_gravity": {
                "disc": asdict(SelfGravitatingDisc()),
                "default_grid": asdict(Resolution().grid(SELF_GRAVITY_GRID)),
                "default_table": asdict(Table()),
                "default_particles_per_population": N_PARTICLES,
            },
            "refinement_levels": LEVELS,
            "heights_pc": HEIGHTS,
            "sigma_kms": POPULATIONS,
            "kicks": KICKS,
            "kick_amplitude_kms": KICK_AMPLITUDE_KMS,
            "breathing_scale_height_pc": BREATHING_SCALE_HEIGHT,
            "estimators": list(ESTIMATORS),
            "time_windows_myr": TIME_WINDOWS,
        },
        seed=None,
    )
    runs = run_all(arguments.workers)
    rows = change_rows(runs)
    summary, orders = summary_rows(rows), order_rows(runs)
    write_csv(output_dir / "convergence.csv", rows)
    write_csv(output_dir / "convergence_summary.csv", summary)
    write_csv(output_dir / "convergence_order.csv", orders)
    record = output_dir / "convergence.json"
    record.write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {record}")


if __name__ == "__main__":
    main()
