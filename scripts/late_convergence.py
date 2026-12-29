"""Measure fixed-potential convergence and phase mixing from 0 to 1.5 Gyr.

Repeats the convergence protocol of docs/methods/convergence.md out to
1,500 Myr for the fixed potential only. The self-gravitating disc remains
blocked by issue #59. The limit of 0.002 km/s/Myr is unchanged.

Also measures orbital frequency spreads, phase-spiral turns and envelope decay
times for the cold and hot populations, at the coarsest settings that pass for
every estimator.

Usage: uv run python scripts/late_convergence.py [--output-dir results]
"""

import argparse
import csv
import gc
import json
import time
import tracemalloc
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
from dualgrav.mixing import decay_time, frequency_spread, mean_velocity, sliding_rms
from dualgrav.populations import COLD_SIGMA_KMS, HOT_SIGMA_KMS
from dualgrav.potentials import DiscHaloPotential
from dualgrav.provenance import run_metadata
from dualgrav.simulation import Grid, simulate
from dualgrav.units import KMS_TO_PC_PER_MYR

LIMIT_KMS = 0.002
"""Largest acceptable change in km/s/Myr. Never change this after a run."""

KICK_AMPLITUDE_KMS = 5.0
BREATHING_SCALE_HEIGHT = 500.0
KICKS = ("uniform", "breathing")
POPULATIONS = {"cold": COLD_SIGMA_KMS, "hot": HOT_SIGMA_KMS}
HEIGHTS = (400.0, 800.0)
WINDOWS = (
    *TIME_WINDOWS,
    (600.0, 900.0),
    (900.0, 1200.0),
    (1200.0, 1500.0),
)
LEVELS = {
    "dt": (0.125, 0.25, 0.5, 1, 2, 4),
    "dz": (0.25, 0.5, 1, 2, 4, 8),
    "velocity_step": (0.25, 0.5, 1, 2, 4, 8),
}
"""How many times finer than the default each setting is made."""

SETTINGS = ("dt", "dz", "velocity_step")
COMBINED = "all"
ESTIMATOR_GROUPS = {
    "all": tuple(ESTIMATORS),
    "jeans": ("jeans_central", "jeans_raw"),
}
SLIDING_HALF_WIDTH = 50.0
DECAY_FRACTIONS = (0.5, 0.25, 0.1)

Errors = dict[tuple[str, str], NDArray[np.float64]]
"""Errors in km/s/Myr by (estimator, quantity), with axes (time, height)."""

Flows = dict[str, NDArray[np.float64]]
"""Mean vertical velocities in km/s by population, with axes (time, height)."""


@dataclass(frozen=True)
class Resolution:
    """Refinement of each fixed-potential setting. 1 is the default."""

    dt: float = 1
    dz: float = 1
    velocity_step: float = 1

    def grid(self, default: Grid | None = None) -> Grid:
        """Return the grid settings out to 1,500 Myr."""
        base = default or Grid()
        return replace(
            base,
            dt=base.dt / self.dt,
            dz=base.dz / self.dz,
            n_v=round((base.n_v - 1) * self.velocity_step) + 1,
            t_max=WINDOWS[-1][1],
        )

    def scaled(self, factor: float) -> "Resolution":
        """Multiply every refinement factor by ``factor``."""
        return Resolution(
            dt=self.dt * factor,
            dz=self.dz * factor,
            velocity_step=self.velocity_step * factor,
        )


@dataclass(frozen=True)
class RunOutput:
    """Reduced output of one fixed-potential run (no raw density arrays kept)."""

    errors: Errors
    flows: Flows
    times: NDArray[np.float64]


def make_kick(name: str) -> Callable:
    """Return a kick by name."""
    if name == "uniform":
        return uniform_kick(KICK_AMPLITUDE_KMS)
    return breathing_kick(KICK_AMPLITUDE_KMS, BREATHING_SCALE_HEIGHT)


def resolution(setting: str, level: float) -> Resolution:
    """Refine one setting, or all of them together."""
    if setting == COMBINED:
        return Resolution(**dict.fromkeys(SETTINGS, level))
    return Resolution(**{setting: level})


def run_fixed(kick_name: str, level: Resolution) -> RunOutput:
    """Run cold and hot populations sequentially to limit peak memory."""
    potential = DiscHaloPotential()
    truth = potential.acceleration(HEIGHTS)
    grid = level.grid()
    kick = make_kick(kick_name)

    pop_errors: dict[tuple[str, str], NDArray[np.float64]] = {}
    flows: Flows = {}
    times: NDArray[np.float64] | None = None
    for name, sigma in POPULATIONS.items():
        snapshots = simulate(sigma, kick, potential, HEIGHTS, grid)
        times = snapshots.times
        flows[name] = mean_velocity(snapshots) / KMS_TO_PC_PER_MYR
        for estimator in ESTIMATORS:
            pop_errors[estimator, name] = acceleration_error(
                snapshots, truth, estimator
            )
        del snapshots
        gc.collect()

    if times is None:
        raise ValueError("no populations were run")
    errors: Errors = {}
    for estimator in ESTIMATORS:
        cold = pop_errors[estimator, "cold"]
        hot = pop_errors[estimator, "hot"]
        errors[estimator, "cold_error"] = cold
        errors[estimator, "hot_error"] = hot
        errors[estimator, "cold_minus_hot"] = cold - hot
    return RunOutput(errors, flows, times)


def run_all(workers: int) -> dict[tuple[str, Resolution], RunOutput]:
    """Run every single-setting case and the default-vs-2x-finer combined run."""
    cases = {
        (kick, resolution(setting, level))
        for kick in KICKS
        for setting in (*SETTINGS, COMBINED)
        for level in ((2,) if setting == COMBINED else (1, *LEVELS[setting]))
    }
    sorted_cases = sorted(
        cases,
        key=lambda item: (
            -item[1].velocity_step,
            -item[1].dt,
            -item[1].dz,
            item[0],
        ),
    )
    with ProcessPoolExecutor(workers) as pool:
        futures = {
            case: pool.submit(run_fixed, case[0], case[1]) for case in sorted_cases
        }
        return {case: future.result() for case, future in futures.items()}


def comparisons() -> Iterable[tuple[str, float, float, Resolution, Resolution]]:
    """Yield (setting, level, finest, tested_res, ref_res)."""
    for setting in SETTINGS:
        *others, finest = LEVELS[setting]
        for level in others:
            yield (
                setting,
                level,
                finest,
                resolution(setting, level),
                resolution(setting, finest),
            )
    yield COMBINED, 1, 2, resolution(COMBINED, 1), resolution(COMBINED, 2)


def change_rows_for_pair(
    setting: str,
    level: float,
    finest: float,
    tested_res: Resolution,
    ref_res: Resolution,
    runs: dict[tuple[str, Resolution], RunOutput],
) -> list[dict]:
    """Return comparison rows for one resolution pair across both kicks."""
    rows = []
    for kick in KICKS:
        tested = runs[kick, tested_res]
        reference = runs[kick, ref_res]
        times = tested.times
        for (estimator, quantity), values in tested.errors.items():
            best = reference.errors[estimator, quantity]
            for window in WINDOWS:
                columns = zip(
                    HEIGHTS,
                    windowed_rms(values, times, window),
                    windowed_rms(best, times, window),
                    windowed_rms(values - best, times, window),
                    strict=True,
                )
                for height, rms_error, rms_finest, change in columns:
                    rows.append(
                        {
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


def summary_rows_for_pair(
    rows: list[dict],
    setting: str,
    level: float,
    finest: float,
    group_name: str,
    estimators: tuple[str, ...],
) -> dict:
    """Return one summary row for a setting, level and estimator group."""
    matching = [
        row
        for row in rows
        if (row["setting"], row["refinement"]) == (setting, level)
        and row["estimator"] in estimators
    ]
    worst = max(matching, key=lambda row: float(row["change_kms_per_myr"]))
    largest = float(worst["change_kms_per_myr"])
    over = sum(float(r["change_kms_per_myr"]) >= LIMIT_KMS for r in matching)
    return {
        "setting": setting,
        "estimator_group": group_name,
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


def order_rows(runs: dict[tuple[str, Resolution], RunOutput]) -> list[dict]:
    """Return the observed order of leapfrog for each set of three time steps."""
    default = Grid()
    levels = LEVELS["dt"]
    rows = []
    for three in zip(levels, levels[1:], levels[2:], strict=False):
        for window_label, window in (
            ("0_to_1500", (0.0, 1500.0)),
            ("600_to_1500", (600.0, 1500.0)),
        ):
            orders: list[np.ndarray] = []
            for kick in KICKS:
                results = [runs[kick, Resolution(dt=level)] for level in three]
                times = results[0].times
                selected = (times >= window[0]) & (times < window[1]) & (times > 0)
                orders.extend(
                    observed_order(*(r.errors[key][selected] for r in results))
                    for key in results[0].errors
                )
            low, middle, high = np.quantile(orders, (0, 0.5, 1))
            rows.append(
                {
                    "window": window_label,
                    "coarsest_dt_myr": default.dt / three[0],
                    "finest_dt_myr": default.dt / three[-1],
                    "order_min": f"{low:.3f}",
                    "order_median": f"{middle:.3f}",
                    "order_max": f"{high:.3f}",
                }
            )
    return rows


def proposed_resolution(summary: list[dict], group_name: str) -> Resolution | None:
    """Return the coarsest setting combination passing the limit, if all pass."""
    chosen: dict[str, float] = {}
    for setting in SETTINGS:
        passing = [
            float(row["refinement"])
            for row in summary
            if row["setting"] == setting
            and row["estimator_group"] == group_name
            and row["passes"]
        ]
        if not passing:
            return None
        chosen[setting] = min(passing)
    return Resolution(**chosen)


def benchmark_resolution(res: Resolution) -> dict:
    """Measure single-process time and peak memory for 1 kick, 2 populations."""
    grid = res.grid()
    n_outputs = round(grid.t_max / grid.t_output) + 1
    snapshot_bytes = n_outputs * len(HEIGHTS) * 3 * grid.n_v * 8
    tracemalloc.start()
    start = time.perf_counter()
    run_fixed("breathing", res)
    elapsed = time.perf_counter() - start
    _, peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    return {
        "resolution": asdict(res),
        "grid": asdict(grid),
        "wall_seconds": round(elapsed, 2),
        "peak_traced_mb": round(peak / 1e6, 1),
        "one_snapshot_array_mb": round(snapshot_bytes / 1e6, 1),
    }


def error_rows(runs: dict[tuple[str, Resolution], RunOutput], res: Resolution) -> list:
    """Return windowed RMS errors up to 1,500 Myr for one converged resolution."""
    rows = []
    for kick in KICKS:
        run = runs[kick, res]
        for (estimator, quantity), values in run.errors.items():
            for window in WINDOWS:
                rms_values = windowed_rms(values, run.times, window)
                for height, value in zip(HEIGHTS, rms_values, strict=True):
                    rows.append(
                        {
                            "kick": kick,
                            "estimator": estimator,
                            "quantity": quantity,
                            "height_pc": height,
                            "window_start_myr": window[0],
                            "window_stop_myr": window[1],
                            "rms_kms_per_myr": f"{value:.6f}",
                        }
                    )
    return rows


def mixing_rows(runs: dict[tuple[str, Resolution], RunOutput], res: Resolution) -> list:
    """Return frequency spreads, spiral turns and envelope decay times."""
    potential = DiscHaloPotential()
    global_spreads = {
        name: frequency_spread(sigma, potential, height=None)
        for name, sigma in POPULATIONS.items()
    }
    local_spreads = {
        (name, height): frequency_spread(sigma, potential, height=height)
        for name, sigma in POPULATIONS.items()
        for height in HEIGHTS
    }
    rows = []
    for kick in KICKS:
        run = runs[kick, res]
        times = run.times
        for name, sigma in POPULATIONS.items():
            g_mean, g_std = global_spreads[name]
            observables = {
                "mean_velocity_kms": run.flows[name],
                "jeans_central_error": run.errors["jeans_central", f"{name}_error"],
                "least_squares_error": run.errors["least_squares", f"{name}_error"],
            }
            for i, height in enumerate(HEIGHTS):
                l_mean, l_std = local_spreads[name, height]
                for obs_name, values in observables.items():
                    env = sliding_rms(values[:, i], times, SLIDING_HALF_WIDTH)
                    valid = times > 0
                    peak = float(np.nanmax(env[valid]))
                    t50, t25, t10 = (
                        float(decay_time(env, times, frac)) for frac in DECAY_FRACTIONS
                    )
                    delay = 2.0 * t50 - t25 if np.isfinite(t50 + t25) else float("nan")
                    rows.append(
                        {
                            "kick": kick,
                            "population": name,
                            "sigma_kms": sigma,
                            "height_pc": height,
                            "observable": obs_name,
                            "mean_omega_rad_per_myr": f"{l_mean:.6f}",
                            "std_omega_rad_per_myr": f"{l_std:.6f}",
                            "mixing_time_myr": f"{1.0 / l_std:.2f}",
                            "global_mean_omega_rad_per_myr": f"{g_mean:.6f}",
                            "global_std_omega_rad_per_myr": f"{g_std:.6f}",
                            "global_mixing_time_myr": f"{1.0 / g_std:.2f}",
                            "turns_at_600_myr": f"{l_std * 600.0 / (2.0 * np.pi):.3f}",
                            "turns_at_1500_myr": (
                                f"{l_std * 1500.0 / (2.0 * np.pi):.3f}"
                            ),
                            "peak_envelope": f"{peak:.6f}",
                            "t_50_myr": f"{t50:.2f}" if np.isfinite(t50) else "",
                            "t_25_myr": f"{t25:.2f}" if np.isfinite(t25) else "",
                            "t_10_myr": f"{t10:.2f}" if np.isfinite(t10) else "",
                            "delay_2t50_minus_t25_myr": (
                                f"{delay:.2f}" if np.isfinite(delay) else ""
                            ),
                        }
                    )
    return rows


def write_csv(path: Path, rows: list[dict]) -> None:
    """Write rows that share the same columns."""
    with path.open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(f"Wrote {path}")


def main() -> None:
    """Run the late-time fixed-potential sweep and write all outputs."""
    parser = argparse.ArgumentParser(
        description="Measure fixed-potential convergence and mixing to 1.5 Gyr."
    )
    parser.add_argument("--output-dir", type=Path, default=Path("results"))
    parser.add_argument("--workers", type=int, default=min(available_cpus(), 2))
    args = parser.parse_args()
    output_dir = args.output_dir
    output_dir.mkdir(parents=True, exist_ok=True)

    runs = run_all(args.workers)
    rows: list[dict] = []
    summary: list[dict] = []
    for setting, level, finest, tested_res, ref_res in comparisons():
        rows.extend(
            change_rows_for_pair(setting, level, finest, tested_res, ref_res, runs)
        )
        for group_name, estimators in ESTIMATOR_GROUPS.items():
            summary.append(
                summary_rows_for_pair(
                    rows, setting, level, finest, group_name, estimators
                )
            )

    proposed: dict[str, Resolution | None] = {}
    for group_name in ESTIMATOR_GROUPS:
        candidate = proposed_resolution(summary, group_name)
        proposed[group_name] = candidate
        if candidate is None or candidate == Resolution():
            continue
        finer = candidate.scaled(2.0)
        for kick in KICKS:
            if (kick, candidate) not in runs:
                runs[kick, candidate] = run_fixed(kick, candidate)
            if (kick, finer) not in runs:
                runs[kick, finer] = run_fixed(kick, finer)
        setting_name = f"proposed_{group_name}"
        pair_rows = change_rows_for_pair(setting_name, 1, 2, candidate, finer, runs)
        rows.extend(pair_rows)
        for inner_group, estimators in ESTIMATOR_GROUPS.items():
            summary.append(
                summary_rows_for_pair(
                    pair_rows, setting_name, 1, 2, inner_group, estimators
                )
            )

    orders = order_rows(runs)

    # Benchmark default and any distinct proposed resolutions sequentially.
    benchmarks: dict[str, dict] = {}
    seen_res: dict[Resolution, str] = {}
    for label, res in (
        ("default", Resolution()),
        ("proposed_all", proposed["all"]),
        ("proposed_jeans", proposed["jeans"]),
    ):
        if res is None:
            continue
        if res in seen_res:
            benchmarks[label] = {**benchmarks[seen_res[res]], "same_as": seen_res[res]}
        else:
            print(f"Benchmarking {label}: {res}")
            benchmarks[label] = benchmark_resolution(res)
            seen_res[res] = label

    reference_res = proposed["all"] or resolution(COMBINED, 2)
    err_rows = error_rows(runs, reference_res)
    mix_rows = mixing_rows(runs, reference_res)

    write_csv(output_dir / "late_convergence.csv", rows)
    write_csv(output_dir / "late_convergence_summary.csv", summary)
    write_csv(output_dir / "late_convergence_order.csv", orders)
    write_csv(output_dir / "late_errors.csv", err_rows)
    write_csv(output_dir / "late_mixing.csv", mix_rows)

    metadata = run_metadata(
        {
            "limit_kms_per_myr": LIMIT_KMS,
            "potential": asdict(DiscHaloPotential()),
            "default_grid": asdict(Resolution().grid()),
            "refinement_levels": LEVELS,
            "heights_pc": HEIGHTS,
            "sigma_kms": POPULATIONS,
            "kicks": KICKS,
            "kick_amplitude_kms": KICK_AMPLITUDE_KMS,
            "breathing_scale_height_pc": BREATHING_SCALE_HEIGHT,
            "estimators": list(ESTIMATORS),
            "estimator_groups": ESTIMATOR_GROUPS,
            "time_windows_myr": WINDOWS,
            "sliding_half_width_myr": SLIDING_HALF_WIDTH,
            "decay_fractions": DECAY_FRACTIONS,
            "proposed_resolutions": {
                k: asdict(v) if v is not None else None for k, v in proposed.items()
            },
            "reference_resolution_for_errors_and_mixing": asdict(reference_res),
            "benchmarks": benchmarks,
        },
        seed=None,
    )
    record = output_dir / "late_convergence.json"
    record.write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {record}")


if __name__ == "__main__":
    main()
