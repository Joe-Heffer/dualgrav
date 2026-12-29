"""Check self-gravitating disc convergence between 300 and 600 Myr (issue #59).

Follows the protocol and unchanged 0.002 km/s/Myr limit in
docs/methods/convergence.md. Covers four checks, runnable together or by stage:

1. ``proposed``: proposed 300 to 600 Myr settings (n_v = 2,401) against a run
   twice as fine on every setting together, for uniform, breathing and mixed
   kicks, plus the default settings on the mixed kick.
2. ``particles``: particle convergence from 400,000 to 1,600,000 particles per
   population with a height table twice as fine (2.5 pc spacing) and the
   proposed velocity step (n_v = 2,401).
3. ``order``: leapfrog observed order for dt trios (1.0, 0.5, 0.25) and
   (0.5, 0.25, 0.125) Myr on the breathing kick to 300 Myr across baseline,
   more particles, finer height table, and both finer.
4. ``timing``: single-process wall time and peak traced memory for one kick
   (0 to 600 Myr) at the default and proposed settings.

Usage: uv run python scripts/self_gravity_convergence.py [--stage STAGE]
"""

import argparse
import csv
import gc
import json
import time
import tracemalloc
from collections import defaultdict
from collections.abc import Callable
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import asdict, dataclass, replace
from pathlib import Path

import numpy as np
from numpy.typing import NDArray

from dualgrav.compute import available_cpus
from dualgrav.disturbances import breathing_kick, mixed_kick, uniform_kick
from dualgrav.estimators import ESTIMATORS, acceleration_error
from dualgrav.metrics import TIME_WINDOWS, observed_order, rms, windowed_rms
from dualgrav.populations import COLD_SIGMA_KMS, HOT_SIGMA_KMS
from dualgrav.provenance import run_metadata
from dualgrav.selfgravity import (
    SELF_GRAVITY_GRID,
    SelfGravitatingDisc,
    Table,
    evolve,
    follow_populations,
)
from dualgrav.simulation import Grid

LIMIT_KMS = 0.002
"""Largest acceptable change in km/s/Myr. Never change this after a run."""

KICK_AMPLITUDE_KMS = 5.0
BREATHING_SCALE_HEIGHT = 500.0
KICKS = ("uniform", "breathing", "mixed")
HEIGHTS = (-800.0, -400.0, 400.0, 800.0)
POPULATIONS = {"cold": COLD_SIGMA_KMS, "hot": HOT_SIGMA_KMS}
T_MAX = TIME_WINDOWS[-1][1]
DEFAULT_N_PARTICLES = 400_000
DEFAULT_TABLE = Table()
DEFAULT_GRID = replace(SELF_GRAVITY_GRID, t_max=T_MAX)
PROPOSED_GRID = replace(SELF_GRAVITY_GRID, n_v=2401, t_max=T_MAX)
FINE_TABLE = Table(DEFAULT_TABLE.z_max, 2 * DEFAULT_TABLE.n_z - 1)

PARTICLE_COUNTS = (400_000, 800_000, 1_600_000)
ORDER_KICK = "breathing"
ORDER_T_MAX = 300.0
ORDER_DTS = (1.0, 0.5, 0.25, 0.125)
ORDER_CONFIGS = {
    "baseline": (DEFAULT_TABLE.n_z, DEFAULT_N_PARTICLES),
    "more_particles": (DEFAULT_TABLE.n_z, 1_600_000),
    "finer_table": (FINE_TABLE.n_z, DEFAULT_N_PARTICLES),
    "both_finer": (FINE_TABLE.n_z, 1_600_000),
}
STAGES = ("proposed", "particles", "order", "timing")

Errors = dict[tuple[str, str], NDArray[np.float64]]
"""Errors in km/s/Myr by (estimator, quantity), with axes (time, height)."""


@dataclass(frozen=True)
class HistoryKey:
    """Parameters that determine a forward self-gravity evolution."""

    kick: str
    dt: float
    n_z: int
    n_particles: int
    t_max: float = T_MAX


@dataclass(frozen=True)
class FollowSpec:
    """Parameters for tracing populations back through a stored history."""

    dz: float
    n_v: int


@dataclass(frozen=True)
class RunKey:
    """Unique identifier for one complete self-gravity error table."""

    kick: str
    dt: float
    dz: float
    n_v: int
    n_z: int
    n_particles: int
    t_max: float = T_MAX

    @property
    def history_key(self) -> HistoryKey:
        """Return the history key needed by this run."""
        return HistoryKey(self.kick, self.dt, self.n_z, self.n_particles, self.t_max)

    @property
    def follow_spec(self) -> FollowSpec:
        """Return the backwards-tracing parameters."""
        return FollowSpec(self.dz, self.n_v)


def make_kick(name: str) -> Callable:
    """Return a kick by name."""
    if name == "uniform":
        return uniform_kick(KICK_AMPLITUDE_KMS)
    if name == "breathing":
        return breathing_kick(KICK_AMPLITUDE_KMS, BREATHING_SCALE_HEIGHT)
    if name == "mixed":
        return mixed_kick(KICK_AMPLITUDE_KMS, BREATHING_SCALE_HEIGHT)
    raise ValueError(f"unknown kick: {name}")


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


def make_grid(dt: float, dz: float, n_v: int, t_max: float = T_MAX) -> Grid:
    """Return a self-gravity grid."""
    return replace(SELF_GRAVITY_GRID, dt=dt, dz=dz, n_v=n_v, t_max=t_max)


def run_history_group(
    history_key: HistoryKey, follow_specs: tuple[FollowSpec, ...]
) -> tuple[HistoryKey, dict[FollowSpec, Errors]]:
    """Evolve one disc history and reduce every requested tracing spec on it."""
    disc = SelfGravitatingDisc()
    kick = make_kick(history_key.kick)
    table = Table(DEFAULT_TABLE.z_max, history_key.n_z)
    n_steps = round(history_key.t_max / history_key.dt)
    history = evolve(
        disc, kick, history_key.dt, n_steps, table, history_key.n_particles
    )
    results: dict[FollowSpec, Errors] = {}
    for spec in follow_specs:
        grid = make_grid(history_key.dt, spec.dz, spec.n_v, history_key.t_max)
        run = follow_populations(disc, kick, history, HEIGHTS, grid)
        snapshots = {name: run.snapshots[sigma] for name, sigma in POPULATIONS.items()}
        results[spec] = summarise(snapshots, run.true_acceleration)
    return history_key, results


def finer_grid(grid: Grid) -> Grid:
    """Halve dt, dz and the velocity step."""
    return replace(grid, dt=grid.dt / 2, dz=grid.dz / 2, n_v=2 * grid.n_v - 1)


def proposed_keys() -> set[RunKey]:
    """Return RunKeys for the proposed vs 2x finer and default-mixed checks."""
    keys: set[RunKey] = set()
    proposed_2x = finer_grid(PROPOSED_GRID)
    default_2x = finer_grid(DEFAULT_GRID)

    for kick in KICKS:
        keys.add(
            RunKey(
                kick,
                PROPOSED_GRID.dt,
                PROPOSED_GRID.dz,
                PROPOSED_GRID.n_v,
                DEFAULT_TABLE.n_z,
                DEFAULT_N_PARTICLES,
            )
        )
        keys.add(
            RunKey(
                kick,
                proposed_2x.dt,
                proposed_2x.dz,
                proposed_2x.n_v,
                FINE_TABLE.n_z,
                2 * DEFAULT_N_PARTICLES,
            )
        )

    keys.add(
        RunKey(
            "mixed",
            DEFAULT_GRID.dt,
            DEFAULT_GRID.dz,
            DEFAULT_GRID.n_v,
            DEFAULT_TABLE.n_z,
            DEFAULT_N_PARTICLES,
        )
    )
    keys.add(
        RunKey(
            "mixed",
            default_2x.dt,
            default_2x.dz,
            default_2x.n_v,
            FINE_TABLE.n_z,
            2 * DEFAULT_N_PARTICLES,
        )
    )
    return keys


def particle_keys() -> set[RunKey]:
    """Return RunKeys for particle convergence at the 2.5 pc height table."""
    return {
        RunKey(
            kick,
            PROPOSED_GRID.dt,
            PROPOSED_GRID.dz,
            PROPOSED_GRID.n_v,
            FINE_TABLE.n_z,
            n_particles,
        )
        for kick in KICKS
        for n_particles in PARTICLE_COUNTS
    }


def order_keys() -> set[RunKey]:
    """Return RunKeys for the breathing-kick leapfrog order diagnostic."""
    return {
        RunKey(
            ORDER_KICK,
            dt,
            PROPOSED_GRID.dz,
            PROPOSED_GRID.n_v,
            n_z,
            n_particles,
            ORDER_T_MAX,
        )
        for n_z, n_particles in ORDER_CONFIGS.values()
        for dt in ORDER_DTS
    }


def execute_runs(keys: set[RunKey], workers: int) -> dict[RunKey, Errors]:
    """Group runs by forward history and execute them across a worker pool."""
    grouped: dict[HistoryKey, set[FollowSpec]] = defaultdict(set)
    for key in keys:
        grouped[key.history_key].add(key.follow_spec)

    # Start the heaviest particle runs first so they do not straggle at the end.
    ordered = sorted(
        grouped.items(),
        key=lambda item: (
            item[0].n_particles * item[0].t_max / item[0].dt,
            item[0].n_z,
        ),
        reverse=True,
    )
    print(f"Running {len(ordered)} forward histories ({len(keys)} total runs)...")
    started = time.perf_counter()
    results: dict[RunKey, Errors] = {}
    with ProcessPoolExecutor(max_workers=workers) as pool:
        futures = [
            pool.submit(
                run_history_group,
                h_key,
                tuple(sorted(specs, key=lambda s: (s.n_v, s.dz))),
            )
            for h_key, specs in ordered
        ]
        for index, future in enumerate(as_completed(futures), start=1):
            h_key, group_results = future.result()
            for spec, errors in group_results.items():
                results[
                    RunKey(
                        h_key.kick,
                        h_key.dt,
                        spec.dz,
                        spec.n_v,
                        h_key.n_z,
                        h_key.n_particles,
                        h_key.t_max,
                    )
                ] = errors
            elapsed = time.perf_counter() - started
            print(
                f"  [{index}/{len(futures)}] {h_key.kick} dt={h_key.dt} "
                f"t_max={h_key.t_max:g} n_z={h_key.n_z} n={h_key.n_particles} "
                f"({elapsed:.1f}s elapsed)"
            )
    return results


def compare_pair(
    name: str,
    pairs: list[tuple[str, RunKey, RunKey]],
    runs: dict[RunKey, Errors],
) -> list[dict]:
    """Summarise RMS changes between pairs of runs over 0-300 and 300-600 Myr."""
    detail: list[dict] = []
    for kick, tested_key, ref_key in pairs:
        tested, ref = runs[tested_key], runs[ref_key]
        for (estimator, quantity), values in tested.items():
            step = T_MAX / (len(values) - 1)
            times = np.arange(len(values), dtype=float) * step
            best = ref[estimator, quantity]
            for window in TIME_WINDOWS:
                changes = windowed_rms(values - best, times, window)
                for height, change in zip(HEIGHTS, changes, strict=True):
                    detail.append(
                        {
                            "kick": kick,
                            "estimator": estimator,
                            "quantity": quantity,
                            "height_pc": height,
                            "window_start_myr": window[0],
                            "window_stop_myr": window[1],
                            "change_kms_per_myr": float(change),
                        }
                    )

    rows = []
    for label, windows in (
        ("0_to_300_myr", ((0.0, 100.0), (100.0, 300.0))),
        ("300_to_600_myr", ((300.0, 600.0),)),
        ("0_to_600_myr", TIME_WINDOWS),
    ):
        allowed = {(w[0], w[1]) for w in windows}
        matching = [
            r
            for r in detail
            if (r["window_start_myr"], r["window_stop_myr"]) in allowed
        ]
        worst = max(matching, key=lambda r: r["change_kms_per_myr"])
        largest = worst["change_kms_per_myr"]
        over = sum(r["change_kms_per_myr"] >= LIMIT_KMS for r in matching)
        rows.append(
            {
                "comparison": name,
                "window_group": label,
                "largest_change_kms_per_myr": f"{largest:.6f}",
                "passes": largest < LIMIT_KMS,
                "cases_over_limit": over,
                "cases": len(matching),
                "worst_kick": worst["kick"],
                "worst_estimator": worst["estimator"],
                "worst_quantity": worst["quantity"],
                "worst_height_pc": worst["height_pc"],
                "worst_window_start_myr": worst["window_start_myr"],
                "worst_window_stop_myr": worst["window_stop_myr"],
            }
        )
    return rows


def proposed_rows(runs: dict[RunKey, Errors]) -> list[dict]:
    """Build summary rows for proposed and default-mixed comparisons."""
    proposed_2x = finer_grid(PROPOSED_GRID)
    default_2x = finer_grid(DEFAULT_GRID)

    def p_key(kick: str) -> RunKey:
        return RunKey(
            kick,
            PROPOSED_GRID.dt,
            PROPOSED_GRID.dz,
            PROPOSED_GRID.n_v,
            DEFAULT_TABLE.n_z,
            DEFAULT_N_PARTICLES,
        )

    def p2_key(kick: str) -> RunKey:
        return RunKey(
            kick,
            proposed_2x.dt,
            proposed_2x.dz,
            proposed_2x.n_v,
            FINE_TABLE.n_z,
            2 * DEFAULT_N_PARTICLES,
        )

    d_mixed = RunKey(
        "mixed",
        DEFAULT_GRID.dt,
        DEFAULT_GRID.dz,
        DEFAULT_GRID.n_v,
        DEFAULT_TABLE.n_z,
        DEFAULT_N_PARTICLES,
    )
    d2_mixed = RunKey(
        "mixed",
        default_2x.dt,
        default_2x.dz,
        default_2x.n_v,
        FINE_TABLE.n_z,
        2 * DEFAULT_N_PARTICLES,
    )

    rows: list[dict] = []
    rows.extend(
        compare_pair(
            "proposed_vs_2x_all_kicks",
            [(k, p_key(k), p2_key(k)) for k in KICKS],
            runs,
        )
    )
    for kick in KICKS:
        rows.extend(
            compare_pair(
                f"proposed_vs_2x_{kick}",
                [(kick, p_key(kick), p2_key(kick))],
                runs,
            )
        )
    rows.extend(
        compare_pair("default_vs_2x_mixed", [("mixed", d_mixed, d2_mixed)], runs)
    )
    rows.extend(
        compare_pair(
            "default_vs_proposed_mixed", [("mixed", d_mixed, p_key("mixed"))], runs
        )
    )
    return rows


def particle_rows(runs: dict[RunKey, Errors]) -> list[dict]:
    """Compare particle counts against 1,600,000 at the 2.5 pc height table."""
    finest_n = PARTICLE_COUNTS[-1]

    def key(kick: str, n_particles: int) -> RunKey:
        return RunKey(
            kick,
            PROPOSED_GRID.dt,
            PROPOSED_GRID.dz,
            PROPOSED_GRID.n_v,
            FINE_TABLE.n_z,
            n_particles,
        )

    rows: list[dict] = []
    for n_particles in PARTICLE_COUNTS[:-1]:
        rows.extend(
            compare_pair(
                f"n_{n_particles}_vs_{finest_n}_all_kicks",
                [(k, key(k, n_particles), key(k, finest_n)) for k in KICKS],
                runs,
            )
        )
        for kick in KICKS:
            rows.extend(
                compare_pair(
                    f"n_{n_particles}_vs_{finest_n}_{kick}",
                    [(kick, key(kick, n_particles), key(kick, finest_n))],
                    runs,
                )
            )
    return rows


def order_rows(runs: dict[RunKey, Errors]) -> list[dict]:
    """Measure leapfrog observed order across particle count and table spacing."""
    rows: list[dict] = []
    trios = tuple(zip(ORDER_DTS, ORDER_DTS[1:], ORDER_DTS[2:], strict=False))
    for config_name, (n_z, n_particles) in ORDER_CONFIGS.items():
        spacing_pc = 2 * DEFAULT_TABLE.z_max / (n_z - 1)
        for trio in trios:
            orders = []
            fine_changes = []
            trio_runs = [
                runs[
                    RunKey(
                        ORDER_KICK,
                        dt,
                        PROPOSED_GRID.dz,
                        PROPOSED_GRID.n_v,
                        n_z,
                        n_particles,
                        ORDER_T_MAX,
                    )
                ]
                for dt in trio
            ]
            for key in trio_runs[0]:
                # Leave out t = 0 because no steps have been taken yet.
                series = [r[key][1:] for r in trio_runs]
                orders.append(observed_order(*series))
                fine_changes.append(rms(series[1] - series[2], axis=0))
            low, middle, high = np.quantile(orders, (0, 0.5, 1))
            change_med = float(np.median(fine_changes))
            change_max = float(np.max(fine_changes))
            rows.append(
                {
                    "config": config_name,
                    "kick": ORDER_KICK,
                    "t_max_myr": ORDER_T_MAX,
                    "table_spacing_pc": f"{spacing_pc:.1f}",
                    "n_particles_per_pop": n_particles,
                    "coarsest_dt_myr": trio[0],
                    "middle_dt_myr": trio[1],
                    "finest_dt_myr": trio[2],
                    "order_min": f"{low:.3f}",
                    "order_median": f"{middle:.3f}",
                    "order_max": f"{high:.3f}",
                    "fine_change_median_kms_per_myr": f"{change_med:.6f}",
                    "fine_change_max_kms_per_myr": f"{change_max:.6f}",
                }
            )
    return rows


def benchmark_timing() -> list[dict]:
    """Measure single-process wall time and peak traced memory for one kick."""
    disc = SelfGravitatingDisc()
    kick = make_kick("breathing")
    rows: list[dict] = []
    for label, grid in (("default", DEFAULT_GRID), ("proposed", PROPOSED_GRID)):
        gc.collect()
        tracemalloc.start()
        t0 = time.perf_counter()
        n_steps = round(grid.t_max / grid.dt)
        history = evolve(
            disc, kick, grid.dt, n_steps, DEFAULT_TABLE, DEFAULT_N_PARTICLES
        )
        t1 = time.perf_counter()
        run = follow_populations(disc, kick, history, HEIGHTS, grid)
        t2 = time.perf_counter()
        _, peak_bytes = tracemalloc.get_traced_memory()
        tracemalloc.stop()
        _ = len(run.true_acceleration)
        rows.append(
            {
                "settings": label,
                "dt_myr": grid.dt,
                "dz_pc": grid.dz,
                "n_v": grid.n_v,
                "table_n_z": DEFAULT_TABLE.n_z,
                "n_particles_per_pop": DEFAULT_N_PARTICLES,
                "t_max_myr": grid.t_max,
                "t_output_myr": grid.t_output,
                "evolve_s": f"{t1 - t0:.2f}",
                "follow_s": f"{t2 - t1:.2f}",
                "total_s": f"{t2 - t0:.2f}",
                "peak_traced_mb": f"{peak_bytes / (1024**2):.1f}",
            }
        )
        print(
            f"  timing {label}: evolve={t1 - t0:.2f}s follow={t2 - t1:.2f}s "
            f"total={t2 - t0:.2f}s peak={peak_bytes / (1024**2):.1f} MB"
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
    """Run selected issue #59 self-gravity convergence stages."""
    parser = argparse.ArgumentParser(
        description="Check self-gravity convergence from 300 to 600 Myr."
    )
    parser.add_argument("--output-dir", type=Path, default=Path("results"))
    parser.add_argument("--workers", type=int, default=available_cpus())
    parser.add_argument(
        "--stage",
        choices=("all", *STAGES),
        default="all",
        help="Which convergence stage to run (default: all).",
    )
    arguments = parser.parse_args()
    output_dir = arguments.output_dir
    output_dir.mkdir(parents=True, exist_ok=True)
    selected = STAGES if arguments.stage == "all" else (arguments.stage,)

    metadata = run_metadata(
        {
            "stage": arguments.stage,
            "limit_kms_per_myr": LIMIT_KMS,
            "disc": asdict(SelfGravitatingDisc()),
            "default_grid": asdict(DEFAULT_GRID),
            "proposed_grid": asdict(PROPOSED_GRID),
            "default_table": asdict(DEFAULT_TABLE),
            "fine_table": asdict(FINE_TABLE),
            "default_particles_per_population": DEFAULT_N_PARTICLES,
            "particle_counts_per_population": PARTICLE_COUNTS,
            "order_kick": ORDER_KICK,
            "order_t_max_myr": ORDER_T_MAX,
            "order_dts_myr": ORDER_DTS,
            "order_configs": ORDER_CONFIGS,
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

    needed_keys: set[RunKey] = set()
    if "proposed" in selected:
        needed_keys |= proposed_keys()
    if "particles" in selected:
        needed_keys |= particle_keys()
    if "order" in selected:
        needed_keys |= order_keys()

    runs = execute_runs(needed_keys, arguments.workers) if needed_keys else {}

    if "proposed" in selected:
        write_csv(
            output_dir / "self_gravity_convergence_proposed.csv", proposed_rows(runs)
        )
    if "particles" in selected:
        write_csv(
            output_dir / "self_gravity_convergence_particles.csv", particle_rows(runs)
        )
    if "order" in selected:
        write_csv(output_dir / "self_gravity_convergence_order.csv", order_rows(runs))
    if "timing" in selected:
        print("Benchmarking single-process timing and memory...")
        timing = benchmark_timing()
        write_csv(output_dir / "self_gravity_convergence_timing.csv", timing)

    record = output_dir / "self_gravity_convergence.json"
    record.write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {record}")


if __name__ == "__main__":
    main()
