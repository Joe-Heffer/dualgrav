"""Check the self-gravitating disc, and when it starts to mix, to 1.5 Gyr.

Follows docs/methods/convergence.md, with its unchanged limit of 0.002 km/s/Myr.
The stages run in this order:

1. ``sweep``: change one numerical setting at a time from the defaults
2. ``noise``: refine the height step again with more particles and a finer table,
   to find out why no height step passed the sweep
3. ``proposed``: take the coarsest level of each setting that passes, and check
   them together against a run twice as fine in everything but the table's reach
4. ``mixing``: measure how long the phase spiral of each population appears to have
   been winding, with the disc's gravity moving and with it frozen

Usage: uv run python scripts/self_gravity_late.py --stage STAGE
"""

import argparse
import csv
import json
import os
import time
import tracemalloc
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import asdict, dataclass, replace
from pathlib import Path
from typing import Any

import numpy as np
from late_convergence import DECAY_FRACTIONS, SLIDING_HALF_WIDTH, WINDOWS
from numpy.typing import NDArray
from self_gravity_convergence import (
    HEIGHTS,
    KICKS,
    LIMIT_KMS,
    POPULATIONS,
    Errors,
    make_kick,
    summarise,
    write_csv,
)

from dualgrav.dynamics import trace_back_changing
from dualgrav.metrics import windowed_rms
from dualgrav.mixing import (
    decay_time,
    energies_at_shares,
    sliding_rms,
    turning_point,
    winding_age,
)
from dualgrav.orbitphase import OrbitTable
from dualgrav.populations import isothermal
from dualgrav.provenance import run_metadata
from dualgrav.selfgravity import (
    SELF_GRAVITY_GRID,
    EquilibriumPotential,
    GravityHistory,
    SelfGravitatingDisc,
    Table,
    evolve,
    follow_populations,
)
from dualgrav.simulation import Grid, Snapshots

T_MAX = WINDOWS[-1][1]
T_OUTPUT = 10.0
"""Time between snapshots in Myr. Longer than the default of 4, to save time."""

ESTIMATOR_GROUPS = {
    "all": ("least_squares", "jeans_central", "jeans_raw"),
    "jeans": ("jeans_central", "jeans_raw"),
}
ARMS = {"uniform": (1,), "breathing": (2,), "mixed": (1, 2)}
"""Arms of the spiral that each kick makes."""

SHARES = np.linspace(0.16, 0.84, 121)
"""Shares of the stars, ranked by energy, at which the spiral is measured."""

N_PHASE = 64
AGE_OUTPUT = 20.0
FIT_WINDOW = (300.0, 1500.0)
SMALLEST_RATE = 0.1
"""Slowest growth of the age, per unit of time, that counts as winding."""

RESIDUAL_LIMIT = 0.5
"""Largest RMS distance from a straight line, in radians, for an age to count."""


@dataclass(frozen=True)
class Settings:
    """Numerical settings of one run. The defaults are those of the package."""

    dt: float = SELF_GRAVITY_GRID.dt
    dz: float = SELF_GRAVITY_GRID.dz
    n_v: int = SELF_GRAVITY_GRID.n_v
    spacing: float = 5.0
    z_max: float = 6000.0
    n_particles: int = 400_000

    @property
    def table(self) -> Table:
        """Return the height table."""
        return Table(self.z_max, round(2 * self.z_max / self.spacing) + 1)

    def grid(self) -> Grid:
        """Return the grid out to 1,500 Myr."""
        return Grid(
            v_max=SELF_GRAVITY_GRID.v_max,
            n_v=self.n_v,
            dz=self.dz,
            dt=self.dt,
            t_max=T_MAX,
            t_output=T_OUTPUT,
        )

    def finer(self) -> "Settings":
        """Make everything but the table's reach twice as fine."""
        return Settings(
            self.dt / 2,
            self.dz / 2,
            2 * self.n_v - 1,
            self.spacing / 2,
            self.z_max,
            2 * self.n_particles,
        )


LEVELS: dict[str, tuple[float, ...]] = {
    "dt": (2.0, 1.0, 0.5, 0.25, 0.125),
    "dz": (8.0, 4.0, 2.0, 1.0, 0.5, 0.25),
    "n_v": (601, 1201, 2401, 4801, 9601, 19201),
    "spacing": (10.0, 5.0, 2.5, 1.25),
    "z_max": (6000.0, 12000.0),
    "n_particles": (100_000, 200_000, 400_000, 800_000, 1_600_000),
}
"""Values of each setting, from coarsest to finest."""


NOISE_DZ = (4.0, 2.0, 1.0, 0.5, 0.25)
NOISE_GRAVITY = ((400_000, 5.0), (1_600_000, 5.0), (1_600_000, 1.25), (6_400_000, 5.0))
"""Particles per population and height table spacing in pc, for the noise stage."""


def make_history(kick: str, settings: Settings) -> GravityHistory:
    """Run the disc forwards to 1,500 Myr."""
    return evolve(
        SelfGravitatingDisc(),
        make_kick(kick),
        settings.dt,
        round(T_MAX / settings.dt),
        settings.table,
        settings.n_particles,
    )


def frozen(history: GravityHistory) -> GravityHistory:
    """Hold the disc's gravity at its steady state from before the kick."""
    steady = SelfGravitatingDisc().equilibrium(history.table).disc
    return replace(history, disc=np.broadcast_to(steady, history.disc.shape))


def follow(
    kick: str, history: GravityHistory, grid: Grid, counts: tuple[int, ...]
) -> dict[int, Errors]:
    """Return errors for several velocity grids, from one run on the finest.

    A coarser grid is every second, fourth or eighth velocity of a finer one. The
    path of each star does not depend on the others, so nothing has to be rerun.
    """
    disc = SelfGravitatingDisc()
    run = follow_populations(disc, make_kick(kick), history, HEIGHTS, grid)
    results = {}
    for n_v in counts:
        every, rest = divmod(grid.n_v - 1, n_v - 1)
        if rest:
            raise ValueError(f"{n_v} velocities are not part of {grid.n_v}")
        thinned = {}
        for name, sigma in POPULATIONS.items():
            full = run.snapshots[sigma]
            thinned[name] = Snapshots(
                full.f[..., ::every],
                full.times,
                full.heights,
                full.velocities[::every],
                full.dz,
            )
        results[n_v] = summarise(thinned, run.true_acceleration)
    return results


def run_history(
    kick: str, base: Settings, wanted: tuple[Settings, ...]
) -> dict[tuple[str, Settings], Errors]:
    """Run the disc once, and every tracing that shares its history."""
    history = make_history(kick, base)
    results = {}
    for dz in sorted({s.dz for s in wanted}):
        same = [s for s in wanted if s.dz == dz]
        counts = tuple(s.n_v for s in same)
        errors = follow(kick, history, replace(same[0].grid(), n_v=max(counts)), counts)
        results.update({(kick, s): errors[s.n_v] for s in same})
    return results


def run_cases(
    cases: set[Settings], workers: int, kicks: tuple[str, ...] = KICKS
) -> dict[tuple[str, Settings], Errors]:
    """Run every case for every kick, the slowest first."""
    groups: dict[Settings, list[Settings]] = {}
    for case in cases:
        # dz and n_v only affect the tracing, so these cases share a history.
        key = replace(case, dz=Settings.dz, n_v=Settings.n_v)
        groups.setdefault(key, []).append(case)

    def cost(item: tuple[Settings, list[Settings]]) -> float:
        base, wanted = item
        tracing = sum({s.dz: s.n_v / 1201 for s in wanted}.values())
        return (1.5 * base.n_particles / 400_000 + tracing) / base.dt

    ordered = sorted(groups.items(), key=cost, reverse=True)
    started = time.perf_counter()
    results: dict[tuple[str, Settings], Errors] = {}
    with ProcessPoolExecutor(workers) as pool:
        futures = {
            pool.submit(run_history, kick, base, tuple(wanted)): (kick, base)
            for base, wanted in ordered
            for kick in kicks
        }
        for done, future in enumerate(as_completed(futures), start=1):
            results.update(future.result())
            elapsed = time.perf_counter() - started
            print(f"[{done}/{len(futures)}] {elapsed:.0f} s {futures[future]}")
    return results


def change_rows(
    label: dict[str, object],
    tested: Settings,
    reference: Settings,
    runs: dict[tuple[str, Settings], Errors],
    kicks: tuple[str, ...] = KICKS,
) -> list[dict]:
    """Return the RMS change between two runs in every case."""
    rows = []
    for kick in kicks:
        best = runs[kick, reference]
        for (estimator, quantity), values in runs[kick, tested].items():
            times = np.arange(len(values), dtype=float) * T_OUTPUT
            change = values - best[estimator, quantity]
            for window in WINDOWS:
                for height, size, value in zip(
                    HEIGHTS,
                    windowed_rms(change, times, window),
                    windowed_rms(values, times, window),
                    strict=True,
                ):
                    rows.append(
                        {
                            **label,
                            "kick": kick,
                            "estimator": estimator,
                            "quantity": quantity,
                            "height_pc": height,
                            "window_start_myr": window[0],
                            "window_stop_myr": window[1],
                            "rms_kms_per_myr": f"{value:.6f}",
                            "change_kms_per_myr": f"{size:.3e}",
                        }
                    )
    return rows


def summary_rows(label: dict[str, object], rows: list[dict]) -> list[dict]:
    """Return the largest change before and after 600 Myr, by estimator group."""
    summary = []
    for group, estimators in ESTIMATOR_GROUPS.items():
        for name, late in (("0_to_600", False), ("600_to_1500", True)):
            matching = [
                row
                for row in rows
                if row["estimator"] in estimators
                and (row["window_start_myr"] >= 600) == late
            ]
            worst = max(matching, key=lambda row: float(row["change_kms_per_myr"]))
            changes = [float(row["change_kms_per_myr"]) for row in matching]
            summary.append(
                {
                    **label,
                    "estimators": group,
                    "times_myr": name,
                    "largest_change_kms_per_myr": f"{max(changes):.3e}",
                    "passes": max(changes) < LIMIT_KMS,
                    "cases_over_limit": sum(c >= LIMIT_KMS for c in changes),
                    "cases": len(changes),
                    **{
                        f"worst_{key}": worst[key]
                        for key in (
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


def make_settings(values: dict[str, float]) -> Settings:
    """Change some settings from their defaults, keeping counts as whole numbers."""
    changes: dict[str, Any] = {
        name: int(value) if name in ("n_v", "n_particles") else float(value)
        for name, value in values.items()
    }
    return replace(Settings(), **changes)


def with_level(setting: str, level: float) -> Settings:
    """Change one setting from its default."""
    return make_settings({setting: level})


def run_sweep(output_dir: Path, workers: int) -> None:
    """Change one setting at a time."""
    cases = {with_level(s, level) for s, levels in LEVELS.items() for level in levels}
    runs = run_cases(cases, workers)
    rows, summary = [], []
    for setting, (*others, finest) in LEVELS.items():
        for level in others:
            label = {"setting": setting, "level": level, "compared_with": finest}
            tested = with_level(setting, level)
            new = change_rows(label, tested, with_level(setting, finest), runs)
            rows += new
            summary += summary_rows(label, new)
    write_csv(output_dir / "self_gravity_late_sweep.csv", rows)
    write_csv(output_dir / "self_gravity_late_sweep_summary.csv", summary)


def run_noise(output_dir: Path, workers: int) -> None:
    """Refine the height step for several levels of noise in the stored gravity.

    If finer steps only pick up particle noise, the changes shrink with more
    particles. This uses the breathing kick, the worst case of the sweep.
    """
    kicks = ("breathing",)

    def case(gravity: tuple[int, float], dz: float) -> Settings:
        return Settings(dz=dz, n_v=2401, n_particles=gravity[0], spacing=gravity[1])

    runs = run_cases(
        {case(g, dz) for g in NOISE_GRAVITY for dz in NOISE_DZ}, workers, kicks
    )
    pairs = [
        (f"dz_{dz}_vs_{NOISE_DZ[-1]}", g, case(g, dz), case(g, NOISE_DZ[-1]))
        for g in NOISE_GRAVITY
        for dz in NOISE_DZ[:-1]
    ] + [
        (f"best_gravity_at_dz_{dz}", g, case(g, dz), case(NOISE_GRAVITY[-1], dz))
        for g in NOISE_GRAVITY[:-1]
        for dz in NOISE_DZ
    ]
    summary = []
    for name, (n_particles, spacing), tested, reference in pairs:
        label = {"check": name, "n_particles": n_particles, "spacing_pc": spacing}
        rows = change_rows(label, tested, reference, runs, kicks)
        summary += summary_rows(label, rows)
    write_csv(output_dir / "self_gravity_late_noise_summary.csv", summary)


def proposed_settings(output_dir: Path) -> dict[str, Settings]:
    """Return the coarsest passing level of each setting, by estimator group."""
    path = output_dir / "self_gravity_late_sweep_summary.csv"
    with path.open(encoding="utf-8") as file:
        rows = list(csv.DictReader(file))
    proposed = {}
    for group in ESTIMATOR_GROUPS:
        chosen = {}
        for setting, levels in LEVELS.items():
            for level in levels[:-1]:
                matching = [
                    row["passes"] == "True"
                    for row in rows
                    if row["setting"] == setting
                    and float(row["level"]) == level
                    and row["estimators"] == group
                ]
                if all(matching):
                    chosen[setting] = level
                    break
            else:
                print(f"No tested level of {setting} passes for {group}")
                break
        else:
            proposed[group] = make_settings(chosen)
    return proposed


def benchmark(settings: Settings) -> dict:
    """Time one breathing kick in a single process, with its peak traced memory."""
    tracemalloc.start()
    start = time.perf_counter()
    history = make_history("breathing", settings)
    middle = time.perf_counter()
    follow("breathing", history, settings.grid(), (settings.n_v,))
    stop = time.perf_counter()
    _, peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    return {
        "evolve_s": round(middle - start, 1),
        "follow_s": round(stop - middle, 1),
        "peak_traced_mb": round(peak / 1e6),
    }


def run_proposed(output_dir: Path, workers: int) -> dict:
    """Check the proposed settings together, and time them."""
    proposed = proposed_settings(output_dir)
    cases = {c for s in proposed.values() for c in (s, s.finer())}
    runs = run_cases(cases, workers)
    rows, summary = [], []
    for group, settings in proposed.items():
        label: dict[str, object] = {"proposal": group}
        new = change_rows(label, settings, settings.finer(), runs)
        rows += new
        summary += summary_rows(label, new)
    write_csv(output_dir / "self_gravity_late_proposed.csv", rows)
    write_csv(output_dir / "self_gravity_late_proposed_summary.csv", summary)
    with ProcessPoolExecutor(1) as pool:
        timings = {g: pool.submit(benchmark, s).result() for g, s in proposed.items()}
    return {
        "proposed": {g: asdict(s) for g, s in proposed.items()},
        "timings": timings,
    }


def ages(
    kick: str, history: GravityHistory, output: float = AGE_OUTPUT
) -> dict[tuple[str, str, int], tuple[NDArray[np.float64], NDArray[np.float64]]]:
    """Return the winding age and its residual at every output time.

    Keys are the population, the population whose central energies are used, and
    the number of arms. Energies, phases and frequencies are those of the steady
    disc before the kick.
    """
    equilibrium = SelfGravitatingDisc().equilibrium(history.table)
    phase = np.arange(N_PHASE) * 2 * np.pi / N_PHASE
    every = round(output / history.dt)
    n_outputs = (len(history.disc) - 1) // every
    results = {}
    for energies_of, sigma in POPULATIONS.items():
        z, v, omega = orbit_points(sigma, equilibrium, phase)
        density: dict[str, list[NDArray[np.float64]]] = {n: [] for n in POPULATIONS}
        for step in range(n_outputs + 1):
            z0, v0 = trace_back_changing(
                z, v, history.acceleration, history.dt, step * every
            )
            v0 -= make_kick(kick)(z0)
            for name, value in POPULATIONS.items():
                density[name].append(isothermal(z0, v0, value, equilibrium))
        for name, f in density.items():
            for arms in ARMS[kick]:
                results[name, energies_of, arms] = winding_age(np.array(f), omega, arms)
    return results


def orbit_points(
    sigma_kms: float, potential: EquilibriumPotential, phase: NDArray[np.float64]
) -> tuple[NDArray[np.float64], NDArray[np.float64], NDArray[np.float64]]:
    """Return heights and velocities round each orbit, and its frequency."""
    tops = turning_point(energies_at_shares(sigma_kms, potential, SHARES), potential)
    orbits = OrbitTable.build(potential, tops)
    top, theta = np.meshgrid(tops, phase, indexing="ij")
    z, v = orbits.place(top, theta)
    return z, v, 2 * np.pi / orbits.period


def start_of_mixing(
    age: NDArray[np.float64], residual: NDArray[np.float64], times: NDArray[np.float64]
) -> dict[str, float | int]:
    """Fit a straight line to the age, and find when it was zero."""
    inside = (times >= FIT_WINDOW[0]) & (times <= FIT_WINDOW[1])
    good = inside & (residual < RESIDUAL_LIMIT)
    row: dict[str, float | int] = {
        "times_used": int(good.sum()),
        "times_in_window": int(inside.sum()),
        "largest_residual_rad": round(float(residual[inside].max()), 3),
    }
    if good.sum() < 3:
        return row | {"rate": np.nan, "start_myr": np.nan, "scatter_myr": np.nan}
    rate, offset = np.polyfit(times[good], age[good], 1)
    scatter = float(np.std(age[good] - rate * times[good] - offset))
    start = -offset / rate if rate > SMALLEST_RATE else np.nan
    return row | {
        "rate": round(float(rate), 4),
        "start_myr": round(float(start), 1),
        "scatter_myr": round(scatter, 1),
    }


def mixing_case(
    kick: str, gravity: str, label: str, settings: Settings
) -> tuple[list[dict], list[dict], list[dict]]:
    """Measure winding ages, starts of mixing and decay times in one run."""
    history = make_history(kick, settings)
    if gravity == "frozen":
        history = frozen(history)
    case = {"kick": kick, "gravity": gravity, "settings": label}
    series, starts, decays = [], [], []
    for (name, energies_of, arms), (age, residual) in ages(kick, history).items():
        times = np.arange(len(age), dtype=float) * AGE_OUTPUT
        key = {**case, "population": name, "energies_of": energies_of, "arms": arms}
        starts.append({**key, **start_of_mixing(age, residual, times)})
        series += [
            {
                **key,
                "time_myr": t,
                "age_myr": f"{a:.2f}",
                "residual_rad": f"{r:.4f}",
            }
            for t, a, r in zip(times, age, residual, strict=True)
        ]
    errors = follow(kick, history, settings.grid(), (settings.n_v,))[settings.n_v]
    for name in POPULATIONS:
        values = errors["jeans_central", f"{name}_error"]
        times = np.arange(len(values), dtype=float) * T_OUTPUT
        envelope = sliding_rms(values, times, SLIDING_HALF_WIDTH)
        crossings = [decay_time(envelope, times, x) for x in DECAY_FRACTIONS]
        for i, height in enumerate(HEIGHTS):
            decays.append(
                {
                    **case,
                    "population": name,
                    "height_pc": height,
                    **{
                        f"t_{100 * x:.0f}_myr": f"{t[i]:.1f}"
                        for x, t in zip(DECAY_FRACTIONS, crossings, strict=True)
                    },
                }
            )
    return series, starts, decays


def run_mixing(output_dir: Path, workers: int) -> dict:
    """Measure the start of mixing with moving and frozen gravity."""
    # Ages do not use the velocity grid, and decay times use a Jeans estimator.
    settings = proposed_settings(output_dir)["jeans"]
    options = {"proposed": settings, "finer": settings.finer()}
    cases = [
        (kick, gravity, label, value)
        for label, value in reversed(options.items())
        for gravity in ("moving", "frozen")
        for kick in KICKS
    ]
    with ProcessPoolExecutor(workers) as pool:
        results = list(pool.map(mixing_case, *zip(*cases, strict=True)))
    for name, parts in zip(
        ("ages", "starts", "decay"), zip(*results, strict=True), strict=True
    ):
        path = output_dir / f"self_gravity_late_{name}.csv"
        write_csv(path, [row for part in parts for row in part])
    return {"mixing_settings": {k: asdict(v) for k, v in options.items()}}


def main() -> None:
    """Run one stage and record how it was made."""
    parser = argparse.ArgumentParser(description="Check self-gravity to 1.5 Gyr.")
    parser.add_argument("--output-dir", type=Path, default=Path("results"))
    parser.add_argument("--workers", type=int, default=os.cpu_count())
    parser.add_argument(
        "--stage", choices=("sweep", "noise", "proposed", "mixing"), required=True
    )
    arguments = parser.parse_args()
    output_dir = arguments.output_dir
    output_dir.mkdir(parents=True, exist_ok=True)
    # Taken first, so that it records the code that was run.
    metadata = run_metadata(
        {
            "stage": arguments.stage,
            "limit_kms_per_myr": LIMIT_KMS,
            "disc": asdict(SelfGravitatingDisc()),
            "defaults": asdict(Settings()),
            "levels": LEVELS,
            "noise_dz_pc": NOISE_DZ,
            "noise_particles_and_spacing": NOISE_GRAVITY,
            "heights_pc": HEIGHTS,
            "sigma_kms": POPULATIONS,
            "kicks": KICKS,
            "time_windows_myr": WINDOWS,
            "t_output_myr": T_OUTPUT,
            "energy_shares": [float(SHARES[0]), float(SHARES[-1]), len(SHARES)],
            "n_phase": N_PHASE,
            "age_output_myr": AGE_OUTPUT,
            "fit_window_myr": FIT_WINDOW,
            "residual_limit_rad": RESIDUAL_LIMIT,
            "smallest_rate": SMALLEST_RATE,
        },
        seed=None,
    )
    extra: dict = {}
    if arguments.stage == "sweep":
        run_sweep(output_dir, arguments.workers)
    elif arguments.stage == "noise":
        run_noise(output_dir, arguments.workers)
    elif arguments.stage == "proposed":
        extra = run_proposed(output_dir, arguments.workers)
    else:
        extra = run_mixing(output_dir, arguments.workers)
    record = output_dir / f"self_gravity_late_{arguments.stage}.json"
    record.write_text(json.dumps(metadata | extra, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {record}")


if __name__ == "__main__":
    main()
