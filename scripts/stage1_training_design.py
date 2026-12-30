"""Run training-only 1D Stage 1 simulations to calibrate thresholds and design.

Executes ONLY the ``split == "train"`` runs from
``dualgrav.calibration.build_stage1_1d_design``. Held-out runs are intentionally
inaccessible from this script (no ``--held-out`` flag exists) until human
sign-off on #89, #94 and #122 and a Zenodo v0.2.0 tag.
"""

import argparse
import json
import math
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict, dataclass, replace
from pathlib import Path
from typing import NamedTuple

import numpy as np
from numpy.typing import NDArray
from scipy.stats import norm

from dualgrav.calibration import (
    BASELINE_SIGMAS_KMS,
    DECISION_STARS,
    ERROR_CUTOFF,
    MAX_MILKY_WAY_GRADIENT,
    MIN_ERROR_REDUCTION,
    PRIMARY_PAIR_KMS,
    REFERENCE_SIGMA_KMS,
    STAGE1_HEIGHTS_PC,
    STAGE1_PAIRS,
    Stage1RunSpec,
    beats_model8,
    breathing_gradient_kms_kpc,
    build_stage1_1d_design,
    choose_baseline_population,
    conditional_upper_envelope,
    detection_metrics,
    detection_verdict,
    error_reduction,
    filter_runs_by_split,
    fit_correction,
    flag_threshold,
    noisy_score,
    noisy_upper_envelope,
    population_error_budget,
    rms_error_recovered,
    roc_curve_and_auc,
    wilson_interval,
)
from dualgrav.compute import available_cpus
from dualgrav.disturbances import (
    Forcing,
    Kick,
    breathing_kick,
    mixed_kick,
    no_kick,
    spiral_forcing,
    uniform_kick,
)
from dualgrav.dynamics import leapfrog, trace_back, trace_back_changing
from dualgrav.estimators import jeans_central, jeans_raw
from dualgrav.populations import isothermal
from dualgrav.potentials import DiscHaloPotential
from dualgrav.provenance import run_metadata
from dualgrav.selfgravity import (
    SelfGravitatingDisc,
    Table,
    evolve,
    follow_populations,
)
from dualgrav.simulation import Grid, Snapshots, forcing_history
from dualgrav.units import KMS_TO_PC_PER_MYR
from dualgrav.velocitytest import VelocityTest, expected_velocity_test

ALL_SIGMAS_KMS: tuple[float, ...] = (12.0, 16.0, 19.0, 21.0, 25.0, 37.0)
GRAD_BINS: tuple[tuple[str, float, float], ...] = (
    ("0_to_1", 0.0, 1.0),
    ("1_to_2", 1.0, 2.0),
    ("2_to_5", 2.0, 5.0),
    ("5_to_8", 5.0, 8.0),
    ("gt_8", 8.0, math.inf),
)
NOISE_COUNTS: tuple[int | None, ...] = (None, 350_000, 35_000, 2_500)
ConfigKey = tuple[str, str, float, float | None]
WindowSignals = dict[str, NDArray[np.float64]]
"""Two-sided signals in pc/Myr², and their variances for one star in total, with
axes (time, height). Keys are ``<pair>/<predictor>`` with ``/variance`` added."""
ConfigOutput = tuple[
    dict[float, Snapshots], NDArray[np.float64], NDArray[np.float64], WindowSignals
]
# The window of docs/methods/velocity-test.md.
WINDOW_CENTRES_PC = (400.0, 800.0)
WINDOW_HALF_WIDTH_PC = 200.0
WINDOW_STEP_PC = 20.0
MODEL8_VERSIONS = ("model8_cold", "model8_hot", "model8_combined")
PREDICTORS = ("difference", *MODEL8_VERSIONS)
ENVELOPE_CAPS = (0.02, 0.05, 0.10, 0.15)
# Total stars at each height. The first is that of the decision. The second is
# roughly what the low-alpha stars outside the development slice give at 400 pc.
ENVELOPE_STARS: tuple[int, ...] = (DECISION_STARS, 200_000)
SIDES = ("two_sided", "north", "south")
Records = list[dict[str, float | str]]


def _make_kick(kind: str, amplitude: float) -> Kick:
    """Build the impulsive kick matching ``kind`` and ``amplitude``."""
    if kind == "uniform":
        return uniform_kick(amplitude)
    if kind == "breathing":
        return breathing_kick(amplitude)
    if kind == "mixed":
        return mixed_kick(amplitude)
    return no_kick


def _make_forcing(
    amplitude: float,
    period: float,
    pot: DiscHaloPotential,
) -> Forcing:
    """Build spiral forcing with peak strength expressed relative to disc pull."""
    disc_pull_kms_myr = float(-pot.acceleration(400.0)) / KMS_TO_PC_PER_MYR
    return spiral_forcing(amplitude * disc_pull_kms_myr, period, ramp=period / 2.0)


def _two_sided_avg(
    values: NDArray[np.float64],
    heights: tuple[float, ...],
) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    """Average antisymmetric acceleration at (-400,+400) and (-800,+800) pc."""
    idx = {h: i for i, h in enumerate(heights)}
    avg_400 = 0.5 * (values[:, idx[400.0]] - values[:, idx[-400.0]])
    avg_800 = 0.5 * (values[:, idx[800.0]] - values[:, idx[-800.0]])
    return avg_400, avg_800


def _population_errors(
    snaps: dict[float, Snapshots], truth: NDArray[np.float64]
) -> dict[str, NDArray[np.float64]]:
    """Return the signed fractional error of every population, by side.

    Each estimate is compared with the true acceleration on the same side, or with
    the average of the two sides. Axes are (time, height), at 400 and 800 pc.
    """
    index = {h: i for i, h in enumerate(STAGE1_HEIGHTS_PC)}
    north = [index[h] for h in WINDOW_CENTRES_PC]
    south = [index[-h] for h in WINDOW_CENTRES_PC]

    def by_side(values: NDArray[np.float64]) -> dict[str, NDArray[np.float64]]:
        above, below = values[:, north], values[:, south]
        return {"two_sided": (above - below) / 2, "north": above, "south": below}

    true = by_side(truth)
    out: dict[str, NDArray[np.float64]] = {}
    for sigma, s in snaps.items():
        estimate = by_side(jeans_central(s.f, s.velocities, s.dz))
        for side in SIDES:
            out[f"err_{side}_{int(sigma)}"] = estimate[side] / true[side] - 1.0
    return out


def _baseline(by_sigma: dict[float, NDArray[np.float64]]) -> NDArray[np.float64]:
    """Join the columns of the best single population at each height.

    The inputs have axes (time, height), at 400 and 800 pc.
    """
    return np.column_stack(
        [
            by_sigma[BASELINE_SIGMAS_KMS[height]][:, i]
            for i, height in enumerate(WINDOW_CENTRES_PC)
        ]
    )


def _window_errors(
    signals: WindowSignals,
    calm: WindowSignals,
    truth: NDArray[np.float64],
    calm_truth: NDArray[np.float64],
    smooth: NDArray[np.float64],
    pair: tuple[float, float],
) -> dict[str, NDArray[np.float64]]:
    """Return windowed errors and differences, as fractions, without noise.

    The true acceleration is that at the centre of the window. A window has an
    error even in a steady disc, because the density curves across it. That error
    is measured at the start of the undisturbed run ``calm`` and taken away.
    Axes are (time, height).
    """

    def shifted(sigma: float, form: str) -> NDArray[np.float64]:
        name = f"{int(sigma)}/{form}"
        return signals[name] - calm[name][0] + calm_truth[0]

    out = {
        f"window_err_{int(sigma)}": (shifted(sigma, "jeans") - truth) / truth
        for sigma in ALL_SIGMAS_KMS
    }
    cold, hot = pair
    nine = _baseline({sigma: shifted(sigma, "jeans") for sigma in ALL_SIGMAS_KMS})
    raw_nine = _baseline({sigma: shifted(sigma, "raw") for sigma in ALL_SIGMAS_KMS})
    out["window_err_model9"] = (nine - truth) / truth
    out["window_err_model9_smooth"] = (nine - smooth) / smooth
    out["window_err_model9_raw"] = (raw_nine - truth) / truth
    out["window_difference_raw"] = (shifted(cold, "raw") - shifted(hot, "raw")) / truth
    out["window_difference_smooth"] = (
        shifted(cold, "jeans") - shifted(hot, "jeans")
    ) / smooth
    return out


def _measure_gradients(
    snaps: Snapshots,
    z_heights: NDArray[np.float64],
) -> NDArray[np.float64]:
    """Measure observed breathing gradient (km/s/kpc) at every snapshot time."""
    f_centre = snaps.f[:, :, 1, :]
    out = np.empty(snaps.times.size, dtype=float)
    for t_idx in range(snaps.times.size):
        out[t_idx] = breathing_gradient_kms_kpc(
            f_centre[t_idx], z_heights, snaps.velocities, z_max_pc=800.0
        )
    return out


def _fixed_start_grid(
    heights_pc: tuple[float, ...],
    grid: Grid,
) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    """Build initial (z, v) coordinate arrays of shape (n_h, 3, n_v)."""
    z_centre = np.asarray(heights_pc, dtype=float)
    offsets = grid.dz * np.array([-1.0, 0.0, 1.0])
    shape = (z_centre.size, 3, grid.n_v)
    z_start = np.broadcast_to((z_centre[:, None] + offsets)[..., None], shape).copy()
    v_start = np.broadcast_to(grid.velocities, shape).copy()
    return z_start, v_start


def _pair_label(pair: tuple[float, float]) -> str:
    """Return the name of a population pair, such as ``16v21``."""
    return "v".join(str(int(sigma)) for sigma in pair)


def _window_centres() -> tuple[float, ...]:
    """Return every third window height, for grids with a step of 20 pc.

    Snapshots hold z - dz, z and z + dz, so these fill all four windows. The order
    is +400, -400, +800 and -800 pc.
    """
    n_heights = round(2 * WINDOW_HALF_WIDTH_PC / WINDOW_STEP_PC) + 1
    offsets = np.linspace(-WINDOW_HALF_WIDTH_PC, WINDOW_HALF_WIDTH_PC, n_heights)
    return tuple(
        float(side * centre + offset)
        for centre in WINDOW_CENTRES_PC
        for side in (1, -1)
        for offset in offsets[1::3]
    )


def _raw_window_estimate(
    density: NDArray[np.float64],
    z: NDArray[np.float64],
    velocities: NDArray[np.float64],
) -> float:
    """Return the windowed Jeans estimate that keeps the mean velocity.

    It is that of ``_split_estimates`` in ``dualgrav.velocitytest`` with g = v,
    but with no mean velocity taken away: ``-Σ v² K'(z) / Σ K(z)``.
    """
    half_width = (z[-1] - z[0]) / 2
    x = (z - z.mean()) / half_width
    simpson = np.where(np.arange(z.size) % 2 == 1, 4.0, 2.0)
    simpson[[0, -1]] = 1.0
    push = simpson * 2 * x / half_width @ (density @ velocities**2)
    return float(push / (simpson * (1 - x**2) @ density.sum(axis=1)))


def window_signals(snaps: dict[float, Snapshots]) -> WindowSignals:
    """Apply the velocity test and the windowed population difference.

    Every predictor uses the same total number of stars, half on each side of the
    plane. The difference and the combined sample take half from each population.
    The Jeans estimate of every population is given too, in both forms.
    ``snaps`` must hold the heights of ``_window_centres`` at a step of 20 pc.
    """
    first = next(iter(snaps.values()))
    n_times, n_v = first.times.size, first.velocities.size
    offsets = first.dz * np.array([-1.0, 0.0, 1.0])
    heights = (first.heights[:, None] + offsets).reshape(4, -1)
    densities = {
        sigma: s.f.reshape(n_times, 4, heights.shape[1], n_v)
        for sigma, s in snaps.items()
    }
    out: WindowSignals = {}
    for pair in STAGE1_PAIRS:
        for name in PREDICTORS:
            for suffix in ("", "/variance"):
                out[f"{_pair_label(pair)}/{name}{suffix}"] = np.zeros((n_times, 2))
    for sigma in snaps:
        for form in ("jeans", "raw", "jeans/variance"):
            out[f"{int(sigma)}/{form}"] = np.zeros((n_times, 2))
    for i_time in range(n_times):
        for i_window, z in enumerate(heights):
            cell = (i_time, i_window // 2)
            side = 1 - 2 * (i_window % 2)

            def test(
                density: NDArray[np.float64], z: NDArray[np.float64] = z
            ) -> VelocityTest:
                return expected_velocity_test(density, z, first.velocities, 1)

            shares = {
                sigma: f[i_time, i_window] / f[i_time, i_window].sum()
                for sigma, f in densities.items()
            }
            alone = {sigma: test(share) for sigma, share in shares.items()}
            for sigma, share in shares.items():
                raw = _raw_window_estimate(share, z, first.velocities)
                out[f"{int(sigma)}/jeans"][cell] += side * alone[sigma].jeans / 2
                out[f"{int(sigma)}/raw"][cell] += side * raw / 2
                # Half the stars are on each side, as for the signals below.
                out[f"{int(sigma)}/jeans/variance"][cell] += (
                    alone[sigma].jeans_error ** 2 / 2
                )
            for cold, hot in STAGE1_PAIRS:
                label = _pair_label((cold, hot))
                combined = test(shares[cold] + shares[hot])
                for name, result in zip(
                    MODEL8_VERSIONS, (alone[cold], alone[hot], combined), strict=True
                ):
                    # The two-sided average is (north - south) / 2. Each side has
                    # half the stars, so a variance of 2 per star.
                    out[f"{label}/{name}"][cell] += side * result.signal / 2
                    out[f"{label}/{name}/variance"][cell] += result.signal_error**2 / 2
                gap = alone[cold].jeans - alone[hot].jeans
                out[f"{label}/difference"][cell] += side * gap / 2
                # Each population has half the stars again.
                out[f"{label}/difference/variance"][cell] += (
                    alone[cold].jeans_error ** 2 + alone[hot].jeans_error ** 2
                )
    return out


def _window_grid(grid: Grid, window_n_v: int) -> Grid:
    """Return the settings for the windows of the velocity test."""
    return replace(grid, dz=WINDOW_STEP_PC, n_v=window_n_v)


def _run_fixed_unforced(
    keys: list[ConfigKey],
    pot: DiscHaloPotential,
    grid: Grid,
    window_n_v: int,
) -> dict[ConfigKey, ConfigOutput]:
    """Trace unforced fixed-potential orbits once and reuse for all kicks/σ."""
    z_start, v_start = _fixed_start_grid(STAGE1_HEIGHTS_PC, grid)
    every = round(grid.t_output / grid.dt)
    n_outputs = round(grid.t_max / grid.t_output)
    traced = list(trace_back(z_start, v_start, pot, grid.dt, every, n_outputs))
    z0_all = np.array([z for z, _ in traced])
    v0_all = np.array([v for _, v in traced])
    window_grid = _window_grid(grid, window_n_v)
    centres = _window_centres()
    z_window, v_window = _fixed_start_grid(centres, window_grid)
    traced = list(trace_back(z_window, v_window, pot, grid.dt, every, n_outputs))
    z0_window = np.array([z for z, _ in traced])
    v0_window = np.array([v for _, v in traced])
    times = np.arange(n_outputs + 1, dtype=float) * grid.t_output
    z_arr = np.asarray(STAGE1_HEIGHTS_PC, dtype=float)
    truth = np.broadcast_to(
        pot.acceleration(z_arr)[None, :], (times.size, z_arr.size)
    ).copy()

    out: dict[ConfigKey, ConfigOutput] = {}
    for key in keys:
        kick = _make_kick(key[1], key[2])
        v_init = v0_all - kick(z0_all)
        snaps = {
            sig: Snapshots(
                isothermal(z0_all, v_init, sig, pot),
                times,
                z_arr,
                grid.velocities,
                grid.dz,
            )
            for sig in ALL_SIGMAS_KMS
        }
        windows = {
            sig: Snapshots(
                isothermal(z0_window, v0_window - kick(z0_window), sig, pot),
                times,
                np.asarray(centres),
                window_grid.velocities,
                window_grid.dz,
            )
            for sig in ALL_SIGMAS_KMS
        }
        out[key] = (snaps, times, truth, window_signals(windows))
    return out


def _run_parallel_worker(
    task: tuple[ConfigKey, Grid, int, float, int],
) -> tuple[ConfigKey, ConfigOutput]:
    """Run one forced fixed-potential or self-gravity config in a worker."""
    key, grid, n_particles, spacing, window_n_v = task
    window_grid = _window_grid(grid, window_n_v)
    gravity, kind, amp, period = key
    pot = DiscHaloPotential()
    z_arr = np.asarray(STAGE1_HEIGHTS_PC, dtype=float)

    if gravity == "fixed":
        assert_period = period if period is not None else 300.0
        forcing = _make_forcing(amp, assert_period, pot)
        every = round(grid.t_output / grid.dt)
        n_outputs = round(grid.t_max / grid.t_output)
        times = np.arange(n_outputs + 1, dtype=float) * grid.t_output

        def total_accel(z: NDArray[np.float64], step: int) -> NDArray[np.float64]:
            return pot.acceleration(z) + forcing(z, step * grid.dt)

        def follow(heights: tuple[float, ...], numbers: Grid) -> dict[float, Snapshots]:
            z_start, v_start = _fixed_start_grid(heights, numbers)
            z0_all = np.empty((n_outputs + 1, *z_start.shape))
            v0_all = np.empty((n_outputs + 1, *v_start.shape))
            for output in range(n_outputs + 1):
                z0_all[output], v0_all[output] = trace_back_changing(
                    z_start, v_start, total_accel, numbers.dt, output * every
                )
            return {
                sig: Snapshots(
                    isothermal(z0_all, v0_all, sig, pot),
                    times,
                    np.asarray(heights),
                    numbers.velocities,
                    numbers.dz,
                )
                for sig in ALL_SIGMAS_KMS
            }

        snaps = follow(STAGE1_HEIGHTS_PC, grid)
        signals = window_signals(follow(_window_centres(), window_grid))
        truth = pot.acceleration(z_arr)[None, :] + forcing_history(
            forcing, z_arr, times
        )
        return key, (snaps, times, truth, signals)

    disc = SelfGravitatingDisc(
        sigmas_kms=(12.0, 25.0),
        surface_densities=(26.5, 26.5),
        tracer_sigmas_kms=(16.0, 19.0, 21.0, 37.0),
    )
    kick = _make_kick(kind, amp)
    forcing_sg = _make_forcing(amp, period, pot) if period is not None else None
    table = Table(z_max=8500.0, n_z=round(17_000.0 / spacing) + 1)
    n_steps = round(grid.t_max / grid.dt)
    history = evolve(disc, kick, grid.dt, n_steps, table, n_particles, forcing_sg)
    res = follow_populations(disc, kick, history, STAGE1_HEIGHTS_PC, grid)
    windows = follow_populations(disc, kick, history, _window_centres(), window_grid)
    return key, (
        res.snapshots,
        res.snapshots[12.0].times,
        res.true_acceleration,
        window_signals(windows.snapshots),
    )


@dataclass(frozen=True)
class RunSettings:
    """Numerical settings for the three kinds of run.

    ``window_n_v`` is the number of velocities in the windows of the velocity test.
    """

    fixed: Grid
    forced: Grid
    self_gravity: Grid
    n_particles: int
    window_n_v: int
    table_spacing_pc: float = 10.0


# Coarse and fast, for exploring the design.
TRAINING_SETTINGS = RunSettings(
    fixed=Grid(n_v=601, dt=1.0, t_max=1500.0, t_output=20.0),
    forced=Grid(n_v=481, dt=1.0, t_max=1500.0, t_output=50.0),
    self_gravity=Grid(n_v=481, dt=1.0, t_max=1500.0, t_output=50.0),
    n_particles=25_000,
    window_n_v=481,
)
QUICK_SETTINGS = RunSettings(
    fixed=Grid(n_v=481, dt=2.0, t_max=600.0, t_output=40.0),
    forced=Grid(n_v=481, dt=2.0, t_max=600.0, t_output=50.0),
    self_gravity=Grid(n_v=481, dt=2.0, t_max=200.0, t_output=40.0),
    n_particles=15_000,
    window_n_v=481,
)
# Settings from docs/methods/convergence.md, for the Jeans estimators only. The fixed
# potential meets the limit on numerical error. Self-gravity misses it from 1,200 Myr,
# and is run under the conditions in docs/methods/stage1-design.md, which also has the
# check of window_n_v. The held-out runs use these, and so must the training runs that
# their correction factors come from.
HELD_OUT_SETTINGS = RunSettings(
    fixed=Grid(t_max=1500.0, t_output=20.0),
    forced=Grid(t_max=1500.0, t_output=20.0),
    self_gravity=Grid(dt=0.25, dz=1.0, n_v=9601, t_max=1500.0, t_output=20.0),
    n_particles=1_600_000,
    window_n_v=601,
    table_spacing_pc=2.5,
)
SETTINGS: dict[str, RunSettings] = {
    "coarse": TRAINING_SETTINGS,
    "held_out": HELD_OUT_SETTINGS,
    "quick": QUICK_SETTINGS,
}
"""Settings by the name that the output file and its provenance use."""
OUTPUT_DIR = Path("results/stage1_training_design")


def training_file(settings_name: str) -> str:
    """Return the name of the output file for the training runs at some settings."""
    return f"stage1_training_{settings_name}_settings.json"


def run_configs(
    specs: list[Stage1RunSpec],
    settings: RunSettings,
    quick: bool = False,
) -> dict[ConfigKey, ConfigOutput]:
    """Deduplicate and run the physical configurations of ``specs``."""
    pot = DiscHaloPotential()

    unique_keys: list[ConfigKey] = []
    durations: dict[ConfigKey, float] = {}
    for spec in specs:
        key: ConfigKey = (
            spec.gravity_model,
            spec.disturbance_kind,
            spec.amplitude,
            spec.forcing_period_myr,
        )
        if key not in unique_keys:
            unique_keys.append(key)
            durations[key] = spec.duration_myr

    unforced_keys = [k for k in unique_keys if k[0] == "fixed" and k[1] != "forcing"]
    cache = _run_fixed_unforced(unforced_keys, pot, settings.fixed, settings.window_n_v)

    tasks: list[tuple[ConfigKey, Grid, int, float, int]] = []
    for key in unique_keys:
        if key in cache:
            continue
        if quick and key[0] == "self_gravity" and key[1] not in ("steady", "breathing"):
            continue
        grid = settings.forced if key[0] == "fixed" else settings.self_gravity
        grid = replace(grid, t_max=min(grid.t_max, durations[key]))
        tasks.append(
            (
                key,
                grid,
                settings.n_particles,
                settings.table_spacing_pc,
                settings.window_n_v,
            )
        )

    if tasks:
        max_workers = min(4, available_cpus(), len(tasks))
        with ProcessPoolExecutor(max_workers=max_workers) as pool:
            for key, output in pool.map(_run_parallel_worker, tasks):
                cache[key] = output
    return cache


def extract_records(
    train_specs: list[Stage1RunSpec],
    cache: dict[ConfigKey, ConfigOutput],
) -> tuple[list[dict[str, float | str]], dict[float, float]]:
    """Compute Jeans estimates, differences and breathing gradients from snapshots."""
    z_arr = np.asarray(STAGE1_HEIGHTS_PC, dtype=float)
    records: list[dict[str, float | str]] = []
    diseq_acc: dict[float, list[float]] = {sig: [] for sig in ALL_SIGMAS_KMS}

    for spec in train_specs:
        key: ConfigKey = (
            spec.gravity_model,
            spec.disturbance_kind,
            spec.amplitude,
            spec.forcing_period_myr,
        )
        if key not in cache:
            continue
        snaps_map, times, truth, signals = cache[key]
        cold, hot = spec.pair_sigmas_kms
        # With no disturbance, the difference and the combined signal are not zero,
        # because cold stars sit lower in the window. Take that offset away.
        _, _, calm_truth, calm = cache[(spec.gravity_model, "steady", 0.0, None)]
        t400, t800 = _two_sided_avg(truth, STAGE1_HEIGHTS_PC)
        c400, c800 = _two_sided_avg(
            jeans_central(
                snaps_map[cold].f, snaps_map[cold].velocities, snaps_map[cold].dz
            ),
            STAGE1_HEIGHTS_PC,
        )
        h400, h800 = _two_sided_avg(
            jeans_central(
                snaps_map[hot].f, snaps_map[hot].velocities, snaps_map[hot].dz
            ),
            STAGE1_HEIGHTS_PC,
        )
        rc400, rc800 = _two_sided_avg(
            jeans_raw(
                snaps_map[cold].f, snaps_map[cold].velocities, snaps_map[cold].dz
            ),
            STAGE1_HEIGHTS_PC,
        )
        rh400, rh800 = _two_sided_avg(
            jeans_raw(snaps_map[hot].f, snaps_map[hot].velocities, snaps_map[hot].dz),
            STAGE1_HEIGHTS_PC,
        )
        nine400, nine800 = _baseline(
            {
                sigma: np.column_stack(
                    _two_sided_avg(
                        jeans_central(x.f, x.velocities, x.dz), STAGE1_HEIGHTS_PC
                    )
                )
                for sigma, x in snaps_map.items()
            }
        ).T
        raw_nine = _baseline(
            {
                sigma: np.column_stack(
                    _two_sided_avg(
                        jeans_raw(x.f, x.velocities, x.dz), STAGE1_HEIGHTS_PC
                    )
                )
                for sigma, x in snaps_map.items()
            }
        )
        population_errors = _population_errors(snaps_map, truth)
        # The field without the spiral's own force, which a steady-state
        # model may read as disequilibrium or as gravity. Other runs have no such force.
        smooth_truth = truth
        if spec.forcing_period_myr is not None:
            forcing = _make_forcing(
                spec.amplitude, spec.forcing_period_myr, DiscHaloPotential()
            )
            smooth_truth = truth - forcing_history(forcing, z_arr, times)
        smooth = np.column_stack(_two_sided_avg(smooth_truth, STAGE1_HEIGHTS_PC))
        window_errors = _window_errors(
            signals,
            calm,
            np.column_stack((t400, t800)),
            np.column_stack(_two_sided_avg(calm_truth, STAGE1_HEIGHTS_PC)),
            smooth,
            spec.pair_sigmas_kms,
        )
        nine_variance = _baseline(
            {sigma: signals[f"{int(sigma)}/jeans/variance"] for sigma in ALL_SIGMAS_KMS}
        )
        grads = _measure_gradients(snaps_map[cold], z_arr)
        valid_t = times >= 100.0
        if spec.disturbance_kind != "steady" and np.any(valid_t):
            diseq_acc[cold].extend(
                np.abs((c400[valid_t] - t400[valid_t]) / t400[valid_t]).tolist()
            )
            diseq_acc[hot].extend(
                np.abs((h400[valid_t] - t400[valid_t]) / t400[valid_t]).tolist()
            )

        for i in np.flatnonzero(valid_t):
            for i_height, (h_lbl, t_h, c_h, h_h, rc_h, rh_h, nine_h) in enumerate(
                (
                    ("400", t400[i], c400[i], h400[i], rc400[i], rh400[i], nine400[i]),
                    ("800", t800[i], c800[i], h800[i], rc800[i], rh800[i], nine800[i]),
                )
            ):
                label = _pair_label(spec.pair_sigmas_kms)
                predictors: dict[str, float | str] = {}
                for name in PREDICTORS:
                    column = f"{label}/{name}"
                    value = signals[column][i, i_height] - calm[column][0, i_height]
                    variance = signals[f"{column}/variance"][i, i_height]
                    predictors[f"window_{name}"] = float(value / t_h)
                    predictors[f"window_{name}_error"] = float(
                        math.sqrt(variance / DECISION_STARS) / abs(t_h)
                    )
                err_c = abs(float((c_h - t_h) / t_h))
                err_h = abs(float((h_h - t_h) / t_h))
                records.append(
                    {
                        "gravity": spec.gravity_model,
                        "kind": spec.disturbance_kind,
                        "pair": f"{int(cold)}v{int(hot)}",
                        "height_pc": h_lbl,
                        "time_myr": float(times[i]),
                        "grad_kms_kpc": abs(float(grads[i])),
                        "diff_jeans_central": abs(float((c_h - h_h) / t_h)),
                        "diff_jeans_raw": abs(float((rc_h - rh_h) / t_h)),
                        "err_cold": err_c,
                        "err_hot": err_h,
                        "disturbance": "/".join(str(part) for part in key),
                        "signed_difference": float((c_h - h_h) / t_h),
                        "signed_err_model9": float((nine_h - t_h) / t_h),
                        "signed_difference_raw": float((rc_h - rh_h) / t_h),
                        "signed_err_model9_raw": float(
                            (raw_nine[i, i_height] - t_h) / t_h
                        ),
                        "signed_difference_smooth": float(
                            (c_h - h_h) / smooth[i, i_height]
                        ),
                        "signed_err_model9_smooth": float(
                            (nine_h - smooth[i, i_height]) / smooth[i, i_height]
                        ),
                        **{
                            name: float(values[i, i_height])
                            for name, values in (
                                population_errors | window_errors
                            ).items()
                        },
                        **predictors,
                        # For docs/methods/dark-matter-error.md. The pull is that
                        # towards the plane, averaged over the two sides.
                        "true_pull_kms_myr": float(-t_h / KMS_TO_PC_PER_MYR),
                        "window_model9_error": float(
                            math.sqrt(nine_variance[i, i_height] / DECISION_STARS)
                            / abs(t_h)
                        ),
                    }
                )

    diseq_by_sigma = {
        sig: float(np.sqrt(np.mean(np.square(vals)))) if vals else 0.0
        for sig, vals in diseq_acc.items()
    }
    return records, diseq_by_sigma


LATE_SELF_GRAVITY_MYR = 1200.0
"""Self-gravity misses the limit on numerical error from this time."""


def without_late_self_gravity(
    records: list[dict[str, float | str]],
) -> list[dict[str, float | str]]:
    """Leave out self-gravity records from 1,200 Myr.

    The decision to run self-gravity past its limit on numerical error asks for the
    Stage 1 rules to be applied with and without them. See
    docs/methods/stage1-design.md.
    """
    return [
        r
        for r in records
        if r["gravity"] != "self_gravity"
        or float(r["time_myr"]) < LATE_SELF_GRAVITY_MYR
    ]


def _summarise_gradient_bins(
    grads_all: NDArray[np.float64],
    err_cold: NDArray[np.float64],
    err_hot: NDArray[np.float64],
) -> list[dict[str, object]]:
    """Count high-error cases and expected Wilson CI width per gradient bin."""
    summary: list[dict[str, object]] = []
    for label, lo, hi in GRAD_BINS:
        mask = (grads_all >= lo) & (grads_all < hi)
        n_high_cold = int(np.count_nonzero(mask & (err_cold > 0.10)))
        n_high_hot = int(np.count_nonzero(mask & (err_hot > 0.10)))
        if n_high_cold > 0:
            w_lo, w_hi = wilson_interval(round(0.8 * n_high_cold), n_high_cold)
            width = w_hi - w_lo
        else:
            width = 1.0
        summary.append(
            {
                "bin": label,
                "n_cases": int(np.count_nonzero(mask)),
                "n_high_cold_10pct": n_high_cold,
                "n_high_hot_10pct": n_high_hot,
                "wilson_width_if_80pct": width,
            }
        )
    return summary


def _summarise_steady_fpr(steady_ind: NDArray[np.float64]) -> list[dict[str, object]]:
    """Compute steady-state FPR across matched star counts."""
    rows: list[dict[str, object]] = []
    for n_stars in NOISE_COUNTS:
        noise_se = 0.0 if n_stars is None else 0.04 * math.sqrt(10_000.0 / n_stars)
        for thr in (0.02, 0.03, 0.05, 0.10):
            if noise_se == 0.0:
                fpr = float(np.mean(steady_ind > thr))
            else:
                fpr = float(2.0 * (1.0 - norm.cdf(thr / noise_se)))
            rows.append(
                {
                    "n_stars": "inf" if n_stars is None else n_stars,
                    "threshold": thr,
                    "steady_fpr": fpr,
                }
            )
    return rows


def _model8_benchmark(
    pot: DiscHaloPotential,
    quick: bool,
) -> list[dict[str, object]]:
    """Evaluate Model 8 (velocity test) on representative fixed-potential kicks."""
    heights_win = np.linspace(300.0, 500.0, 5)
    v_grid = np.linspace(-180.0, 180.0, 241)
    zz, vv = np.meshgrid(heights_win, v_grid, indexing="ij")
    times = (200.0,) if quick else (140.0, 220.0, 360.0)
    kicks = (
        ("steady", no_kick),
        ("uniform_4", uniform_kick(4.0)),
        ("breathing_3", breathing_kick(3.0)),
        ("mixed_4", mixed_kick(4.0)),
    )
    pull_400 = float(-pot.acceleration(400.0)) / KMS_TO_PC_PER_MYR
    rows: list[dict[str, object]] = []
    for k_name, kick in kicks:
        for t_myr in times:
            n_steps = max(1, round(t_myr / 1.0))
            step_dt = t_myr / n_steps
            z0, v0 = leapfrog(zz, vv, pot, -step_dt, n_steps) if t_myr > 0 else (zz, vv)
            for sig in (12.0, 25.0):
                dens = isothermal(z0, v0 - kick(z0), sig, pot)
                vt = expected_velocity_test(dens, heights_win, v_grid, n_stars=350_000)
                se_350k = vt.signal_error / KMS_TO_PC_PER_MYR / pull_400
                rows.append(
                    {
                        "kick": k_name,
                        "time_myr": t_myr,
                        "sigma_kms": sig,
                        "signal_frac": abs(vt.signal) / KMS_TO_PC_PER_MYR / pull_400,
                        "se_350k_frac": se_350k,
                        "se_35k_frac": se_350k * math.sqrt(10.0),
                        "se_2p5k_frac": se_350k * math.sqrt(140.0),
                        "jeans_err_frac": abs(vt.jeans / KMS_TO_PC_PER_MYR + pull_400)
                        / pull_400,
                    }
                )
    return rows


def _selection_sensitivity(
    diseq_by_sigma: dict[float, float],
) -> list[dict[str, object]]:
    """Run Model 3/9 baseline selection sensitivity across tilt and selection."""
    rows: list[dict[str, object]] = []
    for tilt_frac in (0.0, 0.1, 0.3, 0.5):
        for sel_slope in (0.0, 0.02, 0.05):
            budgets = [
                population_error_budget(
                    sigma_kms=sig,
                    disequilibrium_rms=diseq_by_sigma[sig],
                    z_pc=400.0,
                    n_stars=35_000,
                    selection_slope_per_10kms=sel_slope,
                    tilt_fraction=tilt_frac,
                )
                for sig in ALL_SIGMAS_KMS
            ]
            chosen = choose_baseline_population(budgets)
            rows.append(
                {
                    "tilt_fraction": tilt_frac,
                    "selection_slope_per_10kms": sel_slope,
                    "chosen_sigma_kms": chosen.sigma_kms,
                    "chosen_total_rms": chosen.total_rms,
                    "ref_25_total_rms": next(
                        b.total_rms for b in budgets if b.sigma_kms == 25.0
                    ),
                }
            )
    return rows


# Low-alpha stars outside the development slice at 800 pc, scaled by longitude.
CHOICE_STARS: dict[float, int] = {400.0: DECISION_STARS, 800.0: 29_000}


def population_choice(
    errors: dict[str, dict[str, dict[str, dict[str, float | int]]]],
) -> list[dict[str, object]]:
    """Apply the approved selection rule at each height, for models 3 and 9.

    ``errors`` is the output of ``population_scores`` for training runs. Model 3
    uses one side of the plane, so it has half of the stars. The assumptions on
    tilt and selection are those approved at 400 pc.
    """
    pot = DiscHaloPotential()
    rows: list[dict[str, object]] = []
    for height, stars in CHOICE_STARS.items():
        pull = abs(float(pot.acceleration(height))) / KMS_TO_PC_PER_MYR
        for model, side, share in (("9", "two_sided", 1), ("3", "one_sided", 2)):
            budgets = [
                population_error_budget(
                    sigma_kms=sigma,
                    disequilibrium_rms=float(
                        errors[str(int(sigma))][str(int(height))]["all"][f"{side}_rms"]
                    ),
                    z_pc=height,
                    n_stars=stars // share,
                    selection_slope_per_10kms=0.02,
                    tilt_fraction=0.30,
                    true_pull_kms_myr=pull,
                )
                for sigma in ALL_SIGMAS_KMS
            ]
            rows.append(
                {
                    "model": model,
                    "height_pc": height,
                    "n_stars": stars // share,
                    "chosen_sigma_kms": choose_baseline_population(budgets).sigma_kms,
                    "total_rms": {str(int(b.sigma_kms)): b.total_rms for b in budgets},
                }
            )
    return rows


def _safe_auc(ind: NDArray[np.float64], mask: NDArray[np.bool_]) -> float:
    """Return ROC AUC or NaN if only one class is present."""
    if np.any(mask) and not np.all(mask):
        return roc_curve_and_auc(ind, mask)[2]
    return math.nan


def _decision_cases(
    records: list[dict[str, float | str]], pair: str
) -> list[dict[str, float | str]]:
    """Select the disturbed cases of one pair that the decision rules score."""
    return [
        r
        for r in records
        if r["pair"] == pair
        and r["kind"] != "steady"
        and float(r["grad_kms_kpc"]) <= MAX_MILKY_WAY_GRADIENT
    ]


def _column(records: list[dict[str, float | str]], name: str) -> NDArray[np.float64]:
    """Return one numerical field of every record."""
    return np.array([float(r[name]) for r in records])


def model8_scores(
    records: list[dict[str, float | str]],
) -> dict[str, dict[str, object]]:
    """Compare the population difference with model 8, at the same star number.

    The cases are those of the detection rule. Positives have a model 9 error above
    ``ERROR_CUTOFF``, and negatives are the other disturbed cases. Noise is that of
    ``DECISION_STARS`` stars at each height. In 1D this is a benchmark, not a gate.
    """
    out: dict[str, dict[str, object]] = {}
    for pair in sorted({str(r["pair"]) for r in records}):
        rows = _decision_cases(records, pair)
        high = np.abs(_column(rows, "signed_err_model9")) > ERROR_CUTOFF
        if not np.any(high) or np.all(high):
            out[pair] = {"n_cases": len(rows), "n_high": int(high.sum())}
            continue
        scores = {
            name: noisy_score(
                _column(rows, f"window_{name}"),
                _column(rows, f"window_{name}_error"),
                high,
            )
            for name in PREDICTORS
        }
        out[pair] = {
            "n_stars": DECISION_STARS,
            "n_cases": len(rows),
            "n_high": int(high.sum()),
            "scores": {name: asdict(score) for name, score in scores.items()},
            "difference_beats_model8": beats_model8(
                scores["difference"], [scores[name] for name in MODEL8_VERSIONS]
            ),
        }
    return out


def envelope_scores(
    records: list[dict[str, float | str]],
) -> dict[str, dict[str, object]]:
    """Report the error left when each pair agrees, by kind of disturbance.

    The cases are those of the detection rule. Errors are those of model 9 and of
    the cold and hot populations.
    """
    out: dict[str, dict[str, object]] = {}
    for pair in sorted({str(r["pair"]) for r in records}):
        cases = _decision_cases(records, pair)
        out[pair] = {}
        for kind in ("all", *sorted({str(r["kind"]) for r in cases})):
            rows = [r for r in cases if kind in ("all", r["kind"])]
            out[pair][kind] = {
                name: [
                    # None rather than NaN, which is not valid JSON.
                    {
                        key: None if math.isnan(value) else value
                        for key, value in asdict(row).items()
                    }
                    for row in conditional_upper_envelope(
                        np.abs(_column(rows, "signed_difference")),
                        np.abs(_column(rows, column)),
                        ENVELOPE_CAPS,
                    )
                ]
                for name, column in (
                    ("model9", "signed_err_model9"),
                    ("cold", "err_cold"),
                    ("hot", "err_hot"),
                )
            }
    return out


def window_envelope_scores(records: Records) -> dict[str, dict[str, object]]:
    """Report the error left when the windowed estimates of each pair agree.

    This is the form to use on real stars. The difference has the sampling noise
    of each total in ``ENVELOPE_STARS``, or none. The errors are those from
    disequilibrium only, without noise. Cases are those of the detection rule.
    Keys are the pair, the number of stars, the group of cases and the population.
    """
    out: dict[str, dict[str, object]] = {}
    scales = {
        "no_noise": 0.0,
        **{str(n): math.sqrt(DECISION_STARS / n) for n in ENVELOPE_STARS},
    }
    for pair in sorted({str(r["pair"]) for r in records}):
        cases = _decision_cases(records, pair)
        cold, hot = pair.split("v")
        groups = {"all": cases}
        for key in ("kind", "height_pc"):
            for value in sorted({str(r[key]) for r in cases}):
                groups[value] = [r for r in cases if r[key] == value]
        out[pair] = {
            label: {
                group: {
                    "n_cases": len(rows),
                    "median_noise": float(
                        scale * np.median(_column(rows, "window_difference_error"))
                    ),
                    **{
                        population: [
                            asdict(row)
                            for row in noisy_upper_envelope(
                                _column(rows, "window_difference"),
                                scale * _column(rows, "window_difference_error"),
                                np.abs(_column(rows, f"window_err_{name}")),
                                ENVELOPE_CAPS,
                            )
                        ]
                        for population, name in (
                            ("model9", "model9"),
                            ("cold", cold),
                            ("hot", hot),
                        )
                    },
                }
                for group, rows in groups.items()
            }
            for label, scale in scales.items()
        }
    return out


def _noisy_error_reduction(
    signal: NDArray[np.float64],
    error: NDArray[np.float64],
    noise: NDArray[np.float64],
    coefficient: float,
) -> float:
    """Return the expected error reduction with sampling noise in the signal."""
    residual = np.mean((error - coefficient * signal) ** 2 + (coefficient * noise) ** 2)
    return 1.0 - math.sqrt(float(residual) / float(np.mean(error**2)))


def _reduction_by_kind(
    rows: Records,
    signal: NDArray[np.float64],
    error: NDArray[np.float64],
    noise: NDArray[np.float64],
    coefficient: float,
) -> dict[str, dict[str, float | int]]:
    """Report the error reduction of each kind of disturbance, with one factor."""
    kinds = np.array([str(r["kind"]) for r in rows])
    out: dict[str, dict[str, float | int]] = {}
    for kind in sorted(set(kinds.tolist())):
        keep = kinds == kind
        out[kind] = {
            "n_cases": int(keep.sum()),
            "rms_error": float(np.sqrt(np.mean(error[keep] ** 2))),
            "error_reduction": error_reduction(signal[keep], error[keep], coefficient),
            "error_reduction_with_noise": _noisy_error_reduction(
                signal[keep], error[keep], noise[keep], coefficient
            ),
        }
    return out


def population_scores(
    records: Records,
) -> dict[str, dict[str, dict[str, dict[str, float | int]]]]:
    """Report the error of every single population, for models 3 and 9.

    Keys are the dispersion, the height and the kind of disturbance. Model 9 is a
    ``two_sided`` error. Model 3 is the error on one side, pooled over both. Cases
    are those of the primary pair in the detection rule.
    """
    cases = _decision_cases(records, _pair_label(PRIMARY_PAIR_KMS))
    kinds = ("all", *sorted({str(r["kind"]) for r in cases}))
    out: dict[str, dict[str, dict[str, dict[str, float | int]]]] = {}
    for sigma in ALL_SIGMAS_KMS:
        label = str(int(sigma))
        out[label] = {}
        for height in ("400", "800"):
            out[label][height] = {}
            for kind in kinds:
                rows = [
                    r
                    for r in cases
                    if r["height_pc"] == height and kind in ("all", r["kind"])
                ]
                errors = {side: _column(rows, f"err_{side}_{label}") for side in SIDES}
                errors["one_sided"] = np.concatenate([errors["north"], errors["south"]])
                row: dict[str, float | int] = {"n_cases": len(rows)}
                for name, values in errors.items():
                    row[f"{name}_rms"] = float(np.sqrt(np.mean(values**2)))
                    row[f"{name}_max"] = float(np.max(np.abs(values)))
                out[label][height][kind] = row
    return out


def gain_scores(
    records: Records, training: dict[str, dict[str, object]] | None = None
) -> dict[str, dict[str, object]]:
    """Compare the error recovered by the difference and by model 8.

    Every signal corrects model 9 with its own factor, fitted on training runs.
    ``training`` is this function's output for those runs. Leave it out to fit on
    ``records``. The error and all signals use the same window, and all signals
    use the same total number of stars.
    """
    out: dict[str, dict[str, object]] = {}
    for pair in sorted({str(r["pair"]) for r in records}):
        rows = _decision_cases(records, pair)
        err = _column(rows, "window_err_model9")
        factors: dict[str, float] = {}
        clean: dict[str, float] = {}
        noisy: dict[str, float] = {}
        for name in PREDICTORS:
            signal = _column(rows, f"window_{name}")
            if training is None:
                factors[name] = fit_correction(signal, err)
            else:
                fitted = training[pair]["coefficients"]
                if not isinstance(fitted, dict):
                    raise TypeError("coefficients must be a mapping.")
                factors[name] = float(fitted[name])
            clean[name] = error_reduction(signal, err, factors[name])
            noisy[name] = _noisy_error_reduction(
                signal, err, _column(rows, f"window_{name}_error"), factors[name]
            )
        out[pair] = {
            "coefficients": factors,
            "error_reduction": clean,
            "error_reduction_with_noise": noisy,
            "gain_over_model8": {
                name: clean["difference"] - clean[name] for name in MODEL8_VERSIONS
            },
            "gain_over_model8_with_noise": {
                name: noisy["difference"] - noisy[name] for name in MODEL8_VERSIONS
            },
        }
    return out


class Fields(NamedTuple):
    """Names of the record fields that each decision rule scores.

    The error-reduction rule uses windows. The detection rule uses estimates at a
    single height, with the threshold set by the noise in the window.
    """

    difference: str = "window_difference"
    error: str = "window_err_model9"
    flagged_difference: str = "signed_difference"
    flagged_error: str = "signed_err_model9"


def decision_scores(
    records: Records,
    coefficients: dict[str, float] | None = None,
    fields: Fields | None = None,
) -> dict[str, dict[str, object]]:
    """Score each population pair by the Stage 1 decision rules.

    The error is that of model 9, unless ``fields`` names others. Only the default
    fields give the decision. ``coefficients`` holds the correction factor of each
    pair fitted on training runs. Leave it out to fit on ``records``, which is right
    only for training runs.

    Differences and errors have no noise. The flagging threshold of each case is
    that of ``DECISION_STARS`` stars, from the standard error of the windowed
    difference. The error reduction with that noise is reported and not judged.
    """
    chosen = Fields() if fields is None else fields
    out: dict[str, dict[str, object]] = {}
    for pair in sorted({str(r["pair"]) for r in records}):
        rows = _decision_cases(records, pair)
        steady = [r for r in records if r["pair"] == pair and r["kind"] == "steady"]
        diff, err = _column(rows, chosen.difference), _column(rows, chosen.error)
        flagged = np.abs(_column(rows, chosen.flagged_difference))
        flagged_err = np.abs(_column(rows, chosen.flagged_error))
        coefficient = (
            fit_correction(diff, err) if coefficients is None else coefficients[pair]
        )
        reduction = error_reduction(diff, err, coefficient)
        noise = _column(rows, "window_difference_error")
        threshold = np.array([flag_threshold(float(x)) for x in noise])
        steady_noise = _column(steady, "window_difference_error")
        steady_threshold = np.array([flag_threshold(float(x)) for x in steady_noise])
        # The higher of the noise-free rate and the rate expected from star noise.
        steady_rate = max(
            float(np.mean(2.0 * norm.sf(steady_threshold / steady_noise))),
            float(
                np.mean(
                    np.abs(_column(steady, chosen.flagged_difference))
                    > steady_threshold
                )
            ),
        )
        bins: dict[str, object] = {}
        for label, lo, hi in (("all", 0.0, math.inf), *GRAD_BINS):
            grad = np.array([float(r["grad_kms_kpc"]) for r in rows])
            mask = (grad >= lo) & (grad < hi)
            if not np.any(mask):
                continue
            metrics = detection_metrics(
                flagged[mask] / threshold[mask],
                flagged_err[mask],
                1.0,
                ERROR_CUTOFF,
            )
            high = {
                str(r["disturbance"])
                for r, keep in zip(rows, mask, strict=True)
                if keep and abs(float(r[chosen.flagged_error])) > ERROR_CUTOFF
            }
            bins[label] = {
                "n_cases": int(mask.sum()),
                "n_high": metrics.n_high,
                "n_disturbances_high": len(high),
                # None rather than NaN, which is not valid JSON.
                "detection_rate": metrics.detection_rate if metrics.n_high else None,
                "detection_interval": [
                    metrics.detection_ci_low,
                    metrics.detection_ci_high,
                ],
                "disturbed_false_alarm_interval": [
                    metrics.fpr_ci_low,
                    metrics.fpr_ci_high,
                ],
                "disturbed_false_alarm_rate": (
                    metrics.false_positive_rate if metrics.n_low else None
                ),
                "max_abs_error": float(np.max(flagged_err[mask])),
                "verdict": detection_verdict(metrics, len(high), steady_rate),
            }
        out[pair] = {
            "primary": pair == _pair_label(PRIMARY_PAIR_KMS),
            "coefficient": coefficient,
            "error_reduction": reduction,
            "error_reduction_with_noise": _noisy_error_reduction(
                diff, err, noise, coefficient
            ),
            "error_reduction_by_kind": _reduction_by_kind(
                rows, diff, err, noise, coefficient
            ),
            "median_threshold": float(np.median(threshold)),
            "reduction_passes": reduction >= MIN_ERROR_REDUCTION,
            "steady_false_alarm_rate": steady_rate,
            "detection": bins,
        }
    return out


def decision_reports(
    records: Records, coefficients: dict[str, dict[str, float]] | None = None
) -> dict[str, dict[str, dict[str, object]]]:
    """Apply the decision rules, and repeat them for each comparison to report.

    Only ``decision`` is the Stage 1 decision. ``coefficients`` holds the factors
    fitted on training runs, by report and pair. The other reports are:

    * ``decision_without_late_self_gravity``: without those records
    * ``single_height``: both rules at a single height
    * ``in_window``: both rules in the window
    * ``single_19kms``: the error of the 19 km/s population at both heights, which
      was model 9 before the choice was made at each height
    * ``reference_25kms``: the error of the 25 km/s population
    * ``raw_form``: the ⟨v²⟩ form of the Jeans estimate
    * ``average_field``: compared with the field without the spiral's own force
    """
    reference = int(REFERENCE_SIGMA_KMS)
    point = Fields().flagged_difference, Fields().flagged_error
    window = Fields().difference, Fields().error
    chosen = {
        "decision": Fields(),
        "decision_without_late_self_gravity": Fields(),
        "single_height": Fields(*point, *point),
        "in_window": Fields(*window, *window),
        "single_19kms": Fields(error="window_err_19", flagged_error="err_two_sided_19"),
        "reference_25kms": Fields(
            error=f"window_err_{reference}",
            flagged_error=f"err_two_sided_{reference}",
        ),
        "raw_form": Fields(
            "window_difference_raw",
            "window_err_model9_raw",
            "signed_difference_raw",
            "signed_err_model9_raw",
        ),
        "average_field": Fields(
            "window_difference_smooth",
            "window_err_model9_smooth",
            "signed_difference_smooth",
            "signed_err_model9_smooth",
        ),
    }
    return {
        name: decision_scores(
            without_late_self_gravity(records)
            if name == "decision_without_late_self_gravity"
            else records,
            None if coefficients is None else coefficients[name],
            fields,
        )
        for name, fields in chosen.items()
    }


DECISION_REPORTS = (
    "decision",
    "decision_without_late_self_gravity",
    "single_height",
    "in_window",
    "single_19kms",
    "reference_25kms",
    "raw_form",
    "average_field",
)


def run_training_design(settings_name: str = "coarse") -> dict[str, object]:
    """Execute training-only 1D Stage 1 design runs and summarise metrics.

    ``settings_name`` is a key of ``SETTINGS``. It never changes which runs are made:
    they are always those of the training split.
    """
    quick = settings_name == "quick"
    all_specs = build_stage1_1d_design()
    train_specs = filter_runs_by_split(all_specs, "train")
    cache = run_configs(train_specs, SETTINGS[settings_name], quick=quick)
    records, diseq_by_sigma = extract_records(train_specs, cache)

    disturbed = [r for r in records if r["kind"] != "steady"]
    steady = [r for r in records if r["kind"] == "steady"]
    ind = np.array([float(r["diff_jeans_central"]) for r in disturbed])
    ind_raw = np.array([float(r["diff_jeans_raw"]) for r in disturbed])
    err_hot = np.array([float(r["err_hot"]) for r in disturbed])
    err_cold = np.array([float(r["err_cold"]) for r in disturbed])
    grads_all = np.array([float(r["grad_kms_kpc"]) for r in disturbed])
    steady_ind = np.array([float(r["diff_jeans_central"]) for r in steady])

    thresholds = (0.02, 0.03, 0.05, 0.08, 0.10)
    pot = DiscHaloPotential()

    return {
        "catalog_summary": {
            "total_specs": len(all_specs),
            "train_specs": len(train_specs),
            "held_out_specs_locked": len(all_specs) - len(train_specs),
            "n_disturbed_records": len(disturbed),
            "n_steady_records": len(steady),
            "max_steady_diff_jc": float(np.max(steady_ind)) if steady_ind.size else 0.0,
            "quick": quick,
        },
        **decision_reports(records),
        "population_errors": (errors := population_scores(records)),
        "population_choice": population_choice(errors),
        "gain_over_model8": gain_scores(records),
        "model8_comparison": model8_scores(records),
        "envelope": envelope_scores(records),
        "window_envelope": window_envelope_scores(records),
        "rms_ratio": {
            "vs_cold": rms_error_recovered(ind, err_cold),
            "vs_hot": rms_error_recovered(ind, err_hot),
            "raw_vs_cold": rms_error_recovered(ind_raw, err_cold),
        },
        "auc": {
            "cold_gt_10pct": _safe_auc(ind, err_cold > 0.10),
            "hot_gt_10pct": _safe_auc(ind, err_hot > 0.10),
        },
        "gradient_bins": _summarise_gradient_bins(grads_all, err_cold, err_hot),
        "detection_cold": [
            asdict(detection_metrics(ind, err_cold, thr, error_cutoff=0.10))
            for thr in thresholds
        ],
        "detection_hot": [
            asdict(detection_metrics(ind, err_hot, thr, error_cutoff=0.10))
            for thr in thresholds
        ],
        "steady_state_fpr": _summarise_steady_fpr(steady_ind),
        "upper_envelope_cold": [
            asdict(row)
            for row in conditional_upper_envelope(
                ind, err_cold, (0.02, 0.05, 0.10, 0.15)
            )
        ],
        "upper_envelope_hot": [
            asdict(row)
            for row in conditional_upper_envelope(
                ind, err_hot, (0.02, 0.05, 0.10, 0.15)
            )
        ],
        "model8_benchmark": _model8_benchmark(pot, quick),
        "disequilibrium_rms_400pc_by_sigma": diseq_by_sigma,
        "selection_sensitivity": _selection_sensitivity(diseq_by_sigma),
        "records": records,
    }


def _print_summary(result: dict[str, object]) -> None:
    """Print key training-only Stage 1 calibration tables."""
    cat = result["catalog_summary"]
    rms_rec = result["rms_ratio"]
    auc = result["auc"]
    if (
        not isinstance(cat, dict)
        or not isinstance(rms_rec, dict)
        or not isinstance(auc, dict)
    ):
        raise TypeError("Unexpected summary structure.")
    print(
        f"Catalog: total={cat['total_specs']} train={cat['train_specs']} "
        f"held_out_locked={cat['held_out_specs_locked']}"
    )
    print(
        f"Records: disturbed={cat['n_disturbed_records']} "
        f"steady={cat['n_steady_records']} "
        f"max_steady_diff={100 * float(cat['max_steady_diff_jc']):.3f}%"
    )
    print(
        f"RMS(d)/RMS(e): vs_cold={float(rms_rec['vs_cold']):.3f} "
        f"vs_hot={float(rms_rec['vs_hot']):.3f} "
        f"raw_vs_cold={float(rms_rec['raw_vs_cold']):.3f}"
    )
    print(
        f"ROC AUC (|e|>10%): cold={float(auc['cold_gt_10pct']):.3f} "
        f"hot={float(auc['hot_gt_10pct']):.3f}"
    )

    print("\nDecision rules, against model 9:")
    print(json.dumps(result["decision"], indent=1))

    print("\nPopulation difference and model 8, with the same number of stars:")
    print(json.dumps(result["model8_comparison"], indent=1))

    gbins = result["gradient_bins"]
    if isinstance(gbins, list):
        print("\nBreathing-gradient bins (train only):")
        for row in gbins:
            print(
                f"  {row['bin']:<8} n={row['n_cases']:4d} "
                f"n_high_cold={row['n_high_cold_10pct']:4d} "
                f"n_high_hot={row['n_high_hot_10pct']:4d} "
                f"wilson_w(80%)={row['wilson_width_if_80pct']:.3f}"
            )

    det_c = result["detection_cold"]
    if isinstance(det_c, list):
        print("\nDetection vs cold |e|>10% (disturbed-but-accurate FPR):")
        for row in det_c:
            print(
                f"  thr={100 * row['threshold']:4.0f}% "
                f"det={100 * row['detection_rate']:5.1f}% "
                f"disturbed_fpr={100 * row['false_positive_rate']:5.1f}%"
            )

    env_c = result["upper_envelope_cold"]
    if isinstance(env_c, list):
        print("\nConditional upper envelope vs cold |e|:")
        for row in env_c:
            print(
                f"  X<={100 * row['indicator_cap']:4.0f}% "
                f"n={row['n_below']:4d} "
                f"Y90={100 * row['p90_error']:5.1f}% "
                f"Y95={100 * row['p95_error']:5.1f}% "
                f"Ymax={100 * row['max_error']:5.1f}%"
            )


def main() -> None:
    """Run training-only Stage 1 design checks and write JSON output."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=OUTPUT_DIR,
        help="Directory for output JSON.",
    )
    parser.add_argument(
        "--settings",
        choices=tuple(SETTINGS),
        default="coarse",
        help="Numerical settings. quick also runs a reduced subset, as a smoke test.",
    )
    args = parser.parse_args()

    result = run_training_design(args.settings)
    payload = {
        **result,
        "provenance": run_metadata(
            parameters={
                "split": "train",
                "settings_name": args.settings,
                "settings": asdict(SETTINGS[args.settings]),
            },
            seed=1000,
        ),
    }
    args.output_dir.mkdir(parents=True, exist_ok=True)
    out_path = args.output_dir / training_file(args.settings)
    out_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    _print_summary(result)
    print(f"Wrote {out_path}")


if __name__ == "__main__":
    main()
