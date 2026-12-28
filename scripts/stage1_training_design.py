"""Run training-only 1D Stage 1 simulations to calibrate thresholds and design.

Executes ONLY the ``split == "train"`` runs from
``dualgrav.calibration.build_stage1_1d_design``. Held-out runs are intentionally
inaccessible from this script (no ``--held-out`` flag exists) until human
sign-off on #89, #94 and #122 and a Zenodo v0.2.0 tag.
"""

import argparse
import json
import math
import os
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict, dataclass, replace
from pathlib import Path

import numpy as np
from numpy.typing import NDArray
from scipy.stats import norm

from dualgrav.calibration import (
    DECISION_STARS,
    ERROR_CUTOFF,
    FLAG_THRESHOLD,
    MAX_MILKY_WAY_GRADIENT,
    MIN_ERROR_REDUCTION,
    MODEL9_SIGMA_KMS,
    PRIMARY_PAIR_KMS,
    STAGE1_HEIGHTS_PC,
    STRESS_DURATION_MYR,
    Stage1RunSpec,
    breathing_gradient_kms_kpc,
    build_stage1_1d_design,
    build_stage1_stress_design,
    choose_baseline_population,
    conditional_upper_envelope,
    detection_metrics,
    detection_verdict,
    error_reduction,
    filter_runs_by_split,
    fit_correction,
    population_error_budget,
    rms_error_recovered,
    roc_curve_and_auc,
    wilson_interval,
)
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
    simulate_self_gravitating,
)
from dualgrav.simulation import Grid, Snapshots, forcing_history
from dualgrav.units import KMS_TO_PC_PER_MYR
from dualgrav.velocitytest import expected_velocity_test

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
ConfigOutput = tuple[dict[float, Snapshots], NDArray[np.float64], NDArray[np.float64]]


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


def _run_fixed_unforced(
    keys: list[ConfigKey],
    pot: DiscHaloPotential,
    grid: Grid,
) -> dict[ConfigKey, ConfigOutput]:
    """Trace unforced fixed-potential orbits once and reuse for all kicks/σ."""
    z_start, v_start = _fixed_start_grid(STAGE1_HEIGHTS_PC, grid)
    every = round(grid.t_output / grid.dt)
    n_outputs = round(grid.t_max / grid.t_output)
    traced = list(trace_back(z_start, v_start, pot, grid.dt, every, n_outputs))
    z0_all = np.array([z for z, _ in traced])
    v0_all = np.array([v for _, v in traced])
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
        out[key] = (snaps, times, truth)
    return out


def _run_parallel_worker(
    task: tuple[ConfigKey, Grid, int, float],
) -> tuple[ConfigKey, ConfigOutput]:
    """Run one forced fixed-potential or self-gravity config in a worker."""
    key, grid, n_particles, spacing = task
    gravity, kind, amp, period = key
    pot = DiscHaloPotential()
    z_arr = np.asarray(STAGE1_HEIGHTS_PC, dtype=float)

    if gravity == "fixed":
        assert_period = period if period is not None else 300.0
        forcing = _make_forcing(amp, assert_period, pot)
        every = round(grid.t_output / grid.dt)
        n_outputs = round(grid.t_max / grid.t_output)
        times = np.arange(n_outputs + 1, dtype=float) * grid.t_output
        z_start, v_start = _fixed_start_grid(STAGE1_HEIGHTS_PC, grid)

        def total_accel(z: NDArray[np.float64], step: int) -> NDArray[np.float64]:
            return pot.acceleration(z) + forcing(z, step * grid.dt)

        z0_all = np.empty((n_outputs + 1, *z_start.shape))
        v0_all = np.empty((n_outputs + 1, *v_start.shape))
        for output in range(n_outputs + 1):
            z0_all[output], v0_all[output] = trace_back_changing(
                z_start, v_start, total_accel, grid.dt, output * every
            )
        snaps = {
            sig: Snapshots(
                isothermal(z0_all, v0_all, sig, pot),
                times,
                z_arr,
                grid.velocities,
                grid.dz,
            )
            for sig in ALL_SIGMAS_KMS
        }
        truth = pot.acceleration(z_arr)[None, :] + forcing_history(
            forcing, z_arr, times
        )
        return key, (snaps, times, truth)

    disc = SelfGravitatingDisc(
        sigmas_kms=(12.0, 25.0),
        surface_densities=(26.5, 26.5),
        tracer_sigmas_kms=(16.0, 19.0, 21.0, 37.0),
    )
    kick = _make_kick(kind, amp)
    forcing_sg = _make_forcing(amp, period, pot) if period is not None else None
    table = Table(z_max=8500.0, n_z=round(17_000.0 / spacing) + 1)
    res = simulate_self_gravitating(
        disc, kick, STAGE1_HEIGHTS_PC, grid, table, n_particles, forcing_sg
    )
    return key, (res.snapshots, res.snapshots[12.0].times, res.true_acceleration)


@dataclass(frozen=True)
class RunSettings:
    """Numerical settings for the three kinds of run."""

    fixed: Grid
    forced: Grid
    self_gravity: Grid
    n_particles: int
    table_spacing_pc: float = 10.0


# Coarse and fast, for exploring the design. Forced runs near 110 Myr need the finer
# time and velocity steps.
TRAINING_SETTINGS = RunSettings(
    fixed=Grid(n_v=601, dt=1.0, t_max=1500.0, t_output=20.0),
    forced=Grid(n_v=1201, dt=0.5, t_max=1500.0, t_output=50.0),
    self_gravity=Grid(n_v=481, dt=1.0, t_max=1500.0, t_output=50.0),
    n_particles=25_000,
)
# For both halves of the stress test. The stronger force speeds stars up, so the
# velocity grid is wider. scripts/stage1_forcing_convergence.py checks the accuracy.
STRESS_SETTINGS = replace(
    TRAINING_SETTINGS,
    forced=Grid(
        v_max=360.0, n_v=3601, dz=0.5, dt=0.5, t_max=STRESS_DURATION_MYR, t_output=20.0
    ),
)
QUICK_SETTINGS = RunSettings(
    fixed=Grid(n_v=481, dt=2.0, t_max=600.0, t_output=40.0),
    forced=Grid(n_v=481, dt=2.0, t_max=600.0, t_output=50.0),
    self_gravity=Grid(n_v=481, dt=2.0, t_max=200.0, t_output=40.0),
    n_particles=15_000,
)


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
    cache = _run_fixed_unforced(unforced_keys, pot, settings.fixed)

    tasks: list[tuple[ConfigKey, Grid, int, float]] = []
    for key in unique_keys:
        if key in cache:
            continue
        if quick and key[0] == "self_gravity" and key[1] not in ("steady", "breathing"):
            continue
        grid = settings.forced if key[0] == "fixed" else settings.self_gravity
        grid = replace(grid, t_max=min(grid.t_max, durations[key]))
        tasks.append((key, grid, settings.n_particles, settings.table_spacing_pc))

    if tasks:
        max_workers = min(4, os.cpu_count() or 1, len(tasks))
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
        snaps_map, times, truth = cache[key]
        cold, hot = spec.pair_sigmas_kms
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
        nine400, nine800 = _two_sided_avg(
            jeans_central(
                snaps_map[MODEL9_SIGMA_KMS].f,
                snaps_map[MODEL9_SIGMA_KMS].velocities,
                snaps_map[MODEL9_SIGMA_KMS].dz,
            ),
            STAGE1_HEIGHTS_PC,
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
            for h_lbl, t_h, c_h, h_h, rc_h, rh_h, nine_h in (
                ("400", t400[i], c400[i], h400[i], rc400[i], rh400[i], nine400[i]),
                ("800", t800[i], c800[i], h800[i], rc800[i], rh800[i], nine800[i]),
            ):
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


def _safe_auc(ind: NDArray[np.float64], mask: NDArray[np.bool_]) -> float:
    """Return ROC AUC or NaN if only one class is present."""
    if np.any(mask) and not np.all(mask):
        return roc_curve_and_auc(ind, mask)[2]
    return math.nan


def decision_scores(
    records: list[dict[str, float | str]],
    coefficients: dict[str, float] | None = None,
) -> dict[str, dict[str, object]]:
    """Score each population pair by the proposed Stage 1 decision rules.

    The error is that of model 9. ``coefficients`` holds the correction factor
    of each pair fitted on training runs. Leave it out to fit on ``records``,
    which is right only for training runs.
    """
    noise_se = 0.04 * math.sqrt(10_000.0 / DECISION_STARS)
    steady_noise_rate = float(2.0 * norm.sf(FLAG_THRESHOLD / noise_se))
    out: dict[str, dict[str, object]] = {}
    for pair in sorted({str(r["pair"]) for r in records}):
        rows = [
            r
            for r in records
            if r["pair"] == pair
            and r["kind"] != "steady"
            and float(r["grad_kms_kpc"]) <= MAX_MILKY_WAY_GRADIENT
        ]
        steady = [r for r in records if r["pair"] == pair and r["kind"] == "steady"]
        diff = np.array([float(r["signed_difference"]) for r in rows])
        err = np.array([float(r["signed_err_model9"]) for r in rows])
        coefficient = (
            fit_correction(diff, err) if coefficients is None else coefficients[pair]
        )
        reduction = error_reduction(diff, err, coefficient)
        # The higher of the noise-free rate and the rate expected from star noise.
        steady_rate = max(
            steady_noise_rate,
            float(
                np.mean(
                    [float(r["diff_jeans_central"]) > FLAG_THRESHOLD for r in steady]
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
                np.abs(diff[mask]), np.abs(err[mask]), FLAG_THRESHOLD, ERROR_CUTOFF
            )
            high = {
                str(r["disturbance"])
                for r, keep in zip(rows, mask, strict=True)
                if keep and abs(float(r["signed_err_model9"])) > ERROR_CUTOFF
            }
            bins[label] = {
                "n_cases": int(mask.sum()),
                "n_high": metrics.n_high,
                "n_disturbances_high": len(high),
                # None rather than NaN, which is not valid JSON.
                "detection_rate": metrics.detection_rate if metrics.n_high else None,
                "disturbed_false_alarm_rate": (
                    metrics.false_positive_rate if metrics.n_low else None
                ),
                "max_abs_error": float(np.max(np.abs(err[mask]))),
                "verdict": detection_verdict(metrics, len(high), steady_rate),
            }
        out[pair] = {
            "primary": pair == "v".join(str(int(s)) for s in PRIMARY_PAIR_KMS),
            "coefficient": coefficient,
            "error_reduction": reduction,
            "reduction_passes": reduction >= MIN_ERROR_REDUCTION,
            "steady_false_alarm_rate": steady_rate,
            "detection": bins,
        }
    return out


def stress_scores(
    records: list[dict[str, float | str]], coefficients: dict[str, float]
) -> dict[str, dict[str, object]]:
    """Describe the stress test, using correction factors from the main training runs.

    There is no verdict, because the stress test is not part of the Stage 1 decision.
    """
    out: dict[str, dict[str, object]] = {}
    for pair, row in decision_scores(records, coefficients).items():
        bins = row["detection"]
        if not isinstance(bins, dict):
            raise TypeError("Unexpected score structure.")
        out[pair] = {
            "coefficient": row["coefficient"],
            "error_reduction": row["error_reduction"],
            "n_cases_above_gradient_limit": sum(
                r["pair"] == pair and float(r["grad_kms_kpc"]) > MAX_MILKY_WAY_GRADIENT
                for r in records
            ),
            "detection": {
                label: {k: v for k, v in scores.items() if k != "verdict"}
                for label, scores in bins.items()
            },
        }
    return out


def fitted_coefficients(decision: dict[str, dict[str, object]]) -> dict[str, float]:
    """Return the correction factor of each pair."""
    return {pair: float(str(row["coefficient"])) for pair, row in decision.items()}


def _training_stress(decision: dict[str, dict[str, object]]) -> dict[str, object]:
    """Run the training half of the stress test."""
    specs = filter_runs_by_split(build_stage1_stress_design(), "train")
    records, _ = extract_records(specs, run_configs(specs, STRESS_SETTINGS))
    return dict(stress_scores(records, fitted_coefficients(decision)))


def run_training_design(quick: bool = False) -> dict[str, object]:
    """Execute training-only 1D Stage 1 design runs and summarise metrics."""
    all_specs = build_stage1_1d_design()
    train_specs = filter_runs_by_split(all_specs, "train")
    settings = QUICK_SETTINGS if quick else TRAINING_SETTINGS
    cache = run_configs(train_specs, settings, quick=quick)
    records, diseq_by_sigma = extract_records(train_specs, cache)

    disturbed = [r for r in records if r["kind"] != "steady"]
    steady = [r for r in records if r["kind"] == "steady"]
    ind = np.array([float(r["diff_jeans_central"]) for r in disturbed])
    ind_raw = np.array([float(r["diff_jeans_raw"]) for r in disturbed])
    err_hot = np.array([float(r["err_hot"]) for r in disturbed])
    err_cold = np.array([float(r["err_cold"]) for r in disturbed])
    grads_all = np.array([float(r["grad_kms_kpc"]) for r in disturbed])
    steady_ind = np.array([float(r["diff_jeans_central"]) for r in steady])

    decision = decision_scores(records)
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
        "decision": decision,
        "stress_test": {} if quick else _training_stress(decision),
        "decision_without_late_self_gravity": decision_scores(
            without_late_self_gravity(records)
        ),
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

    print("\nProposed decision rules, against model 9:")
    print(json.dumps(result["decision"], indent=1))

    print("\nSpiral-force stress test, not part of the decision:")
    print(json.dumps(result["stress_test"], indent=1))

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
        default=Path("results/stage1_training_design"),
        help="Directory for output JSON.",
    )
    parser.add_argument(
        "--quick",
        action="store_true",
        help="Run a reduced subset for a fast smoke test.",
    )
    args = parser.parse_args()

    result = run_training_design(quick=args.quick)
    payload = {
        **result,
        "provenance": run_metadata(
            parameters={"quick": args.quick, "split": "train"},
            seed=1000,
        ),
    }
    args.output_dir.mkdir(parents=True, exist_ok=True)
    out_path = args.output_dir / "stage1_training_design.json"
    out_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    _print_summary(result)
    print(f"Wrote {out_path}")


if __name__ == "__main__":
    main()
