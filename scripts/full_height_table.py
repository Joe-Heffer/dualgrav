"""Test whether estimates that use all heights at once are precise enough.

Two fits, a wide Jeans estimate and the windowed Jeans estimate of the first pass
are compared on mocks with a known acceleration. The choices and the pass marks
are in docs/methods/full-height-fit.md. No survey data are used.

Usage: uv run python scripts/full_height_table.py [--repeats N] [--seed S]
           [--workers N] [--output-dir results]
"""

import argparse
import csv
import json
import os
from collections.abc import Callable, Sequence
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict, replace
from functools import partial
from pathlib import Path

import numpy as np
from numpy.typing import NDArray

from dualgrav.disturbances import breathing_kick, no_kick, uniform_kick
from dualgrav.dynamics import trace_back
from dualgrav.estimators import jeans_from_stars
from dualgrav.fullheight import fit_isothermal, jeans_strength
from dualgrav.metrics import rms
from dualgrav.mock import Stars, draw_isothermal, make_mock
from dualgrav.populations import isothermal
from dualgrav.potentials import DiscHaloPotential, Potential
from dualgrav.provenance import run_metadata
from dualgrav.sample import HEIGHT_RANGE_PC, LONGITUDE_RANGE, PLANAR_DISTANCE_RANGE_PC
from dualgrav.selfgravity import (
    EquilibriumPotential,
    SelfGravitatingDisc,
    evolve,
    follow_populations,
)
from dualgrav.simulation import Grid

POTENTIAL = DiscHaloPotential()
HEIGHTS = (400.0, 800.0)
WINDOW_HALF_WIDTH = 200.0
WIDE_WINDOW = (700.0, 500.0)
WRONG_SCALE_HEIGHTS = (150.0, 400.0)

# Dispersion in km/s, and share of the density at the plane.
STEADY_AT_PLANE = {
    "isothermal": {"low": {19.0: 1.0}, "high": {37.0: 1.0}},
    "rising_dispersion": {
        "low": {16.0: 0.9, 26.0: 0.1},
        "high": {30.0: 0.6, 45.0: 0.4},
    },
}
# The same, but share of the stars inside the height range.
STEADY_IN_RANGE = {
    "wrong_population": {
        "low": {19.0: 0.99, 37.0: 0.01},
        "high": {37.0: 0.9, 19.0: 0.1},
    }
}
STAR_NUMBERS = {
    "first_pass": {"low": 41_781, "high": 5_114},
    "five_times": {"low": 208_905, "high": 25_570},
    "large": {"low": 939_000, "high": 115_000},
}
SIGMAS = {"low": 19.0, "high": 37.0}
POPULATIONS = tuple(SIGMAS)

KICKS = {
    "uniform_5": uniform_kick(5.0),
    "breathing_5": breathing_kick(5.0),
    "breathing_2": breathing_kick(2.0),
}
MOCK_KICKS = ("uniform_5", "breathing_5")
MOCK_KICK_TIME = 200.0
# Coarser than the smooth model. The error in phase over 200 Myr is below 0.01 rad.
MOCK_KICK_STEP = 1.0
DISC = SelfGravitatingDisc(tuple(SIGMAS.values()), (43.0, 10.0))
FIXED_GRID = Grid(n_v=601, dt=0.25, t_output=10.0)
# The height step divides the windows exactly, and each side has a multiple of
# three steps. ``self_gravity_kick`` needs both.
SELF_GRAVITY_GRID = Grid(n_v=401, dz=50 / 3, dt=0.5, t_output=10.0)
SIGNAL_WINDOWS = ((100.0, 300.0), (300.0, 600.0))
HEIGHT_STEP = 10.0

# Pass marks, fixed in docs/methods/full-height-fit.md before the first run.
MAX_DIFFERENCE_ERROR = 0.01
MIN_SIGNAL_KEPT = 0.5
MAIN = "fit_one_scale"
BASELINE = "jeans_windowed"
ESTIMATORS = (MAIN, "fit_disc_halo", "jeans_wide", BASELINE)
WRONG_SHAPES = tuple(
    f"{name}_h{scale:.0f}"
    for scale in WRONG_SCALE_HEIGHTS
    for name in (MAIN, "fit_disc_halo", "jeans_wide")
)


Estimate = Callable[..., dict[str, NDArray]]


def height_grid(step: float = HEIGHT_STEP) -> NDArray[np.float64]:
    """Return heights at the middle of even steps, on both sides of the plane.

    Edges of the windows must fall between steps, or the Jeans estimates are biased.
    """
    low, high = HEIGHT_RANGE_PC
    side = low + step * (np.arange(round((high - low) / step)) + 0.5)
    return np.append(-side[::-1], side)


def disc_and_halo(
    potential: DiscHaloPotential | EquilibriumPotential,
) -> tuple[Potential, Potential]:
    """Split a potential into its disc and its halo."""
    if isinstance(potential, DiscHaloPotential):
        return (
            replace(potential, halo_density=0.0),
            replace(potential, surface_density=0.0),
        )
    return (
        replace(potential, halo_density=0.0),
        replace(potential, disc=0 * potential.disc, disc_potential=0 * potential.disc),
    )


def scaled_estimates(
    z: NDArray,
    v: NDArray,
    assumed: DiscHaloPotential | EquilibriumPotential,
    true: Potential,
    weights: NDArray | None,
) -> dict[str, NDArray]:
    """Run the estimators that need a known shape.

    Returns:
        For each estimator, the estimate as a multiple of the true acceleration and
        its standard error, with axes (height, 2).
    """
    truth = [float(true.acceleration(h)) for h in HEIGHTS]
    result = {}
    for name, parts in ((MAIN, [assumed]), ("fit_disc_halo", disc_and_halo(assumed))):
        fit = fit_isothermal(z, v, parts, HEIGHT_RANGE_PC, weights)
        found = np.array([fit.acceleration(h) for h in HEIGHTS])
        result[name] = found / np.column_stack([truth, np.abs(truth)])
    wide = jeans_strength(z, v, assumed, *WIDE_WINDOW, weights=weights)
    ratio = [
        float(assumed.acceleration(h)) / t for h, t in zip(HEIGHTS, truth, strict=True)
    ]
    result["jeans_wide"] = np.outer(ratio, wide)
    return result


def all_estimates(
    z: NDArray,
    v: NDArray,
    true: DiscHaloPotential | EquilibriumPotential,
    weights: NDArray | None = None,
    wrong_shapes: bool = False,
    window_truth: NDArray | None = None,
) -> dict[str, NDArray]:
    """Run every estimator, as a multiple of the true acceleration.

    Args:
        z: Heights in pc.
        v: Vertical velocities in pc/Myr.
        true: Potential that gives the truth, and the shape that is assumed.
        weights: Stars that each entry stands for, or None for a list of stars.
        wrong_shapes: Whether to repeat with the wrong disc scale height.
        window_truth: True mean acceleration in each window, by (height, side). With
            it, ``jeans_from_stars`` is used, as on real stars. Without it, the truth
            is averaged over the entries themselves.
    """
    result = scaled_estimates(z, v, true, true, weights)
    windowed = np.empty((len(HEIGHTS), 2, 2))
    for i, height in enumerate(HEIGHTS):
        for j, side in enumerate((-1, 1)):
            if window_truth is None:
                windowed[i, j] = jeans_strength(
                    z, v, true, height, WINDOW_HALF_WIDTH, [side], weights
                )
            else:
                found = jeans_from_stars(z, v, side * height, WINDOW_HALF_WIDTH)
                truth = window_truth[i, j]
                windowed[i, j] = found[0] / truth, found[1] / abs(truth)
    result[BASELINE] = np.column_stack(
        [windowed[..., 0].mean(axis=1), np.hypot(*windowed[..., 1].T) / 2]
    )
    if wrong_shapes:
        for scale in WRONG_SCALE_HEIGHTS:
            wrong = replace(POTENTIAL, scale_height=scale)
            wrong_found = scaled_estimates(z, v, wrong, true, weights)
            result |= {f"{k}_h{scale:.0f}": value for k, value in wrong_found.items()}
    return result


def smooth_steady(
    shares: dict[float, float], at_plane: bool, step: float = HEIGHT_STEP
) -> NDArray:
    """Return a steady population on the grid, as weights that add up to 1."""
    z, v = np.meshgrid(height_grid(step), FIXED_GRID.velocities, indexing="ij")
    total = np.zeros_like(z)
    for sigma, share in shares.items():
        f = isothermal(z, v, sigma, POTENTIAL)
        # At the plane, the number of stars is the peak of f times σ.
        total += share * f / (sigma if at_plane else f.sum())
    return (total / total.sum()).ravel()


def in_range_shares(shares: dict[float, float], at_plane: bool) -> dict[float, float]:
    """Convert shares of the density at the plane to shares of the stars in range."""
    if not at_plane:
        return shares
    z, v = np.meshgrid(height_grid(), FIXED_GRID.velocities, indexing="ij")
    numbers = {
        sigma: share * isothermal(z, v, sigma, POTENTIAL).sum() / sigma
        for sigma, share in shares.items()
    }
    return {sigma: n / sum(numbers.values()) for sigma, n in numbers.items()}


def steady_cases() -> dict[str, dict[str, tuple[dict[float, float], bool]]]:
    """Return the shares of every steady case, and whether they are at the plane."""
    cases = {}
    for table, at_plane in ((STEADY_AT_PLANE, True), (STEADY_IN_RANGE, False)):
        for case, populations in table.items():
            cases[case] = {name: (s, at_plane) for name, s in populations.items()}
    return cases


def grid_points(step: float = HEIGHT_STEP) -> tuple[NDArray, NDArray]:
    """Return the height and velocity of every point of the smooth model."""
    z, v = np.meshgrid(height_grid(step), FIXED_GRID.velocities, indexing="ij")
    return z.ravel(), v.ravel()


def window_truths(weights: NDArray) -> NDArray:
    """True mean acceleration in each window, weighted as the estimate is."""
    z, _ = grid_points()
    result = np.empty((len(HEIGHTS), 2))
    for i, height in enumerate(HEIGHTS):
        for j, side in enumerate((-1, 1)):
            x = (z - side * height) / WINDOW_HALF_WIDTH
            w = weights * np.where(np.abs(x) < 1, 1 - x**2, 0)
            result[i, j] = w @ POTENTIAL.acceleration(z) / w.sum()
    return result


def draw_in_range(
    n_stars: int, sigma: float, kick: str | None, rng: np.random.Generator
) -> Stars:
    """Draw stars until enough lie inside the height range."""
    low, high = HEIGHT_RANGE_PC
    z, v = np.empty(0), np.empty(0)
    n_draw = 2 * n_stars + 100
    while z.size < n_stars:
        if kick is None:
            stars = draw_isothermal(n_draw, sigma, POTENTIAL, rng)
        else:
            stars = make_mock(
                n_draw,
                sigma,
                KICKS[kick],
                POTENTIAL,
                MOCK_KICK_TIME,
                rng,
                MOCK_KICK_STEP,
            )
        inside = (np.abs(stars.z) > low) & (np.abs(stars.z) < high)
        z, v = np.append(z, stars.z[inside]), np.append(v, stars.v[inside])
    return Stars(z[:n_stars], v[:n_stars])


def one_mock(
    seed: np.random.SeedSequence,
    shares: dict[float, float],
    n_stars: int,
    kick: str | None,
    window_truth: NDArray,
) -> NDArray:
    """Draw one population and run every estimator.

    Returns:
        Estimate and standard error, with axes (estimator, height, 2).
    """
    rng = np.random.default_rng(seed)
    numbers = rng.multinomial(n_stars, list(shares.values()))
    drawn = [
        draw_in_range(n, sigma, kick, rng)
        for n, sigma in zip(numbers, shares, strict=True)
    ]
    z = np.concatenate([stars.z for stars in drawn])
    v = np.concatenate([stars.v for stars in drawn])
    found = all_estimates(z, v, POTENTIAL, window_truth=window_truth)
    return np.array([found[name] for name in ESTIMATORS])


def fixed_kick(
    name: str,
    grid: Grid = FIXED_GRID,
    estimate: Estimate = all_estimates,
    names: Sequence[str] = ESTIMATORS,
) -> tuple[NDArray, NDArray]:
    """Follow both populations after a kick, without noise, in the fixed potential.

    Returns:
        Times in Myr, and estimates as multiples of the truth, with axes (time,
        population, estimator, height).
    """
    z, v = (
        x.ravel() for x in np.meshgrid(height_grid(), grid.velocities, indexing="ij")
    )
    n_outputs = round(grid.t_max / grid.t_output)
    every = round(grid.t_output / grid.dt)
    rows: list[list[list[NDArray]]] = []
    for z0, v0 in trace_back(z, v, POTENTIAL, grid.dt, every, n_outputs):
        rows.append([])
        for sigma in SIGMAS.values():
            f = isothermal(z0, v0 - KICKS[name](z0), sigma, POTENTIAL)
            found = estimate(z, v, POTENTIAL, f)
            rows[-1].append([found[k][:, 0] for k in names])
    return np.arange(n_outputs + 1) * grid.t_output, np.array(rows)


def self_gravity_kick(
    name: str | None,
    grid: Grid = SELF_GRAVITY_GRID,
    estimate: Estimate = all_estimates,
    names: Sequence[str] = ESTIMATORS,
) -> tuple[NDArray, NDArray]:
    """Do the same in a disc that moves in its own gravity.

    Estimates are multiples of the acceleration before the kick, because the true
    one changes. Only the difference between populations is used.
    """
    kick = no_kick if name is None else KICKS[name]
    history = evolve(DISC, kick, grid.dt, round(grid.t_max / grid.dt))
    # Snapshots hold three heights around each centre. Taking every third height as
    # a centre makes them cover the grid once, with none repeated.
    heights = height_grid(grid.dz)
    run = follow_populations(DISC, kick, history, heights[1::3], grid)
    start = DISC.equilibrium()
    z, v = np.meshgrid(heights, grid.velocities, indexing="ij")
    rows: list[list[list[NDArray]]] = []
    for i in range(len(run.true_acceleration)):
        rows.append([])
        for sigma in SIGMAS.values():
            f = run.snapshots[sigma].f[i].ravel()
            found = estimate(z.ravel(), v.ravel(), start, f)
            rows[-1].append([found[k][:, 0] for k in names])
    return next(iter(run.snapshots.values())).times, np.array(rows)


def outside_slice() -> dict[str, float]:
    """Scale the slice's stars to the rest of the sky, by disc scale length.

    Returns:
        Stars outside the slice for each star inside it. The slice covers the same
        distances. The density depends only on distance from the Galactic centre.
    """
    sun_radius = 8200.0
    low, high = PLANAR_DISTANCE_RANGE_PC
    distance = np.linspace(low, high, 301)
    longitude = np.arange(0.25, 360, 0.5)
    r, angle = np.meshgrid(distance, longitude)
    radius = np.sqrt(
        sun_radius**2 + r**2 - 2 * sun_radius * r * np.cos(np.radians(angle))
    )
    inside = (longitude > LONGITUDE_RANGE[0]) & (longitude < LONGITUDE_RANGE[1])
    ratios = {}
    for name, length in (("uniform", np.inf), ("3.5 kpc", 3500.0), ("2 kpc", 2000.0)):
        by_longitude = (r * np.exp(-(radius - sun_radius) / length)).sum(axis=1)
        ratios[name] = float(by_longitude[~inside].sum() / by_longitude[inside].sum())
    return ratios


def write(path: Path, rows: list[dict[str, object]]) -> None:
    """Write a table, rounding numbers to six decimal places."""
    with path.open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow(
                {k: f"{x:.6f}" if isinstance(x, float) else x for k, x in row.items()}
            )
    print(f"Wrote {path}")


def steady_rows() -> tuple[list[dict[str, object]], dict]:
    """Find the bias and expected error of each estimator in a steady state."""
    z, v = grid_points()
    rows, found = [], {}
    for case, populations in steady_cases().items():
        for population, (shares, at_plane) in populations.items():
            weights = smooth_steady(shares, at_plane)
            found[case, population] = all_estimates(
                z,
                v,
                POTENTIAL,
                weights * STAR_NUMBERS["first_pass"][population],
                wrong_shapes=case == "isothermal",
            )
        low, high = (found[case, name] for name in POPULATIONS)
        for estimator in low:
            for i, height in enumerate(HEIGHTS):
                (a, da), (b, db) = low[estimator][i], high[estimator][i]
                error = float(np.hypot(da, db))
                rows.append(
                    {
                        "case": case,
                        "estimator": estimator,
                        "height_pc": height,
                        "low_bias": a - 1,
                        "high_bias": b - 1,
                        "false_difference": a - b,
                        "low_error_first_pass": da,
                        "high_error_first_pass": db,
                        "difference_error_first_pass": error,
                        "difference_error_five_times": error / np.sqrt(5),
                        "high_stars_for_target": round(
                            STAR_NUMBERS["first_pass"]["high"]
                            * (error / MAX_DIFFERENCE_ERROR) ** 2
                        ),
                    }
                )
    return rows, found


def mock_rows(
    pool: ProcessPoolExecutor, seed: int, repeats: int, kicked: dict[str, NDArray]
) -> list[dict[str, object]]:
    """Compare random mocks with the noise-free answers."""
    runs: list[tuple[str, str | None, str]] = [
        ("isothermal", None, size) for size in STAR_NUMBERS
    ]
    runs += [
        (case, None, "first_pass") for case in steady_cases() if case != "isothermal"
    ]
    runs += [("isothermal", kick, "first_pass") for kick in MOCK_KICKS]
    z, v = grid_points()
    n_steps = round(MOCK_KICK_TIME / FIXED_GRID.dt)
    *_, (z0, v0) = trace_back(z, v, POTENTIAL, FIXED_GRID.dt, n_steps, 1)
    seeds = iter(np.random.SeedSequence(seed).spawn(len(runs) * 2))
    rows = []
    for case, kick, size in runs:
        for j, population in enumerate(POPULATIONS):
            shares, at_plane = steady_cases()[case][population]
            if kick is None:
                weights = smooth_steady(shares, at_plane)
                exact = all_estimates(z, v, POTENTIAL, weights)
                smooth = np.array([exact[k][:, 0] for k in ESTIMATORS])
            else:
                sigma = SIGMAS[population]
                weights = isothermal(z0, v0 - KICKS[kick](z0), sigma, POTENTIAL)
                smooth = kicked[kick][round(MOCK_KICK_TIME / FIXED_GRID.t_output), j]
            task = partial(
                one_mock,
                shares=in_range_shares(shares, at_plane),
                n_stars=STAR_NUMBERS[size][population],
                kick=kick,
                window_truth=window_truths(weights),
            )
            results = np.array(
                list(pool.map(task, next(seeds).spawn(repeats), chunksize=5))
            )
            for i, estimator in enumerate(ESTIMATORS):
                for h, height in enumerate(HEIGHTS):
                    estimates, quoted = results[:, i, h].T
                    scatter = float(estimates.std(ddof=1))
                    offset = float(estimates.mean() - smooth[i, h])
                    rows.append(
                        {
                            "case": case,
                            "kick": kick or "none",
                            "stars": size,
                            "population": population,
                            "estimator": estimator,
                            "height_pc": height,
                            "noise_free_bias": float(smooth[i, h] - 1),
                            "mean_bias": float(estimates.mean() - 1),
                            "scatter": scatter,
                            "mean_standard_error": float(quoted.mean()),
                            "offset_in_standard_errors": (
                                offset / (scatter / np.sqrt(repeats))
                            ),
                        }
                    )
    return rows


def signal_rows(
    model: str, kick: str, times: NDArray, values: NDArray, errors: NDArray
) -> list[dict[str, object]]:
    """Measure the population difference after a kick, by time window.

    Args:
        model: Name of the potential.
        kick: Name of the kick.
        times: Times in Myr.
        values: Estimates from ``fixed_kick`` or ``self_gravity_kick``.
        errors: Standard error on the difference with first-pass star numbers, by
            (estimator, height).
    """
    difference = values[:, 0] - values[:, 1]
    rows = []
    for start, stop in SIGNAL_WINDOWS:
        chosen = (times >= start) & (times < stop)
        size = rms(difference[chosen], axis=0)
        low, high = (rms(values[chosen, j] - 1, axis=0) for j in range(2))
        base = size[ESTIMATORS.index(BASELINE)]
        for i, estimator in enumerate(ESTIMATORS):
            for h, height in enumerate(HEIGHTS):
                fixed = model == "fixed"
                rows.append(
                    {
                        "model": model,
                        "kick": kick,
                        "window_start_myr": start,
                        "window_stop_myr": stop,
                        "estimator": estimator,
                        "height_pc": height,
                        "low_rms_error": float(low[i, h]) if fixed else "",
                        "high_rms_error": float(high[i, h]) if fixed else "",
                        "rms_difference": float(size[i, h]),
                        "share_of_windowed": float(size[i, h] / base[h]),
                        "in_standard_errors_first_pass": float(
                            size[i, h] / errors[i, h]
                        ),
                        "in_standard_errors_five_times": float(
                            size[i, h] / errors[i, h] * np.sqrt(5)
                        ),
                    }
                )
    return rows


def score(steady: list, mocks: list, signals: list) -> list[dict[str, object]]:
    """Apply the pass marks to each estimator. Only the main fit decides."""
    rows = []
    for name in ESTIMATORS:
        checks = [
            r
            for r in mocks
            if r["estimator"] == name
            and r["case"] == "isothermal"
            and r["kick"] == "none"
        ]
        offset = max(abs(r["offset_in_standard_errors"]) for r in checks)
        ratio = max(abs(r["mean_standard_error"] / r["scatter"] - 1) for r in checks)
        bias = max(
            abs(r["false_difference"])
            for r in steady
            if r["estimator"] == name or r["estimator"].startswith(f"{name}_h")
        )
        precision = max(
            r["difference_error_five_times"]
            for r in steady
            if r["estimator"] == name and r["case"] == "isothermal"
        )
        kept = min(
            r["share_of_windowed"]
            for r in signals
            if r["estimator"] == name
            and r["model"] == "self_gravity"
            and r["kick"] == "breathing_5"
        )
        for mark, value, met in (
            ("1a offset in standard errors", offset, offset < 4),
            ("1b error bar against scatter", ratio, ratio < 0.1),
            ("2 largest false difference", bias, bias < MAX_DIFFERENCE_ERROR),
            ("3 error with five times the stars", precision, precision <= 0.01),
            ("4 smallest share of signal kept", kept, kept >= MIN_SIGNAL_KEPT),
        ):
            rows.append(
                {
                    "estimator": name,
                    "mark": mark,
                    "value": float(value),
                    "met": bool(met),
                }
            )
    return rows


def main() -> None:
    """Run every case and write the results."""
    parser = argparse.ArgumentParser(description="Test full-height estimates.")
    parser.add_argument("--repeats", type=int, default=400)
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--workers", type=int, default=os.cpu_count())
    parser.add_argument("--output-dir", type=Path, default=Path("results"))
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)

    steady, found = steady_rows()
    errors = np.array(
        [
            np.hypot(*(found["isothermal", name][k][:, 1] for name in POPULATIONS))
            for k in ESTIMATORS
        ]
    )
    with ProcessPoolExecutor(args.workers) as pool:
        fixed = dict(zip(KICKS, pool.map(fixed_kick, KICKS), strict=True))
        names = (None, *KICKS)
        moving = dict(zip(names, pool.map(self_gravity_kick, names), strict=True))
        mocks = mock_rows(
            pool,
            args.seed,
            args.repeats,
            {k: values for k, (_, values) in fixed.items()},
        )
    signals = []
    for model, runs in (("fixed", fixed), ("self_gravity", moving)):
        for kick, (times, values) in runs.items():
            signals += signal_rows(model, kick or "none", times, values, errors)
    counts = [
        {
            "scale_length": length,
            "outside_per_star_inside": ratio,
            "low_stars_outside": round(ratio * STAR_NUMBERS["first_pass"]["low"]),
            "high_stars_outside": round(ratio * STAR_NUMBERS["first_pass"]["high"]),
        }
        for length, ratio in outside_slice().items()
    ]
    marks = score(steady, mocks, signals)
    for name, rows in (
        ("steady", steady),
        ("mock", mocks),
        ("signal", signals),
        ("counts", counts),
        ("marks", marks),
    ):
        write(args.output_dir / f"full_height_{name}.csv", rows)
    for row in marks:
        print(row)

    parameters = {
        "potential": {"type": type(POTENTIAL).__name__, **asdict(POTENTIAL)},
        "height_range_pc": HEIGHT_RANGE_PC,
        "heights_pc": HEIGHTS,
        "window_half_width_pc": WINDOW_HALF_WIDTH,
        "wide_window_pc": WIDE_WINDOW,
        "wrong_scale_heights_pc": WRONG_SCALE_HEIGHTS,
        "shares_at_plane_by_sigma_kms": STEADY_AT_PLANE,
        "shares_in_range_by_sigma_kms": STEADY_IN_RANGE,
        "star_numbers": STAR_NUMBERS,
        "sigma_kms": SIGMAS,
        "kicks": list(KICKS),
        "mock_kick_time_myr": MOCK_KICK_TIME,
        "mock_kick_step_myr": MOCK_KICK_STEP,
        "self_gravitating_disc": asdict(DISC),
        "fixed_grid": asdict(FIXED_GRID),
        "self_gravity_grid": asdict(SELF_GRAVITY_GRID),
        "height_step_pc": HEIGHT_STEP,
        "signal_windows_myr": SIGNAL_WINDOWS,
        "max_difference_error": MAX_DIFFERENCE_ERROR,
        "min_signal_kept": MIN_SIGNAL_KEPT,
        "repeats": args.repeats,
        "values": "fractions of the true acceleration",
    }
    record = args.output_dir / "full_height.json"
    metadata = run_metadata(parameters, args.seed)
    record.write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {record}")


if __name__ == "__main__":
    main()
