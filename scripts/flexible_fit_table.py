"""Test full-height estimates that do not need an isothermal population.

A mixture of isothermal parts and a smooth Jeans estimate are compared with the
estimates of full_height_table.py, on mocks with a known acceleration. The choices
and the pass marks are in docs/methods/flexible-fit.md. No survey data are used.

Usage: uv run python scripts/flexible_fit_table.py [--repeats N] [--seed S]
           [--workers N] [--output-dir results]
"""

import argparse
import json
import os
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict, replace
from functools import partial
from multiprocessing import get_context
from pathlib import Path

import full_height_table as base
import numpy as np
from numpy.typing import NDArray

from dualgrav.compute import available_cpus
from dualgrav.fullheight import (
    MIXTURE_SIGMAS_KMS,
    fit_isothermal,
    fit_mixture,
    jeans_smooth,
    jeans_strength,
)
from dualgrav.metrics import rms
from dualgrav.potentials import Potential
from dualgrav.provenance import run_metadata
from dualgrav.sample import HEIGHT_RANGE_PC
from dualgrav.simulation import Grid

MAIN = "fit_mixture"
ORDERS = {"jeans_smooth_2_1": (2, 1), "jeans_smooth_3_2": (3, 2)}
"""Orders of the polynomials for ln ν and for σ²."""
ESTIMATORS = (MAIN, *ORDERS, "fit_one_scale", "jeans_wide")
BASELINE = "jeans_windowed"

# Shares of the density at the plane, by dispersion in km/s.
BROAD = {
    "low": {12.0: 0.35, 16.0: 0.3, 20.0: 0.2, 26.0: 0.1, 35.0: 0.05},
    "high": {25.0: 0.25, 31.0: 0.25, 37.0: 0.2, 45.0: 0.2, 55.0: 0.1},
}
STEADY_STEP_PC = 2.5
"""Height step of the steady models. With 10 pc, polynomials are up to 0.4% wrong."""
STEADY_GRID = Grid(n_v=151)
SIZES = ("first_pass", "five_times")
KICKS = ("breathing_5", "uniform_5")
# Coarser in velocity and time than in full_height_table.py, to save time.
SELF_GRAVITY_GRID = replace(base.SELF_GRAVITY_GRID, t_output=20.0)
FIXED_GRID = Grid(n_v=301, dt=0.25, t_output=20.0)


def strengths(
    z: NDArray,
    v: NDArray,
    assumed: Potential,
    weights: NDArray | None = None,
) -> dict[str, NDArray]:
    """Run every estimator that finds one strength.

    Returns:
        The strength and its standard error, by estimator.
    """
    one = fit_isothermal(z, v, [assumed], HEIGHT_RANGE_PC, weights)
    found = {
        MAIN: fit_mixture(z, v, assumed, HEIGHT_RANGE_PC, weights),
        "fit_one_scale": (one.strengths[0], one.covariance[0, 0] ** 0.5),
        "jeans_wide": jeans_strength(z, v, assumed, *base.WIDE_WINDOW, weights=weights),
    }
    for name, orders in ORDERS.items():
        found[name] = jeans_smooth(z, v, assumed, HEIGHT_RANGE_PC, orders, weights)
    return {name: np.array(value) for name, value in found.items()}


def kicked_estimates(
    z: NDArray, v: NDArray, true: Potential, weights: NDArray
) -> dict[str, NDArray]:
    """Return every estimate with axes (height, 2), and windowed Jeans."""
    # Entries that hold almost no stars cost time and change nothing.
    kept = weights > 1e-9 * weights.max()
    z, v, weights = z[kept], v[kept], weights[kept]
    each = strengths(z, v, true, weights)
    found = {
        name: np.tile(value, (len(base.HEIGHTS), 1)) for name, value in each.items()
    }
    found[BASELINE] = np.array(
        [
            jeans_strength(z, v, true, h, base.WINDOW_HALF_WIDTH, weights=weights)
            for h in base.HEIGHTS
        ]
    )
    return found


def cases() -> dict[str, dict[str, tuple[dict[float, float], bool]]]:
    """Return the shares of every steady case, and whether they are at the plane."""
    broad = {name: (shares, True) for name, shares in BROAD.items()}
    return base.steady_cases() | {"broad": broad}


def steady_point(job: tuple[str, str, float]) -> dict[str, NDArray]:
    """Run the estimators on one smooth steady population."""
    case, population, scale_height = job
    shares, at_plane = cases()[case][population]
    z, v = base.grid_points(STEADY_STEP_PC, STEADY_GRID)
    weights = base.smooth_steady(shares, at_plane, STEADY_STEP_PC, STEADY_GRID)
    kept = weights > 1e-9 * weights.max()
    assumed = replace(base.POTENTIAL, scale_height=scale_height)
    found = strengths(
        z[kept],
        v[kept],
        assumed,
        weights[kept] * base.STAR_NUMBERS["first_pass"][population],
    )
    # With the wrong shape, the ratio to the truth depends on height.
    ratio = [
        float(assumed.acceleration(h) / base.POTENTIAL.acceleration(h))
        for h in base.HEIGHTS
    ]
    return {name: np.outer(ratio, value) for name, value in found.items()}


def steady_rows(pool: ProcessPoolExecutor) -> list[dict[str, object]]:
    """Find the bias and expected error of each estimator in a steady state."""
    true = base.POTENTIAL.scale_height
    labels = [(case, case, true) for case in cases()] + [
        (f"wrong_shape_{h:.0f}", "isothermal", h) for h in base.WRONG_SCALE_HEIGHTS
    ]
    jobs = [(case, p, h) for _, case, h in labels for p in base.POPULATIONS]
    found = iter(pool.map(steady_point, jobs))
    rows: list[dict[str, object]] = []
    target = base.MAX_DIFFERENCE_ERROR
    for label, _, _ in labels:
        low, high = next(found), next(found)
        for name in ESTIMATORS:
            for i, height in enumerate(base.HEIGHTS):
                (a, da), (b, db) = low[name][i], high[name][i]
                error = float(np.hypot(da, db))
                rows.append(
                    {
                        "case": label,
                        "estimator": name,
                        "height_pc": height,
                        "low_bias": a - 1,
                        "high_bias": b - 1,
                        "false_difference": a - b,
                        "low_error_first_pass": da,
                        "high_error_first_pass": db,
                        "difference_error_five_times": error / np.sqrt(5),
                        "high_stars_for_target": round(
                            base.STAR_NUMBERS["first_pass"]["high"]
                            * (error / target) ** 2
                        ),
                    }
                )
    return rows


def one_mock(
    seed: np.random.SeedSequence, shares: dict[float, float], n_stars: int
) -> NDArray:
    """Draw one steady population and run every estimator, by (estimator, 2)."""
    rng = np.random.default_rng(seed)
    numbers = rng.multinomial(n_stars, list(shares.values()))
    drawn = [
        base.draw_in_range(n, sigma, None, rng)
        for n, sigma in zip(numbers, shares, strict=True)
    ]
    z = np.concatenate([stars.z for stars in drawn])
    v = np.concatenate([stars.v for stars in drawn])
    found = strengths(z, v, base.POTENTIAL)
    return np.array([found[name] for name in ESTIMATORS])


def mock_rows(
    pool: ProcessPoolExecutor, seed: int, repeats: int, steady: list
) -> list[dict[str, object]]:
    """Compare random mocks with the noise-free answers."""
    exact = {
        (r["case"], population, r["estimator"]): 1 + r[f"{population}_bias"]
        for r in steady
        for population in base.POPULATIONS
        if r["height_pc"] == base.HEIGHTS[0]
    }
    runs = [("isothermal", size) for size in SIZES]
    runs += [(case, "first_pass") for case in cases() if case != "isothermal"]
    seeds = iter(np.random.SeedSequence(seed).spawn(2 * len(runs)))
    rows: list[dict[str, object]] = []
    for case, size in runs:
        for population in base.POPULATIONS:
            shares, at_plane = cases()[case][population]
            task = partial(
                one_mock,
                shares=base.in_range_shares(shares, at_plane),
                n_stars=base.STAR_NUMBERS[size][population],
            )
            results = np.array(
                list(pool.map(task, next(seeds).spawn(repeats), chunksize=5))
            )
            for i, name in enumerate(ESTIMATORS):
                estimates, quoted = results[:, i].T
                scatter = float(estimates.std(ddof=1))
                offset = float(estimates.mean() - exact[case, population, name])
                rows.append(
                    {
                        "case": case,
                        "stars": size,
                        "population": population,
                        "estimator": name,
                        "noise_free_bias": exact[case, population, name] - 1,
                        "mean_bias": float(estimates.mean() - 1),
                        "scatter": scatter,
                        "mean_standard_error": float(quoted.mean()),
                        "offset_in_standard_errors": (
                            offset / (scatter / np.sqrt(repeats))
                        ),
                    }
                )
            print(case, size, population, flush=True)
    return rows


def kicked(job: tuple[str, str]) -> tuple[NDArray, NDArray]:
    """Follow both populations after a kick in one model."""
    model, kick = job
    names = (*ESTIMATORS, BASELINE)
    if model == "fixed":
        return base.fixed_kick(kick, FIXED_GRID, kicked_estimates, names)
    return base.self_gravity_kick(kick, SELF_GRAVITY_GRID, kicked_estimates, names)


def signal_rows(pool: ProcessPoolExecutor) -> list[dict[str, object]]:
    """Measure the population difference after a kick, by time window."""
    jobs = [(model, kick) for model in ("self_gravity", "fixed") for kick in KICKS]
    names = (*ESTIMATORS, BASELINE)
    rows: list[dict[str, object]] = []
    for (model, kick), (times, values) in zip(
        jobs, pool.map(kicked, jobs), strict=True
    ):
        difference = values[:, 0] - values[:, 1]
        for start, stop in base.SIGNAL_WINDOWS:
            chosen = (times >= start) & (times < stop)
            size = rms(difference[chosen], axis=0)
            for i, name in enumerate(names):
                for h, height in enumerate(base.HEIGHTS):
                    rows.append(
                        {
                            "model": model,
                            "kick": kick,
                            "window_start_myr": start,
                            "window_stop_myr": stop,
                            "estimator": name,
                            "height_pc": height,
                            "rms_difference": float(size[i, h]),
                            "share_of_windowed": float(size[i, h] / size[-1, h]),
                        }
                    )
    return rows


def score(steady: list, mocks: list, signals: list) -> list[dict[str, object]]:
    """Apply the pass marks to each estimator. Only the mixture fit decides."""
    rows: list[dict[str, object]] = []
    for name in ESTIMATORS:
        mine = [r for r in steady if r["estimator"] == name]
        checks = [
            r for r in mocks if r["estimator"] == name and r["case"] == "isothermal"
        ]
        offset = max(abs(r["offset_in_standard_errors"]) for r in checks)
        ratio = max(abs(r["mean_standard_error"] / r["scatter"] - 1) for r in checks)
        mixed, shape = (
            max(
                abs(r["false_difference"])
                for r in mine
                if r["case"].startswith("wrong_shape") == wrong
            )
            for wrong in (False, True)
        )
        precision = max(
            r["difference_error_five_times"] for r in mine if r["case"] == "isothermal"
        )
        kept = min(
            r["share_of_windowed"]
            for r in signals
            if r["estimator"] == name
            and r["model"] == "self_gravity"
            and r["kick"] == "breathing_5"
        )
        limit = base.MAX_DIFFERENCE_ERROR
        for mark, value, met in (
            ("1a offset in standard errors", offset, offset < 4),
            ("1b error bar against scatter", ratio, ratio < 0.1),
            ("2a false difference, mixed populations", mixed, mixed < limit),
            ("2b false difference, wrong shape", shape, shape < limit),
            ("3 error with five times the stars", precision, precision <= limit),
            ("4 smallest share of signal kept", kept, kept >= base.MIN_SIGNAL_KEPT),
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
    parser = argparse.ArgumentParser(description="Test flexible full-height fits.")
    parser.add_argument("--repeats", type=int, default=400)
    parser.add_argument("--seed", type=int, default=2)
    parser.add_argument("--workers", type=int, default=available_cpus())
    parser.add_argument("--output-dir", type=Path, default=Path("results"))
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    # Taken first, so that it records the code that was run.
    metadata = run_metadata(
        {
            "potential": asdict(base.POTENTIAL),
            "height_range_pc": HEIGHT_RANGE_PC,
            "mixture_sigmas_kms": MIXTURE_SIGMAS_KMS,
            "polynomial_orders": ORDERS,
            "wide_window_pc": base.WIDE_WINDOW,
            "wrong_scale_heights_pc": base.WRONG_SCALE_HEIGHTS,
            "steady_cases": {
                case: {name: list(value[0].items()) for name, value in both.items()}
                for case, both in cases().items()
            },
            "star_numbers": {size: base.STAR_NUMBERS[size] for size in SIZES},
            "steady_height_step_pc": STEADY_STEP_PC,
            "steady_velocities": STEADY_GRID.n_v,
            "kicks": KICKS,
            "self_gravitating_disc": asdict(base.DISC),
            "fixed_grid": asdict(FIXED_GRID),
            "self_gravity_grid": asdict(SELF_GRAVITY_GRID),
            "max_difference_error": base.MAX_DIFFERENCE_ERROR,
            "min_signal_kept": base.MIN_SIGNAL_KEPT,
            "repeats": args.repeats,
            "values": "fractions of the true acceleration",
        },
        args.seed,
    )
    # New processes read this as they start. With several threads each, the workers
    # compete for the processor, and the mixture fit is over 100 times slower.
    os.environ["OMP_NUM_THREADS"] = "1"
    with ProcessPoolExecutor(args.workers, get_context("spawn")) as pool:
        steady = steady_rows(pool)
        base.write(args.output_dir / "flexible_fit_steady.csv", steady)
        signals = signal_rows(pool)
        base.write(args.output_dir / "flexible_fit_signal.csv", signals)
        mocks = mock_rows(pool, args.seed, args.repeats, steady)
        base.write(args.output_dir / "flexible_fit_mock.csv", mocks)
    marks = score(steady, mocks, signals)
    base.write(args.output_dir / "flexible_fit_marks.csv", marks)
    for row in marks:
        print(row)
    record = args.output_dir / "flexible_fit.json"
    record.write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {record}")


if __name__ == "__main__":
    main()
