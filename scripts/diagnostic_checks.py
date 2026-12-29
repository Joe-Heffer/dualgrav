"""Repeat the early estimator checks, and weigh populations in Deep Potential's loss.

The early figures come from docs/results/early-checks.md and toy-models.md. The
assumptions, tolerances and cases are fixed in docs/methods/estimators.md.

Usage: uv run python scripts/diagnostic_checks.py [--output-dir results]
"""

import argparse
import csv
import json
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict, replace
from functools import partial
from pathlib import Path

import numpy as np
from numpy.typing import NDArray

from dualgrav.compute import available_cpus
from dualgrav.disturbances import breathing_kick, uniform_kick
from dualgrav.estimators import least_squares
from dualgrav.losses import (
    abundance_least_squares,
    least_absolute,
    least_arcsinh,
    least_squares_free_density,
)
from dualgrav.metrics import TIME_WINDOWS, difference_correlation, rms, windowed_rms
from dualgrav.populations import COLD_SIGMA_KMS, HOT_SIGMA_KMS
from dualgrav.potentials import DiscHaloPotential
from dualgrav.provenance import run_metadata
from dualgrav.selfgravity import SelfGravitatingDisc, simulate_self_gravitating
from dualgrav.simulation import Grid, Snapshots, simulate
from dualgrav.units import KMS_TO_PC_PER_MYR

KICKS = {"uniform": uniform_kick(), "breathing": breathing_kick()}
WINDOW = (100.0, 300.0)
HEIGHTS = (-400.0, 400.0, 800.0)
GRID = Grid()
WEIGHT_GRID = Grid(n_v=1201, t_max=300.0, t_output=10.0)
SELF_GRAVITY = Grid(n_v=1201, dt=0.5, t_max=300.0, t_output=4.0)
ALPHAS = (1.0, 100.0, 10_000.0)
"""Alpha times the cold population's peak density at that height, in Myr."""
NUMERICAL_LIMIT = 0.002
EARLY = {
    "absolute, hot, uniform": (0.174, 0.0005),
    "absolute, hot, breathing": (0.124, 0.0005),
    "absolute, hot, uniform, two-sided": (0.068, 0.0005),
    "absolute, hot, breathing, two-sided, self-gravity": (0.162, 0.0005),
    "abundance, uniform": (0.20, 0.005),
    "free density, hot, breathing": (0.230, 0.0005),
    "free density, cold, breathing": (0.451, 0.0005),
}
"""Each early figure, and the most that rounding could have changed it."""


def number(snapshots: Snapshots, sigma_kms: float) -> float:
    """Return a population's total number, on the scale of its density."""
    z = np.linspace(-8000, 8000, 16_001)
    sigma = sigma_kms * KMS_TO_PC_PER_MYR
    density = np.exp(-DiscHaloPotential().potential(z) / sigma**2).sum()
    step = snapshots.velocities[1] - snapshots.velocities[0]
    return float(density * (z[1] - z[0]) * np.sqrt(2 * np.pi) * sigma / step)


def early_values(kick_name: str) -> tuple[dict[str, float], list[dict]]:
    """Repeat the early figures for one kick in the fixed potential."""
    potential = DiscHaloPotential()
    truth = potential.acceleration(HEIGHTS)
    cold, hot = (
        simulate(sigma, KICKS[kick_name], potential, HEIGHTS, GRID)
        for sigma in (COLD_SIGMA_KMS, HOT_SIGMA_KMS)
    )
    v, dz, times = cold.velocities, cold.dz, cold.times

    def error(estimate: NDArray[np.float64]) -> NDArray[np.float64]:
        return (estimate - truth) / KMS_TO_PC_PER_MYR

    def size(errors: NDArray[np.float64]) -> float:
        return float(windowed_rms(errors, times, WINDOW))

    north = HEIGHTS.index(400.0)
    absolute = error(least_absolute([hot.f], v, dz))
    values = {
        f"absolute, hot, {kick_name}": size(absolute[:, north]),
        f"absolute, hot, {kick_name}, two-sided": size(
            (absolute[:, north] - absolute[:, 0]) / 2
        ),
    }
    if kick_name == "uniform":
        shares = [
            run.f / number(run, sigma)
            for run, sigma in ((cold, COLD_SIGMA_KMS), (hot, HOT_SIGMA_KMS))
        ]
        mixed = error(abundance_least_squares(shares[0], shares[1], v, dz))
        values["abundance, uniform"] = size(mixed[:, north])
    else:
        # The velocities are Gaussian at the kick itself, which has no answer.
        for name, run in (("cold", cold), ("hot", hot)):
            free = error(least_squares_free_density(run.f, v, dz))
            values[f"free density, {name}, breathing"] = size(free[:, north])
    fits = [error(least_squares(run.f, v, dz)) for run in (cold, hot)]
    correlations = []
    for i_height, height in enumerate(HEIGHTS):
        for start, stop in TIME_WINDOWS:
            chosen = (times >= start) & (times < stop) & (times > 0)
            first, second = (fit[chosen, i_height] for fit in fits)
            actual, expected = difference_correlation(first, second)
            correlations.append(
                {
                    "kick": kick_name,
                    "height_pc": height,
                    "window_start_myr": start,
                    "window_stop_myr": stop,
                    "correlation_with_cold_error": f"{actual:.2f}",
                    "expected_if_unrelated": f"{expected:.2f}",
                }
            )
    return values, correlations


def free_density_spacing() -> list[dict]:
    """Repeat the conditional fit with other times between snapshots.

    Added after the first run, in which this fit missed the early figures.
    """
    potential = DiscHaloPotential()
    truth = potential.acceleration([400.0])
    rows = []
    for spacing in (1.0, 2.0, 4.0, 5.0, 10.0):
        grid = replace(GRID, t_max=300.0, t_output=spacing)
        row: dict[str, float | str] = {"myr_between_snapshots": spacing}
        for name, sigma in (("cold", COLD_SIGMA_KMS), ("hot", HOT_SIGMA_KMS)):
            run = simulate(sigma, KICKS["breathing"], potential, [400.0], grid)
            free = least_squares_free_density(run.f, run.velocities, run.dz)
            errors = (free[:, 0] - truth[0]) / KMS_TO_PC_PER_MYR
            row[name] = f"{windowed_rms(errors, run.times, WINDOW):.4f}"
        rows.append(row)
    return rows


def self_gravity_value() -> dict[str, float]:
    """Repeat the early figure for the absolute loss with self-gravity."""
    run = simulate_self_gravitating(
        SelfGravitatingDisc(), KICKS["breathing"], (-400.0, 400.0), SELF_GRAVITY
    )
    hot = run.snapshots[HOT_SIGMA_KMS]
    estimate = least_absolute([hot.f], hot.velocities, hot.dz)
    errors = (estimate - run.true_acceleration) / KMS_TO_PC_PER_MYR
    averaged = (errors[:, 1] - errors[:, 0]) / 2
    return {
        "absolute, hot, breathing, two-sided, self-gravity": float(
            windowed_rms(averaged, hot.times, WINDOW)
        )
    }


def weight_rows(kick_name: str) -> list[dict]:
    """Fit both populations together with Deep Potential's loss.

    The populations have equal numbers of stars at each height and time.
    """
    potential, heights = DiscHaloPotential(), (400.0, 800.0)
    truth = potential.acceleration(heights)
    runs = [
        simulate(sigma, KICKS[kick_name], potential, heights, WEIGHT_GRID)
        for sigma in (COLD_SIGMA_KMS, HOT_SIGMA_KMS)
    ]
    v, dz, times = runs[0].velocities, runs[0].dz, runs[0].times
    chosen = np.flatnonzero((times >= WINDOW[0]) & (times < WINDOW[1]))
    rows = []
    for i_height, height in enumerate(heights):
        for logarithmic in (False, True):
            for alpha in ALPHAS:
                answers = []
                for i_time in chosen:
                    cold, hot = (run.f[i_time, i_height] for run in runs)
                    cold, hot = cold / cold[1].sum(), hot / hot[1].sum()
                    # With the logarithm, alpha is a time and needs no density.
                    scale = alpha if logarithmic else alpha / cold[1].max()
                    answers.append(
                        [
                            least_arcsinh(group, v, dz, scale, logarithmic=logarithmic)
                            for group in ([cold], [hot], [cold, hot])
                        ]
                    )
                alone_cold, alone_hot, joint = (
                    (np.array(answers) - truth[i_height]) / KMS_TO_PC_PER_MYR
                ).T
                rows.append(
                    {
                        "kick": kick_name,
                        "height_pc": height,
                        "rate": "d(ln f)/dt" if logarithmic else "df/dt",
                        "alpha_myr": alpha,
                        "rms_error_cold": f"{rms(alone_cold):.3f}",
                        "rms_error_hot": f"{rms(alone_hot):.3f}",
                        "rms_error_joint": f"{rms(joint):.3f}",
                        "rms_joint_minus_cold": f"{rms(joint - alone_cold):.3f}",
                        "rms_joint_minus_hot": f"{rms(joint - alone_hot):.3f}",
                    }
                )
    return rows


def gaussian_choice(ratio: float, reach: float, *, logarithmic: bool) -> bool:
    """Say whether two Gaussian populations settle on the cold one's answer.

    Each population's pointwise estimates are the same at every velocity, and the
    two differ by a fixed amount. The minimum is then at one answer or the other.

    Args:
        ratio: Local number of cold stars divided by that of hot stars.
        reach: alpha times the scale of the loss's rate at v = σ_cold for equal local
            numbers, as a number without units.
        logarithmic: Use the rate of change of ln f in place of f.
    """
    hotter = HOT_SIGMA_KMS / COLD_SIGMA_KMS
    x = np.linspace(-8, 8, 4001)
    shape = np.exp(-(x**2) / 2)

    def cost(share: float, width: float) -> float:
        """Return the loss from moving one population off its own answer."""
        rate = np.abs(x) / width * (1.0 if logarithmic else shape * share / width)
        return float((share * shape * np.arcsinh(reach * rate)).sum())

    return cost(ratio, 1.0) > cost(1.0, hotter)


def gaussian_rows() -> list[dict]:
    """Find the smallest share of cold stars that still decides the answer."""
    rows = []
    for logarithmic in (False, True):
        for reach in (1e-3, 0.1, 1.0, 10.0, 1e3):
            low, high = 1e-3, 1e3
            for _ in range(60):
                middle = np.sqrt(low * high)
                if gaussian_choice(middle, reach, logarithmic=logarithmic):
                    high = middle
                else:
                    low = middle
            rows.append(
                {
                    "rate": "d(ln f)/dt" if logarithmic else "df/dt",
                    "reach": reach,
                    "cold_per_hot_star_at_switch": f"{high:.3f}",
                }
            )
    return rows


def write_csv(path: Path, rows: list[dict]) -> None:
    """Write rows of a table, and print them."""
    with path.open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(f"\n{path}\n" + ",".join(rows[0]))
    for row in rows:
        print(",".join(str(value) for value in row.values()))


def compare_early(values: dict[str, float]) -> list[dict]:
    """Set each early figure beside the package's value."""
    return [
        {
            "quantity": name,
            "early": early,
            "package": f"{values[name]:.4f}",
            "matches": bool(abs(values[name] - early) <= rounding + NUMERICAL_LIMIT),
        }
        for name, (early, rounding) in EARLY.items()
    ]


def main() -> None:
    """Run every part and write the results."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=Path("results"))
    output_dir = parser.parse_args().output_dir
    output_dir.mkdir(parents=True, exist_ok=True)

    with ProcessPoolExecutor(max_workers=min(4, available_cpus())) as pool:
        early = [pool.submit(partial(early_values, name)) for name in KICKS]
        gravity = pool.submit(self_gravity_value)
        spacing = pool.submit(free_density_spacing)
        weights = [pool.submit(partial(weight_rows, name)) for name in KICKS]
        values = gravity.result()
        correlations = []
        for future in early:
            found, rows = future.result()
            values |= found
            correlations += rows
        shared = [row for future in weights for row in future.result()]
    for name, rows in {
        "early": compare_early(values),
        "free_density_spacing": spacing.result(),
        "correlations": correlations,
        "loss_weights": shared,
        "gaussian_weights": gaussian_rows(),
    }.items():
        write_csv(output_dir / f"diagnostic_checks_{name}.csv", rows)
    metadata = run_metadata(
        {
            "grids": {
                "early": asdict(GRID),
                "self_gravity": asdict(SELF_GRAVITY),
                "loss_weights": asdict(WEIGHT_GRID),
            },
            "heights_pc": HEIGHTS,
            "window_myr": WINDOW,
            "alphas_myr": ALPHAS,
            "potential": asdict(DiscHaloPotential()),
            "disc": asdict(SelfGravitatingDisc()),
        },
        seed=None,
    )
    record = output_dir / "diagnostic_checks.json"
    record.write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {record}")


if __name__ == "__main__":
    main()
