"""Repeat the simulation of Banik, Widrow and Dodelson (2017), Figures 3, 9 and 11.

A disc in its own gravity and eight tracers start with a breathing mode. Each
tracer is then fitted as if it were steady. The assumptions, tolerances and rules are
in docs/methods/toy-models.md, under "Reproducing Banik et al.". They were fixed
before the first run.

Usage: uv run python scripts/banik_figures.py [--output-dir results]
"""

import argparse
import csv
import json
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict, dataclass
from pathlib import Path

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import minimize_scalar

from dualgrav.compute import available_cpus
from dualgrav.fullheight import fit_kuijken_gilmore
from dualgrav.orbitphase import (
    breathing_particles,
    disc_by_height,
    isothermal_by_height,
)
from dualgrav.potentials import KuijkenGilmorePotential
from dualgrav.provenance import run_metadata
from dualgrav.selfgravity import Table, evolve_particles, follow_particles
from dualgrav.units import KMS_TO_PC_PER_MYR, G

POTENTIAL = KuijkenGilmorePotential()
EPSILON, GAMMA = 0.2, np.pi / 2
SIGMAS = (20.0, 25.0, 30.0, 35.0, 40.0, 45.0, 50.0, 55.0)
MAIN_SIGMAS = (20.0, 35.0, 50.0)
TIMES = tuple(np.arange(0.0, 201.0, 25.0).tolist())
HEIGHT = 1100.0
FIT_REACH = 14_000.0
TRACER_REACH = 12_000.0
DISC_REACH = 39_000.0
FORCE_UNIT = 2 * np.pi * G
"""Divides an acceleration to give M⊙/pc², the unit of the paper's figures."""

ERROR_BARS = 3.0
SWING_TOLERANCE = 0.015
FINER_LIMIT = 0.1
"""Tolerances. Never change these after a run."""

FIGURE_11 = {
    50.0: (
        (75.57, 73.45, 71.98, 72.06, 72.72, 72.41, 72.83, 71.60),
        (0.82, 0.55, 0.57, 0.64, 0.66, 0.69, 0.72, 0.74),
    ),
    100.0: (
        (62.84, 62.07, 63.63, 64.09, 63.83, 65.19, 66.00, 65.80),
        (0.65, 0.47, 0.55, 0.57, 0.62, 0.66, 0.69, 0.70),
    ),
    150.0: (
        (75.06, 77.06, 77.87, 78.15, 77.23, 77.09, 75.64, 74.88),
        (0.80, 0.67, 0.69, 0.67, 0.69, 0.62, 0.67, 0.70),
    ),
    200.0: (
        (78.40, 72.77, 69.38, 66.92, 66.02, 65.56, 65.44, 65.01),
        (0.76, 0.57, 0.54, 0.54, 0.56, 0.62, 0.65, 0.70),
    ),
}
"""K at 1.1 kpc and its error bar in M⊙/pc², for each of ``SIGMAS``, by time."""

FIGURE_9 = {
    (20.0, 200.0): (19.91, 20.81),
    (20.0, 500.0): (44.44, 45.13),
    (20.0, 1100.0): (74.25, 75.86),
    (20.0, 2000.0): (98.49, 111.28),
    (35.0, 200.0): (20.93, 22.18),
    (35.0, 500.0): (47.19, 48.63),
    (35.0, 1100.0): (77.48, 78.83),
    (35.0, 2000.0): (100.48, 102.19),
    (50.0, 200.0): (21.53, 23.96),
    (50.0, 500.0): (47.11, 49.75),
    (50.0, 1100.0): (74.96, 76.29),
    (50.0, 2000.0): (97.90, 99.55),
}
"""Edges of the 68% band for K in M⊙/pc² at 150 Myr, by dispersion and height."""

FIGURE_3 = {
    ("height", 20.0): (0.067, -0.055, -0.010, 0.079, -0.068, 0.023, 0.046, -0.047),
    ("height", 35.0): (0.047, -0.017, -0.044, 0.038, 0.016, -0.042, 0.008, 0.024),
    ("height", 50.0): (0.055, -0.009, -0.043, 0.026, 0.042, -0.022, -0.023, 0.030),
    ("speed", 20.0): (-0.066, 0.060, 0.009, -0.071, 0.080, -0.025, -0.028, 0.057),
    ("speed", 35.0): (-0.051, 0.016, 0.037, -0.045, -0.012, 0.038, -0.018, -0.019),
    ("speed", 50.0): (-0.049, 0.017, 0.046, -0.024, -0.031, 0.030, 0.023, -0.025),
}
"""Fractional change in ⟨z²⟩ and ⟨v²⟩, every 25 Myr from 25 to 200 Myr."""


@dataclass(frozen=True)
class Settings:
    """Numerical settings."""

    dt: float = 0.5
    spacing: float = 10.0
    disc_particles: int = 400_000
    tracer_particles: int = 200_000

    def finer(self) -> "Settings":
        """Make every setting twice as fine."""
        return Settings(
            self.dt / 2,
            self.spacing / 2,
            self.disc_particles * 2,
            self.tracer_particles * 2,
        )

    @property
    def table(self) -> Table:
        """The disc thins out slowly with height, so the table must be long."""
        return Table(40_000.0, round(80_000 / self.spacing) + 1)


Moments = NDArray[np.float64]
"""Mean z² and v² of a tracer, with axes (time, moment)."""


def simulate_mode(
    epsilon: float, settings: Settings, sigmas: tuple[float, ...], fit: bool
) -> tuple[dict[float, Moments], list[dict]]:
    """Run the disc and its tracers, and fit each tracer if asked."""
    z, v, weight = breathing_particles(
        disc_by_height(POTENTIAL),
        POTENTIAL,
        epsilon,
        GAMMA,
        settings.disc_particles,
        DISC_REACH,
    )
    history = evolve_particles(
        z,
        v,
        POTENTIAL.surface_density * weight,
        POTENTIAL.halo_density,
        settings.dt,
        round(TIMES[-1] / settings.dt),
        settings.table,
    )
    every = round(TIMES[1] / settings.dt)
    moments, rows = {}, []
    for sigma in sigmas:
        z, v, weight = breathing_particles(
            isothermal_by_height(sigma, POTENTIAL),
            POTENTIAL,
            epsilon,
            GAMMA,
            settings.tracer_particles,
            TRACER_REACH,
        )
        found = []
        for i, (z_now, v_now) in enumerate(follow_particles(z, v, history, every)):
            found.append([weight @ z_now**2, weight @ v_now**2])
            if not fit or TIMES[i] % 50:
                continue
            model, fitted = fit_kuijken_gilmore(z_now, v_now, weight, FIT_REACH)
            for height in (200.0, 500.0, HEIGHT, 2000.0):
                truth = -float(history.acceleration(height, i * every))
                estimate = -float(model.acceleration(height))
                rows.append(
                    {
                        "epsilon": round(epsilon, 5),
                        "time_myr": TIMES[i],
                        "sigma_kms": sigma,
                        "height_pc": height,
                        "force_msun_per_pc2": round(estimate / FORCE_UNIT, 3),
                        "true_force_msun_per_pc2": round(truth / FORCE_UNIT, 3),
                        "error_percent": round(100 * (estimate / truth - 1), 3),
                        "fitted_sigma_kms": round(fitted / KMS_TO_PC_PER_MYR, 3),
                        "fitted_surface_density": round(model.surface_density, 3),
                        "fitted_scale_height_pc": round(model.scale_height, 1),
                        "fitted_halo_density": round(model.halo_density, 5),
                    }
                )
        moments[sigma] = np.array(found)
    return moments, rows


def swings(
    moments: dict[float, Moments], steady: dict[float, Moments]
) -> dict[tuple[str, float], NDArray[np.float64]]:
    """Return the fractional changes that Figure 3 shows, leaving out t = 0."""
    return {
        (name, sigma): moments[sigma][1:, i] / steady[sigma][0, i] - 1
        for sigma in MAIN_SIGMAS
        for i, name in enumerate(("height", "speed"))
    }


def fit_epsilon(settings: Settings, steady: dict[float, Moments]) -> float:
    """Find the ε that is closest to Figure 3 up to 100 Myr, by least squares."""

    def misfit(epsilon: float) -> float:
        moments, _ = simulate_mode(epsilon, settings, MAIN_SIGMAS, fit=False)
        model = swings(moments, steady)
        return sum(
            float(np.sum((model[key][:4] - np.array(FIGURE_3[key][:4])) ** 2))
            for key in FIGURE_3
        )

    result = minimize_scalar(
        misfit, bounds=(0.02, 0.4), method="bounded", options={"xatol": 1e-3}
    )
    return float(result.x)


def compare_swings(
    label: str, model: dict[tuple[str, float], NDArray[np.float64]]
) -> list[dict]:
    """Set the changes in spread beside Figure 3."""
    return [
        {
            "run": label,
            "quantity": name,
            "sigma_kms": sigma,
            "time_myr": time,
            "paper": paper,
            "this_model": round(float(value), 4),
            "matches": abs(value - paper) <= SWING_TOLERANCE,
        }
        for (name, sigma), papers in FIGURE_3.items()
        for time, paper, value in zip(
            TIMES[1:], papers, model[name, sigma], strict=True
        )
    ]


def compare_forces(label: str, rows: list[dict]) -> list[dict]:
    """Set the fitted forces beside Figures 9 and 11."""
    wanted = [
        ("9", 150.0, sigma, height, (low + high) / 2, (high - low) / 2)
        for (sigma, height), (low, high) in FIGURE_9.items()
    ] + [
        ("11", time, sigma, HEIGHT, value, bar)
        for time, (values, bars) in FIGURE_11.items()
        for sigma, value, bar in zip(SIGMAS, values, bars, strict=True)
    ]
    by_place = {
        (row["time_myr"], row["sigma_kms"], row["height_pc"]): row for row in rows
    }
    comparison = []
    for figure, time, sigma, height, paper, bar in wanted:
        value = by_place[time, sigma, height]["force_msun_per_pc2"]
        comparison.append(
            {
                "run": label,
                "figure": figure,
                "time_myr": time,
                "sigma_kms": sigma,
                "height_pc": height,
                "paper": round(paper, 3),
                "error_bar": round(bar, 3),
                "this_model": value,
                "error_bars_apart": round((value - paper) / bar, 2),
                "matches": abs(value - paper) <= ERROR_BARS * bar,
            }
        )
    return comparison


def compare_finer(label: str, rows: list[dict], finer: list[dict]) -> list[dict]:
    """List how far the force at 1.1 kpc moves when every setting is finer."""
    return [
        {
            "run": label,
            "time_myr": row["time_myr"],
            "sigma_kms": row["sigma_kms"],
            "force_msun_per_pc2": row["force_msun_per_pc2"],
            "change": round(
                abs(row["force_msun_per_pc2"] - other["force_msun_per_pc2"]), 3
            ),
        }
        for row, other in zip(rows, finer, strict=True)
        if row["height_pc"] == HEIGHT
    ]


def main_claim(rows: list[dict]) -> dict:
    """Judge the claim that populations agree better with each other."""
    errors = [
        row["error_percent"]
        for row in rows
        if row["time_myr"] == 150
        and row["height_pc"] == HEIGHT
        and row["sigma_kms"] in MAIN_SIGMAS
    ]
    mean, spread = float(np.mean(errors)), max(errors) - min(errors)
    return {
        "errors_percent": errors,
        "mean_percent": round(mean, 3),
        "spread_percent": round(spread, 3),
        "reproduced": all(5 <= error <= 15 for error in errors) and spread < mean / 2,
    }


def write_csv(path: Path, rows: list[dict]) -> None:
    """Write rows that share the same columns."""
    with path.open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(f"Wrote {path}")


def main() -> None:
    """Run every case and write the results."""
    parser = argparse.ArgumentParser(description="Repeat Banik et al. (2017).")
    parser.add_argument("--output-dir", type=Path, default=Path("results"))
    parser.add_argument("--workers", type=int, default=available_cpus())
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)

    settings = Settings()
    with ProcessPoolExecutor(args.workers) as pool:
        planned = pool.submit(simulate_mode, EPSILON, settings, SIGMAS, True)
        finer = pool.submit(simulate_mode, EPSILON, settings.finer(), SIGMAS, True)
        steady_run = pool.submit(simulate_mode, 0.0, settings, SIGMAS, True)
        steady, steady_rows = steady_run.result()
        fitted_epsilon = pool.submit(fit_epsilon, settings, steady).result()
        fitted = pool.submit(simulate_mode, fitted_epsilon, settings, SIGMAS, True)
        finer_fitted = pool.submit(
            simulate_mode, fitted_epsilon, settings.finer(), SIGMAS, True
        )
        runs = {"planned": planned.result(), "fitted": fitted.result()}
        finer_rows = {
            "planned": finer.result()[1],
            "fitted": finer_fitted.result()[1],
        }

    changes = [
        row
        for label, (_, rows) in runs.items()
        for row in compare_finer(label, rows, finer_rows[label])
    ]
    largest = {
        label: max(row["change"] for row in changes if row["run"] == label)
        for label in runs
    }
    write_csv(args.output_dir / "banik_finer.csv", changes)
    write_csv(
        args.output_dir / "banik_fits.csv",
        [
            {"run": label, **row}
            for label, rows in (
                ("steady", steady_rows),
                *((label, rows) for label, (_, rows) in runs.items()),
            )
            for row in rows
        ],
    )
    write_csv(
        args.output_dir / "banik_forces.csv",
        [
            row
            for label, (_, rows) in runs.items()
            for row in compare_forces(label, rows)
        ],
    )
    write_csv(
        args.output_dir / "banik_swings.csv",
        [
            row
            for label, (moments, _) in runs.items()
            for row in compare_swings(label, swings(moments, steady))
        ],
    )
    metadata = run_metadata(
        {
            "potential": asdict(POTENTIAL),
            "epsilon": EPSILON,
            "epsilon_fitted_to_figure_3": fitted_epsilon,
            "gamma_radians": GAMMA,
            "sigma_kms": SIGMAS,
            "settings": asdict(settings),
            "tracer_reach_pc": TRACER_REACH,
            "disc_reach_pc": DISC_REACH,
            "fit_reach_pc": FIT_REACH,
            "error_bars_allowed": ERROR_BARS,
            "swing_tolerance": SWING_TOLERANCE,
            "finer_limit_msun_per_pc2": FINER_LIMIT,
        },
        seed=None,
    )
    metadata["largest_change_when_finer_msun_per_pc2"] = largest
    metadata["numerically_converged"] = {
        label: change < FINER_LIMIT for label, change in largest.items()
    }
    metadata["main_claim"] = {
        label: main_claim(rows) for label, (_, rows) in runs.items()
    }
    record = args.output_dir / "banik.json"
    record.write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {record}")


if __name__ == "__main__":
    main()
