"""Make mock star samples and compare them with the noise-free model.

Cold and hot populations are drawn from the toy model in a steady state, and
after a uniform or breathing kick. The script saves the stars at one time, then
compares the two Jeans estimates from them with the noise-free ones.

Usage: uv run python scripts/make_mock.py [--n-stars N] [--seed S]
           [--time MYR] [--output-dir results]
"""

import argparse
import csv
import json
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict
from itertools import product, repeat
from pathlib import Path

import numpy as np

from dualgrav.compute import available_cpus
from dualgrav.disturbances import breathing_kick, no_kick, uniform_kick
from dualgrav.estimators import (
    jeans_central,
    jeans_from_stars,
    jeans_raw,
    window_average,
)
from dualgrav.mock import Stars, make_mock
from dualgrav.populations import COLD_SIGMA_KMS, HOT_SIGMA_KMS
from dualgrav.potentials import DiscHaloPotential
from dualgrav.provenance import run_metadata
from dualgrav.simulation import Grid, simulate
from dualgrav.units import KMS_TO_PC_PER_MYR

HEIGHTS = (-800.0, -400.0, 400.0, 800.0)
HALF_WIDTH = 100.0
HEIGHT_STEP = 5.0
KICK_AMPLITUDE_KMS = 5.0
BREATHING_SCALE_HEIGHT = 500.0
KICKS = {
    "steady": no_kick,
    "uniform": uniform_kick(KICK_AMPLITUDE_KMS),
    "breathing": breathing_kick(KICK_AMPLITUDE_KMS, BREATHING_SCALE_HEIGHT),
}
POPULATIONS = {"cold": COLD_SIGMA_KMS, "hot": HOT_SIGMA_KMS}
POTENTIAL = DiscHaloPotential()
# Each noise-free estimator, and whether it subtracts the mean velocity.
JEANS = {"jeans_central": (jeans_central, True), "jeans_raw": (jeans_raw, False)}


def in_kms(acceleration: float) -> str:
    """Format an acceleration in pc/Myr² as km/s/Myr."""
    return f"{acceleration / KMS_TO_PC_PER_MYR:.4f}"


def run_case(
    case: tuple[str, str], seed: np.random.SeedSequence, n_stars: int, time: float
) -> tuple[Stars, list[dict[str, object]]]:
    """Make one mock, and return its stars and a table row per height and estimator."""
    kick_name, population = case
    kick, sigma = KICKS[kick_name], POPULATIONS[population]
    grid = Grid(t_max=time, t_output=time)
    stars = make_mock(
        n_stars, sigma, kick, POTENTIAL, time, np.random.default_rng(seed), grid.dt
    )
    rows = []
    for height in HEIGHTS:
        n_heights = round(2 * HALF_WIDTH / HEIGHT_STEP) + 1
        z = np.linspace(height - HALF_WIDTH, height + HALF_WIDTH, n_heights)
        snapshots = simulate(sigma, kick, POTENTIAL, z, grid)
        truth = window_average(
            POTENTIAL.acceleration(z), snapshots, height, HALF_WIDTH
        )[-1]
        for name, (estimator, subtract_mean) in JEANS.items():
            smooth = estimator(snapshots.f, snapshots.velocities, snapshots.dz)
            noise_free = window_average(smooth, snapshots, height, HALF_WIDTH)[-1]
            estimate, error = jeans_from_stars(
                stars.z, stars.v, height, HALF_WIDTH, subtract_mean=subtract_mean
            )
            deviation = (estimate - noise_free) / error
            rows.append(
                {
                    "kick": kick_name,
                    "population": population,
                    "sigma_kms": sigma,
                    "estimator": name,
                    "height_pc": height,
                    "stars_in_window": int(
                        np.count_nonzero(np.abs(stars.z - height) < HALF_WIDTH)
                    ),
                    "true_acceleration_kms_per_myr": in_kms(truth),
                    "noise_free_estimate_kms_per_myr": in_kms(noise_free),
                    "mock_estimate_kms_per_myr": in_kms(estimate),
                    "mock_standard_error_kms_per_myr": in_kms(error),
                    "mock_minus_noise_free_in_standard_errors": f"{deviation:.2f}",
                }
            )
    return stars, rows


def main() -> None:
    """Make every mock and write the results."""
    parser = argparse.ArgumentParser(description="Make mock star samples.")
    parser.add_argument("--n-stars", type=int, default=1_000_000)
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--time", type=float, default=200.0, help="Myr after the kick")
    parser.add_argument("--output-dir", type=Path, default=Path("results"))
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)

    cases = list(product(KICKS, POPULATIONS))
    # Each case has its own random stream, so the number of workers has no effect.
    seeds = np.random.SeedSequence(args.seed).spawn(len(cases))
    workers = min(len(cases), available_cpus())
    with ProcessPoolExecutor(workers) as pool:
        results = list(
            pool.map(run_case, cases, seeds, repeat(args.n_stars), repeat(args.time))
        )

    metadata = run_metadata(
        {
            "potential": {"type": type(POTENTIAL).__name__, **asdict(POTENTIAL)},
            "grid": asdict(Grid(t_max=args.time, t_output=args.time)),
            "n_stars_per_case": args.n_stars,
            "time_myr": args.time,
            "heights_pc": HEIGHTS,
            "window_half_width_pc": HALF_WIDTH,
            "window_height_step_pc": HEIGHT_STEP,
            "sigma_kms": POPULATIONS,
            "cases": cases,
            "kick_amplitude_kms": KICK_AMPLITUDE_KMS,
            "breathing_scale_height_pc": BREATHING_SCALE_HEIGHT,
            "estimators": list(JEANS),
        },
        seed=args.seed,
    )
    stem = args.output_dir / "mock"
    sample, table, record = (
        stem.with_suffix(suffix) for suffix in (".npz", ".csv", ".json")
    )
    arrays = {}
    for (kick, population), (stars, _) in zip(cases, results, strict=True):
        arrays[f"{kick}_{population}_z_pc"] = stars.z.astype(np.float32)
        arrays[f"{kick}_{population}_v_kms"] = (stars.v / KMS_TO_PC_PER_MYR).astype(
            np.float32
        )
    np.savez(sample, allow_pickle=False, **arrays)
    rows = [row for _, case_rows in results for row in case_rows]
    with table.open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    record.write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    for path in (sample, table, record):
        print(f"Wrote {path}")


if __name__ == "__main__":
    main()
