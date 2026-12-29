"""Check the velocity test (model 8), and measure its noise and its predictions.

The definitions, cases and pass marks are fixed in docs/methods/velocity-test.md. The
kicked runs are a trial of the method. They are not the held-out runs of Stage 1.

Usage: uv run python scripts/velocity_test_table.py [--output-dir results]
"""

import argparse
import csv
import json
from collections.abc import Callable
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict, replace
from pathlib import Path

import numpy as np
from numpy.typing import NDArray

from dualgrav.compute import available_cpus
from dualgrav.disturbances import Kick, breathing_kick, mixed_kick, uniform_kick
from dualgrav.metrics import rms
from dualgrav.mock import draw_isothermal
from dualgrav.populations import COLD_SIGMA_KMS, HOT_SIGMA_KMS, isothermal
from dualgrav.potentials import DiscHaloPotential, Potential
from dualgrav.provenance import run_metadata
from dualgrav.selfgravity import SelfGravitatingDisc, evolve, follow_populations
from dualgrav.simulation import Grid
from dualgrav.units import KMS_TO_PC_PER_MYR
from dualgrav.velocitytest import VelocityTest, expected_velocity_test, velocity_test

CENTRES = (400.0, 800.0)
HALF_WIDTH = 200.0
HEIGHT_STEP = 20.0
SIGMAS = {"cold": COLD_SIGMA_KMS, "hot": HOT_SIGMA_KMS}
SAMPLES = ("cold", "hot", "combined")
PREDICTORS = (*SAMPLES, "difference")
SHIFTED = ("combined", "difference")
"""Predictors that are not zero in a steady state, because the two populations
have different mean heights in the window. Each is also scored with its steady
value removed. This was added after the first run."""
OFFSET_REMOVED = " minus steady"
STAR_NUMBERS = (2_500, 35_000, 350_000)
"""Stars on both sides of the plane together."""
STEADY_LIMIT = 0.002
MAX_SIGMAS = 4.0
MOCK_STARS = 2_000
MOCK_REPEATS = 400
SEED = 1
GRID = Grid(v_max=240.0, n_v=601, dt=0.5, t_max=300.0, t_output=10.0)
FIRST_TIME = 100.0
Case = tuple[str, float, float]
"""Kind of kick, amplitude in km/s, and scale height in pc."""
TRAINING: tuple[Case, ...] = (
    ("breathing", 5.0, 250.0),
    ("breathing", 5.0, 1000.0),
    ("mixed", 5.0, 250.0),
    ("mixed", 5.0, 1000.0),
)
TEST: tuple[Case, ...] = (
    ("breathing", 3.0, 500.0),
    ("mixed", 3.0, 500.0),
    ("uniform", 3.0, 0.0),
)


def make_kick(case: Case) -> Kick:
    """Return the kick for a case."""
    kind, amplitude, scale = case
    if kind == "uniform":
        return uniform_kick(amplitude)
    return {"breathing": breathing_kick, "mixed": mixed_kick}[kind](amplitude, scale)


def window_heights(centre: float) -> NDArray[np.float64]:
    """Return evenly spaced heights across one window, including both edges."""
    n_heights = round(2 * HALF_WIDTH / HEIGHT_STEP) + 1
    return np.linspace(centre - HALF_WIDTH, centre + HALF_WIDTH, n_heights)


def apply_test(
    densities: dict[str, NDArray[np.float64]],
    heights: NDArray[np.float64],
    velocities: NDArray[np.float64],
    n_stars: int,
) -> dict[str, VelocityTest]:
    """Test each sample. The combined one has equal numbers of both in the window."""
    shares = {name: f / f.sum() for name, f in densities.items()}
    shares["combined"] = shares["cold"] + shares["hot"]
    return {
        name: expected_velocity_test(shares[name], heights, velocities, n_stars)
        for name in SAMPLES
    }


def steady_rows() -> list[dict]:
    """Measure the noise-free signal with no kick, in both potentials."""
    potentials: dict[str, Potential] = {
        "fixed": DiscHaloPotential(),
        "self-gravity": SelfGravitatingDisc().equilibrium(),
    }
    rows = []
    for potential_name, potential in potentials.items():
        for centre in CENTRES:
            heights = window_heights(centre)
            densities = {
                name: isothermal(heights[:, None], GRID.velocities, sigma, potential)
                for name, sigma in SIGMAS.items()
            }
            for name, result in apply_test(
                densities, heights, GRID.velocities, 1
            ).items():
                signal = result.signal / KMS_TO_PC_PER_MYR
                row = {
                    "potential": potential_name,
                    "height_pc": centre,
                    "sample": name,
                    "slow_kms_per_myr": f"{result.slow / KMS_TO_PC_PER_MYR:.4f}",
                    "fast_kms_per_myr": f"{result.fast / KMS_TO_PC_PER_MYR:.4f}",
                    "signal_kms_per_myr": f"{signal:.4f}",
                    "passes": "" if name == "combined" else abs(signal) < STEADY_LIMIT,
                }
                for n_stars in STAR_NUMBERS:
                    # Averaging two sides with N/2 stars each gives the error for N.
                    scale = KMS_TO_PC_PER_MYR * np.sqrt(n_stars)
                    row[f"signal_error_{n_stars}"] = (
                        f"{result.signal_error / scale:.4f}"
                    )
                    row[f"jeans_error_{n_stars}"] = f"{result.jeans_error / scale:.4f}"
                rows.append(row)
    return rows


def mock_rows() -> list[dict]:
    """Compare the standard error with the scatter of random steady samples."""
    rng = np.random.default_rng(SEED)
    potential = DiscHaloPotential()
    rows = []
    for name, sigma in SIGMAS.items():
        for centre in CENTRES:
            fine = np.linspace(-6000, 6000, 12_001)
            number = np.exp(
                -potential.potential(fine) / (sigma * KMS_TO_PC_PER_MYR) ** 2
            )
            inside = np.abs(fine - centre) < HALF_WIDTH
            n_drawn = round(MOCK_STARS * number.sum() / number[inside].sum())
            results = []
            for _ in range(MOCK_REPEATS):
                stars = draw_isothermal(n_drawn, sigma, potential, rng)
                results.append(velocity_test(stars.z, stars.v, centre, HALF_WIDTH))
            signals = np.array([result.signal for result in results])
            scatter = signals.std(ddof=1)
            quoted = rms([result.signal_error for result in results])
            offset = signals.mean() / (scatter / np.sqrt(MOCK_REPEATS))
            ratio = quoted / scatter
            allowed = MAX_SIGMAS / np.sqrt(2 * MOCK_REPEATS)
            rows.append(
                {
                    "sample": name,
                    "height_pc": centre,
                    "mean_signal_in_standard_errors": f"{offset:.2f}",
                    "scatter_kms_per_myr": f"{scatter / KMS_TO_PC_PER_MYR:.4f}",
                    "error_over_scatter": f"{ratio:.3f}",
                    "passes": bool(
                        abs(offset) < MAX_SIGMAS and abs(ratio - 1) < allowed
                    ),
                }
            )
    return rows


def steady_offsets(centre: float) -> tuple[float, float]:
    """Return the combined signal and the difference with no kick, in pc/Myr²."""
    heights, disc = window_heights(centre), SelfGravitatingDisc()
    tests = apply_test(
        {
            name: isothermal(
                heights[:, None], GRID.velocities, sigma, disc.equilibrium()
            )
            for name, sigma in SIGMAS.items()
        },
        heights,
        GRID.velocities,
        1,
    )
    return tests["combined"].signal, tests["cold"].jeans - tests["hot"].jeans


def follow(case: Case) -> dict[str, NDArray[np.float64]]:
    """Run one kick and return two-sided averages, by (time, centre).

    ``error`` is the true error of the hot population's Jeans estimate. The others
    are predictors, each with ``<name>_variance`` for one star in total. Units are
    km/s/Myr.
    """
    n_heights = window_heights(0.0).size
    if n_heights % 3 != 0:
        raise ValueError("window must have a multiple of 3 heights")
    heights = np.concatenate(
        [window_heights(side * centre) for centre in CENTRES for side in (1, -1)]
    )
    disc, kick = SelfGravitatingDisc(), make_kick(case)
    n_steps = round(GRID.t_max / GRID.dt)
    history = evolve(disc, kick, GRID.dt, n_steps)
    # Each run records z - dz, z and z + dz, so every third height is enough.
    grid = replace(GRID, dz=HEIGHT_STEP)
    run = follow_populations(disc, kick, history, heights[1::3], grid)
    densities = {
        name: run.snapshots[sigma].f.reshape(-1, heights.size, GRID.n_v)
        for name, sigma in SIGMAS.items()
    }
    times = run.snapshots[HOT_SIGMA_KMS].times
    selected = np.flatnonzero((times >= FIRST_TIME) & (times < GRID.t_max))
    simpson = np.where(np.arange(n_heights) % 2 == 1, 4.0, 2.0)
    simpson[[0, -1]] = 1.0
    keys = ("error", *PREDICTORS, *(f"{name}_variance" for name in PREDICTORS))
    output = {key: np.zeros((selected.size, len(CENTRES))) for key in keys}
    steady = np.array([steady_offsets(centre) for centre in CENTRES])
    for i_centre, centre in enumerate(CENTRES):
        for i_side, side in enumerate((1, -1)):
            start = (2 * i_centre + i_side) * n_heights
            part = slice(start, start + n_heights)
            z = heights[part]
            kernel = 1 - ((z - side * centre) / HALF_WIDTH) ** 2
            for row, i_time in enumerate(selected):
                here = {name: f[i_time, part] for name, f in densities.items()}
                tests = apply_test(here, z, GRID.velocities, 1)
                step = round(times[i_time] / GRID.dt)
                truth = np.average(
                    history.acceleration(z, step),
                    weights=simpson * kernel * here["hot"].sum(axis=-1),
                )
                # The average over the two sides is (north - south) / 2.
                cell = (row, i_centre)
                output["error"][cell] += side * (tests["hot"].jeans - truth) / 2
                for name in SAMPLES:
                    output[name][cell] += side * tests[name].signal / 2
                    # Each side has half the stars, so a variance of 2 per star.
                    output[f"{name}_variance"][cell] += (
                        tests[name].signal_error ** 2 / 2
                    )
                gap = tests["cold"].jeans - tests["hot"].jeans
                output["difference"][cell] += side * gap / 2
                # Each population has half the stars again.
                output["difference_variance"][cell] += (
                    tests["cold"].jeans_error ** 2 + tests["hot"].jeans_error ** 2
                )
    for column, name in enumerate(SHIFTED):
        shifted = name + OFFSET_REMOVED
        output[shifted] = output[name] - steady[:, column]
        output[f"{shifted}_variance"] = output[f"{name}_variance"]
    return {
        key: values / KMS_TO_PC_PER_MYR ** (2 if key.endswith("variance") else 1)
        for key, values in output.items()
    }


def score_rows(
    training: list[dict[str, NDArray[np.float64]]],
    tests: dict[Case, dict[str, NDArray[np.float64]]],
) -> list[dict]:
    """Fit one factor per predictor on the training runs, and score the test runs.

    The residual is the RMS of (error - factor * predictor), averaged over the noise
    in the predictor.
    """
    rows = []
    for i_centre, centre in enumerate(CENTRES):

        def pooled(key: str, column: int = i_centre) -> NDArray[np.float64]:
            return np.concatenate([run[key][:, column] for run in training])

        for predictor in (*PREDICTORS, *(name + OFFSET_REMOVED for name in SHIFTED)):
            for n_stars in (None, *STAR_NUMBERS):
                per_star = 0.0 if n_stars is None else 1 / n_stars
                signal = pooled(predictor)
                variance = pooled(f"{predictor}_variance") * per_star
                factor = (pooled("error") @ signal) / (signal**2 + variance).sum()
                for case, run in tests.items():
                    error, value = (
                        run[key][:, i_centre] for key in ("error", predictor)
                    )
                    noise = run[f"{predictor}_variance"][:, i_centre] * per_star
                    residual = np.sqrt(
                        np.mean((error - factor * value) ** 2 + factor**2 * noise)
                    )
                    rows.append(
                        {
                            "kick": case[0],
                            "height_pc": centre,
                            "predictor": predictor,
                            "n_stars": n_stars or "no noise",
                            "factor": f"{factor:.3f}",
                            "rms_predictor": f"{rms(value):.4f}",
                            "rms_noise": f"{np.sqrt(noise.mean()):.4f}",
                            "rms_error": f"{rms(error):.4f}",
                            "rms_residual": f"{residual:.4f}",
                            "error_recovered": f"{1 - residual / rms(error):.3f}",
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


def main() -> None:
    """Run every part and write the results."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=Path("results"))
    output_dir = parser.parse_args().output_dir
    output_dir.mkdir(parents=True, exist_ok=True)

    parts: dict[str, Callable[[], list[dict]]] = {
        "steady": steady_rows,
        "mock": mock_rows,
    }
    with ProcessPoolExecutor(max_workers=min(4, available_cpus())) as pool:
        futures = {name: pool.submit(part) for name, part in parts.items()}
        runs = dict(
            zip((*TRAINING, *TEST), pool.map(follow, (*TRAINING, *TEST)), strict=True)
        )
        tables = {name: future.result() for name, future in futures.items()}
    tables["score"] = score_rows(
        [runs[case] for case in TRAINING], {case: runs[case] for case in TEST}
    )
    for name, rows in tables.items():
        write_csv(output_dir / f"velocity_test_{name}.csv", rows)
    metadata = run_metadata(
        {
            "grid": asdict(GRID),
            "centres_pc": CENTRES,
            "half_width_pc": HALF_WIDTH,
            "height_step_pc": HEIGHT_STEP,
            "sigmas_kms": SIGMAS,
            "star_numbers": STAR_NUMBERS,
            "mock_stars": MOCK_STARS,
            "mock_repeats": MOCK_REPEATS,
            "first_time_myr": FIRST_TIME,
            "training_kicks": TRAINING,
            "test_kicks": TEST,
            "fixed_potential": asdict(DiscHaloPotential()),
            "disc": asdict(SelfGravitatingDisc()),
        },
        seed=SEED,
    )
    record = output_dir / "velocity_test.json"
    record.write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {record}")


if __name__ == "__main__":
    main()
