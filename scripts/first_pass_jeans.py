"""Run the first-pass Jeans estimate on mock stars, and on the real sample.

Both go through ``estimate_window``. The mock is a steady state with a known
acceleration, seen through Gaia-like measurements, with as many stars in each
window as the real sample. The choices are in docs/methods/first-pass-jeans.md.

The mock needs no data. For --real, first run fetch_development_slice.py with and
without --velocities, and select_first_pass_sample.py. The real result supports
no claim about gravity, because selection is not modelled.

Usage: uv run python scripts/first_pass_jeans.py [--real] [--repeats N] [--seed S]
           [--data-dir data] [--output-dir results]
"""

import argparse
import csv
import json
from collections.abc import Mapping
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict
from pathlib import Path

import numpy as np
from numpy.typing import NDArray
from select_first_pass_sample import WINDOW_CENTRES_PC, WINDOW_HALF_WIDTH_PC, match

from dualgrav.compute import available_cpus
from dualgrav.estimators import isothermal_window_truth, jeans_from_stars
from dualgrav.kinematics import (
    CORRELATIONS,
    SUN_VERTICAL_VELOCITY_KMS,
    vertical_velocity,
    vertical_velocity_variance,
)
from dualgrav.mock import MeasurementErrors, draw_isothermal, observe
from dualgrav.potentials import DiscHaloPotential
from dualgrav.provenance import load_input, run_metadata
from dualgrav.sample import (
    HEIGHT_RANGE_PC,
    PLANAR_DISTANCE_RANGE_PC,
    galactic_position,
)
from dualgrav.units import KMS_TO_PC_PER_MYR

POTENTIAL = DiscHaloPotential()
ESTIMATORS = {"jeans_central": True, "jeans_raw": False}
"""Whether each estimator subtracts the mean velocity."""

# The mock. Dispersions are those in docs/study/data.md for a chemical split.
MOCK_SIGMA_KMS = {"low_alpha": 19.0, "high_alpha": 37.0}
MOCK_HORIZONTAL_SIGMA_KMS = {"low_alpha": 35.0, "high_alpha": 60.0}
# Tier 2 stars in each window, from docs/methods/sample.md.
MOCK_STARS_IN_WINDOW = {
    "low_alpha": (2_297, 15_188, 20_059, 3_483),
    "high_alpha": (855, 1_274, 1_283, 1_051),
}
MOCK_ERRORS = {
    "perfect": MeasurementErrors(),
    "with_errors": MeasurementErrors(
        parallax=0.02, proper_motion=0.02, radial_velocity=1.5
    ),
}
# Wider than the sample, so that errors move stars across its edges.
MOCK_PLANAR_RANGE_PC = (400.0, 2400.0)

POPULATIONS = tuple(MOCK_SIGMA_KMS)
VELOCITY_ARGUMENTS = ("ra", "dec", "parallax", "pmra", "pmdec")
ERROR_ARGUMENTS = (
    "parallax_error",
    "pmra_error",
    "pmdec_error",
    "radial_velocity_error",
)


def estimate_window(
    stars: Mapping[str, NDArray[np.float64]],
    height: float,
    subtract_mean: bool,
    correct_errors: bool = True,
) -> tuple[float, float]:
    """Estimate the acceleration near one height from Gaia measurements.

    Args:
        stars: Gaia columns, with a corrected parallax. The stars must already
            have passed the cuts. Correlations between errors are optional.
        height: Centre of the window in pc.
        subtract_mean: Whether to subtract the mean velocity.
        correct_errors: Whether to subtract the variance of velocity errors.

    Returns:
        The acceleration and its standard error, in km/s/Myr.
    """
    _, z = galactic_position(stars["parallax"], stars["l"], stars["b"])
    v = vertical_velocity(
        stars["ra"],
        stars["dec"],
        stars["parallax"],
        stars["pmra"],
        stars["pmdec"],
        stars["radial_velocity"],
    )
    variance = vertical_velocity_variance(
        stars["ra"],
        stars["dec"],
        stars["parallax"],
        stars["pmra"],
        stars["pmdec"],
        *(stars[name] for name in ERROR_ARGUMENTS),
        **{name: stars[name] for name in CORRELATIONS if name in stars},
    )
    estimate, error = jeans_from_stars(
        z,
        v * KMS_TO_PC_PER_MYR,
        height,
        WINDOW_HALF_WIDTH_PC,
        subtract_mean=subtract_mean,
        noise_variance=variance * KMS_TO_PC_PER_MYR**2 if correct_errors else None,
    )
    return estimate / KMS_TO_PC_PER_MYR, error / KMS_TO_PC_PER_MYR


def pool_size(population: str) -> int:
    """Return enough mock stars to fill every window, with 30% to spare."""
    sigma = MOCK_SIGMA_KMS[population] * KMS_TO_PC_PER_MYR
    z = np.linspace(-20_000.0, 20_000.0, 40_001)
    density = np.exp(-POTENTIAL.potential(z) / sigma**2)
    density /= density.sum()
    low, high = PLANAR_DISTANCE_RANGE_PC
    wide_low, wide_high = MOCK_PLANAR_RANGE_PC
    area = (high**2 - low**2) / (wide_high**2 - wide_low**2)
    needed = [
        count / (area * density[np.abs(z - height) < WINDOW_HALF_WIDTH_PC].sum())
        for height, count in zip(
            WINDOW_CENTRES_PC, MOCK_STARS_IN_WINDOW[population], strict=True
        )
    ]
    return round(1.3 * max(needed))


def mock_estimates(seed: np.random.SeedSequence) -> NDArray[np.float64]:
    """Make one mock of each population, and estimate every window.

    Returns:
        Estimates and standard errors in km/s/Myr, with axes (measurement
        errors, population, height, estimator, 2).
    """
    rng = np.random.default_rng(seed)
    result = np.empty(
        (len(MOCK_ERRORS), len(POPULATIONS), len(WINDOW_CENTRES_PC), 2, 2)
    )
    for j, population in enumerate(POPULATIONS):
        drawn = draw_isothermal(
            pool_size(population), MOCK_SIGMA_KMS[population], POTENTIAL, rng
        )
        for i, errors in enumerate(MOCK_ERRORS.values()):
            seen = observe(
                drawn,
                MOCK_HORIZONTAL_SIGMA_KMS[population],
                errors,
                rng,
                MOCK_PLANAR_RANGE_PC,
            )
            distance, z = galactic_position(seen["parallax"], seen["l"], seen["b"])
            low, high = PLANAR_DISTANCE_RANGE_PC
            in_area = (distance > low) & (distance < high)
            for k, height in enumerate(WINDOW_CENTRES_PC):
                inside = in_area & (np.abs(z - height) < WINDOW_HALF_WIDTH_PC)
                wanted = MOCK_STARS_IN_WINDOW[population][k]
                rows = np.flatnonzero(inside)[:wanted]
                if rows.size < wanted:
                    raise RuntimeError(f"too few mock stars at {height} pc")
                stars = {name: values[rows] for name, values in seen.items()}
                for m, subtract_mean in enumerate(ESTIMATORS.values()):
                    result[i, j, k, m] = estimate_window(stars, height, subtract_mean)
    return result


def summarise_mock(results: NDArray[np.float64]) -> list[dict[str, object]]:
    """Compare repeated mocks with the true acceleration, one row per window."""
    n_repeats = len(results)
    rows = []
    for i, errors in enumerate(MOCK_ERRORS):
        for j, population in enumerate(POPULATIONS):
            for k, height in enumerate(WINDOW_CENTRES_PC):
                truth = (
                    isothermal_window_truth(
                        POTENTIAL,
                        MOCK_SIGMA_KMS[population] * KMS_TO_PC_PER_MYR,
                        height,
                        WINDOW_HALF_WIDTH_PC,
                    )
                    / KMS_TO_PC_PER_MYR
                )
                for m, estimator in enumerate(ESTIMATORS):
                    estimates, quoted = results[:, i, j, k, m].T
                    scatter = estimates.std(ddof=1)
                    bias = estimates.mean() - truth
                    bias_error = scatter / np.sqrt(n_repeats)
                    within = np.abs(estimates - truth) < quoted
                    rows.append(
                        {
                            "measurements": errors,
                            "population": population,
                            "height_pc": height,
                            "estimator": estimator,
                            "stars": MOCK_STARS_IN_WINDOW[population][k],
                            "true_acceleration": f"{truth:.4f}",
                            "first_estimate": f"{estimates[0]:.4f}",
                            "first_standard_error": f"{quoted[0]:.4f}",
                            "mean_bias": f"{bias:.4f}",
                            "mean_bias_error": f"{bias_error:.4f}",
                            "scatter": f"{scatter:.4f}",
                            "mean_standard_error": f"{quoted.mean():.4f}",
                            "share_within_one_standard_error": f"{within.mean():.3f}",
                            # Limits fixed in docs/methods/first-pass-jeans.md.
                            "recovered": bool(
                                abs(bias) < 4 * bias_error
                                if errors == "perfect"
                                else abs(bias) < quoted.mean()
                            ),
                        }
                    )
    return rows


def load_tier(data_dir: Path, tier: str) -> dict[str, NDArray]:
    """Join the selected stars of one tier to their velocities."""
    selected = load_input(data_dir / f"first_pass_{tier}.npz")
    velocities = load_input(data_dir / "slice_velocities.npy")
    if not set(CORRELATIONS) <= set(velocities.dtype.names):
        raise ValueError(
            "slice_velocities.npy has no error correlations. Delete it, and run "
            "fetch_development_slice.py --velocities again"
        )
    rows, velocity_rows = match(selected, velocities)
    if rows.size != selected["source_id"].size:
        raise ValueError("Some selected stars have no velocity")
    moving = velocities[velocity_rows]
    stars = {name: moving[name] for name in moving.dtype.names}
    stars |= {
        "l": selected["l_deg"][rows],
        "b": selected["b_deg"][rows],
        "parallax": selected["parallax_corrected_mas"][rows],
        "parallax_error": selected["parallax_error_mas"][rows],
    }
    stars |= {name: selected[name][rows] for name in POPULATIONS}
    _, height = galactic_position(stars["parallax"], stars["l"], stars["b"])
    if not np.allclose(height, selected["height_pc"][rows]):
        raise ValueError("Heights do not match the selected sample")
    for name in (
        *VELOCITY_ARGUMENTS,
        "radial_velocity",
        *ERROR_ARGUMENTS,
        *CORRELATIONS,
    ):
        if not np.isfinite(stars[name]).all():
            raise ValueError(f"Some selected stars have no {name}")
    return stars


def exploratory_columns(
    z: NDArray[np.float64], v: NDArray[np.float64], height: float, name: str
) -> dict[str, object]:
    """Show what drives an estimate. Added after the first real result was seen.

    The density part is the estimate if every star had the same dispersion, so
    that only the fall in star numbers with height matters. The counts are in four
    equal steps of height, starting nearest the plane.
    """
    slope, intercept = np.polyfit(z, v, 1)
    spread = np.full(z.size, (v - slope * z - intercept).std() * KMS_TO_PC_PER_MYR)
    density_part, _ = jeans_from_stars(
        z, spread, height, WINDOW_HALF_WIDTH_PC, subtract_mean=False
    )
    offset = np.sign(height) * (z - height) / WINDOW_HALF_WIDTH_PC
    counts = np.histogram(offset, np.linspace(-1, 1, 5))[0]
    return {
        f"{name}_density_part": f"{density_part / KMS_TO_PC_PER_MYR:.4f}",
        f"{name}_counts_away_from_plane": " ".join(str(count) for count in counts),
    }


def real_rows(stars: dict[str, NDArray], tier: str) -> list[dict[str, object]]:
    """Estimate every window for both populations, and the difference."""
    _, z = galactic_position(stars["parallax"], stars["l"], stars["b"])
    v = vertical_velocity(
        stars["ra"],
        stars["dec"],
        stars["parallax"],
        stars["pmra"],
        stars["pmdec"],
        stars["radial_velocity"],
    )
    noise = vertical_velocity_variance(
        stars["ra"],
        stars["dec"],
        stars["parallax"],
        stars["pmra"],
        stars["pmdec"],
        *(stars[name] for name in (*ERROR_ARGUMENTS, *CORRELATIONS)),
    )
    rows = []
    for height in WINDOW_CENTRES_PC:
        window = np.abs(z - height) < WINDOW_HALF_WIDTH_PC
        for estimator, subtract_mean in ESTIMATORS.items():
            for corrected in (True, False):
                row: dict[str, object] = {
                    "tier": tier,
                    "height_pc": height,
                    "estimator": estimator,
                    "velocity_errors_subtracted": corrected,
                }
                values = {}
                for name in POPULATIONS:
                    member = window & stars[name]
                    chosen = {
                        key: stars[key][member]
                        for key in (
                            "l",
                            "b",
                            *VELOCITY_ARGUMENTS,
                            "radial_velocity",
                            *ERROR_ARGUMENTS,
                            *CORRELATIONS,
                        )
                    }
                    values[name] = estimate_window(
                        chosen, height, subtract_mean, corrected
                    )
                    speeds = v[member]
                    row |= {
                        f"{name}_stars": int(member.sum()),
                        f"{name}_mean_v_kms": f"{speeds.mean():.2f}",
                        f"{name}_sigma_kms": f"{speeds.std(ddof=1):.2f}",
                        f"{name}_rms_velocity_error_kms": (
                            f"{np.sqrt(noise[member].mean()):.2f}"
                        ),
                        f"{name}_estimate": f"{values[name][0]:.4f}",
                        f"{name}_standard_error": f"{values[name][1]:.4f}",
                    } | exploratory_columns(z[member], speeds, height, name)
                low, high = values["low_alpha"], values["high_alpha"]
                # The populations share no stars, so their errors are independent.
                row["low_minus_high"] = f"{low[0] - high[0]:.4f}"
                row["difference_standard_error"] = f"{np.hypot(low[1], high[1]):.4f}"
                rows.append(row)
    return rows


def write(
    path: Path, rows: list[dict[str, object]], parameters: dict, seed: int | None
) -> None:
    """Write a table, and its metadata beside it."""
    with path.open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    record = path.with_suffix(".json")
    metadata = run_metadata(parameters, seed)
    record.write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {path}\nWrote {record}")


def main() -> None:
    """Run the mock, or the real sample with --real."""
    parser = argparse.ArgumentParser(description="Run the first-pass Jeans estimate.")
    parser.add_argument("--real", action="store_true")
    parser.add_argument("--repeats", type=int, default=400)
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--data-dir", type=Path, default=Path("data"))
    parser.add_argument("--output-dir", type=Path, default=Path("results"))
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    parameters: dict[str, object] = {
        "window_centres_pc": WINDOW_CENTRES_PC,
        "window_half_width_pc": WINDOW_HALF_WIDTH_PC,
        "height_range_pc": HEIGHT_RANGE_PC,
        "planar_distance_range_pc": PLANAR_DISTANCE_RANGE_PC,
        "sun_vertical_velocity_kms": SUN_VERTICAL_VELOCITY_KMS,
        "estimators": list(ESTIMATORS),
        "acceleration_unit": "km/s/Myr",
    }
    if args.real:
        rows = []
        for tier in ("tier2", "tier1"):
            rows += real_rows(load_tier(args.data_dir, tier), tier)
        write(args.output_dir / "first_pass_jeans.csv", rows, parameters, None)
        return

    seeds = np.random.SeedSequence(args.seed).spawn(args.repeats)
    with ProcessPoolExecutor(available_cpus()) as pool:
        results = np.array(list(pool.map(mock_estimates, seeds, chunksize=5)))
    parameters |= {
        "potential": {"type": type(POTENTIAL).__name__, **asdict(POTENTIAL)},
        "sigma_kms": MOCK_SIGMA_KMS,
        "horizontal_sigma_kms": MOCK_HORIZONTAL_SIGMA_KMS,
        "stars_in_window": MOCK_STARS_IN_WINDOW,
        "stars_drawn": {name: pool_size(name) for name in POPULATIONS},
        "measurement_errors": {k: asdict(v) for k, v in MOCK_ERRORS.items()},
        "planar_range_drawn_pc": MOCK_PLANAR_RANGE_PC,
        "repeats": args.repeats,
    }
    write(
        args.output_dir / "first_pass_mock.csv",
        summarise_mock(results),
        parameters,
        args.seed,
    )


if __name__ == "__main__":
    main()
