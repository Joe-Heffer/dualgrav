"""Measure parallax-error height smearing (Eddington broadening) up to the 10% cut.

The first-pass mock in ``first_pass_jeans.py`` tests a fixed parallax error of
0.02 mas (1 to 4% over 0.5 to 2 kpc). This script tests fractional parallax
errors up to the 10% sample cut (``MAX_PARALLAX_ERROR_FRACTION = 0.1``) and a
distance-dependent Gaia-like error reaching 10% at 2 kpc, reporting both the
per-population bias and the false low-alpha minus high-alpha difference in each
height window.

Usage: uv run python scripts/parallax_smearing_table.py [--repeats N]
           [--n-stars N] [--seed S] [--output-dir results]
"""

import argparse
import csv
import json
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict, dataclass
from itertools import repeat
from pathlib import Path

import numpy as np
from first_pass_jeans import (
    MOCK_HORIZONTAL_SIGMA_KMS,
    MOCK_SIGMA_KMS,
    POPULATIONS,
    POTENTIAL,
    estimate_window,
)
from numpy.typing import NDArray
from select_first_pass_sample import WINDOW_CENTRES_PC, WINDOW_HALF_WIDTH_PC

from dualgrav.compute import available_cpus
from dualgrav.estimators import isothermal_window_truth
from dualgrav.mock import MeasurementErrors, draw_isothermal, observe
from dualgrav.provenance import run_metadata
from dualgrav.sample import (
    MAX_PARALLAX_ERROR_FRACTION,
    PLANAR_DISTANCE_RANGE_PC,
    galactic_position,
)
from dualgrav.units import KMS_TO_PC_PER_MYR


@dataclass(frozen=True)
class SmearingCase:
    """One parallax-error regime and fractional parallax-error cut."""

    errors: MeasurementErrors
    max_parallax_error_fraction: float = MAX_PARALLAX_ERROR_FRACTION


CASES: dict[str, SmearingCase] = {
    "first_pass_0.02mas": SmearingCase(
        MeasurementErrors(parallax=0.02, proper_motion=0.02, radial_velocity=1.5)
    ),
    "frac_5pct": SmearingCase(
        MeasurementErrors(
            parallax_fraction=0.05, proper_motion=0.02, radial_velocity=1.5
        )
    ),
    "frac_8pct": SmearingCase(
        MeasurementErrors(
            parallax_fraction=0.08, proper_motion=0.02, radial_velocity=1.5
        )
    ),
    "frac_10pct_no_cut": SmearingCase(
        MeasurementErrors(
            parallax_fraction=0.10, proper_motion=0.02, radial_velocity=1.5
        ),
        max_parallax_error_fraction=1.0,
    ),
    "frac_10pct_cut10": SmearingCase(
        MeasurementErrors(
            parallax_fraction=0.10, proper_motion=0.02, radial_velocity=1.5
        ),
        max_parallax_error_fraction=0.10,
    ),
    "fixed_0.05mas_cut10": SmearingCase(
        MeasurementErrors(parallax=0.05, proper_motion=0.05, radial_velocity=1.5),
        max_parallax_error_fraction=0.10,
    ),
}
# Wide enough that 10% parallax errors move stars across both planar edges.
DRAWN_PLANAR_RANGE_PC = (300.0, 3000.0)


def run_repeat(seed: np.random.SeedSequence, n_stars: int) -> NDArray[np.float64]:
    """Run all parallax-error regimes once and return jeans_central estimates.

    Returns:
        Array of estimates in km/s/Myr with shape (case, population, height).
    """
    rng = np.random.default_rng(seed)
    out = np.empty((len(CASES), len(POPULATIONS), len(WINDOW_CENTRES_PC)))
    low, high = PLANAR_DISTANCE_RANGE_PC
    for j, population in enumerate(POPULATIONS):
        drawn = draw_isothermal(n_stars, MOCK_SIGMA_KMS[population], POTENTIAL, rng)
        for i, case in enumerate(CASES.values()):
            seen = observe(
                drawn,
                MOCK_HORIZONTAL_SIGMA_KMS[population],
                case.errors,
                rng,
                DRAWN_PLANAR_RANGE_PC,
            )
            parallax = seen["parallax"]
            good = (parallax > 0) & (
                seen["parallax_error"] < case.max_parallax_error_fraction * parallax
            )
            seen = {name: values[good] for name, values in seen.items()}
            distance, z = galactic_position(seen["parallax"], seen["l"], seen["b"])
            in_area = (distance > low) & (distance < high)
            for k, height in enumerate(WINDOW_CENTRES_PC):
                inside = in_area & (np.abs(z - height) < WINDOW_HALF_WIDTH_PC)
                stars = {name: values[inside] for name, values in seen.items()}
                out[i, j, k] = estimate_window(stars, height, subtract_mean=True)[0]
    return out


def summarise(results: NDArray[np.float64]) -> list[dict[str, object]]:
    """Summarise bias and false population difference per case and window."""
    n_repeats = len(results)
    truths = {
        (population, height): isothermal_window_truth(
            POTENTIAL,
            MOCK_SIGMA_KMS[population] * KMS_TO_PC_PER_MYR,
            height,
            WINDOW_HALF_WIDTH_PC,
        )
        / KMS_TO_PC_PER_MYR
        for population in POPULATIONS
        for height in WINDOW_CENTRES_PC
    }
    rows: list[dict[str, object]] = []
    for i, case_name in enumerate(CASES):
        for k, height in enumerate(WINDOW_CENTRES_PC):
            sign = -1.0 if height > 0 else 1.0
            row: dict[str, object] = {"case": case_name, "height_pc": height}
            pull_biases: dict[str, NDArray[np.float64]] = {}
            for j, population in enumerate(POPULATIONS):
                truth = truths[(population, height)]
                estimates = results[:, i, j, k]
                # Error is estimate minus truth; pull towards the plane is sign * a.
                bias = estimates - truth
                pull_bias = sign * bias
                pull_biases[population] = pull_bias
                true_pull = sign * truth
                bias_se = bias.std(ddof=1) / np.sqrt(n_repeats)
                pull_pct = 100 * pull_bias.mean() / true_pull
                row |= {
                    f"{population}_bias_kms_per_myr": f"{bias.mean():.4f}",
                    f"{population}_bias_se": f"{bias_se:.4f}",
                    f"{population}_pull_bias_pct": f"{pull_pct:.2f}",
                }
            diff = pull_biases["low_alpha"] - pull_biases["high_alpha"]
            ref_pull = sign * truths[("low_alpha", height)]
            row |= {
                "low_minus_high_pull_bias_kms_per_myr": f"{diff.mean():.4f}",
                "low_minus_high_se": f"{diff.std(ddof=1) / np.sqrt(n_repeats):.4f}",
                "low_minus_high_pct": f"{100 * diff.mean() / ref_pull:.2f}",
            }
            rows.append(row)
    return rows


def main() -> None:
    """Run the parallax-smearing mocks and write results."""
    parser = argparse.ArgumentParser(
        description="Test parallax-error height smearing up to the 10% cut."
    )
    parser.add_argument("--repeats", type=int, default=40)
    parser.add_argument("--n-stars", type=int, default=200_000)
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--output-dir", type=Path, default=Path("results"))
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)

    seeds = np.random.SeedSequence(args.seed).spawn(args.repeats)
    with ProcessPoolExecutor(available_cpus()) as pool:
        results = np.array(
            list(pool.map(run_repeat, seeds, repeat(args.n_stars), chunksize=1))
        )
    rows = summarise(results)
    table = args.output_dir / "parallax_smearing.csv"
    record = args.output_dir / "parallax_smearing.json"
    with table.open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    metadata = run_metadata(
        {
            "potential": {"type": type(POTENTIAL).__name__, **asdict(POTENTIAL)},
            "sigma_kms": MOCK_SIGMA_KMS,
            "horizontal_sigma_kms": MOCK_HORIZONTAL_SIGMA_KMS,
            "window_centres_pc": WINDOW_CENTRES_PC,
            "window_half_width_pc": WINDOW_HALF_WIDTH_PC,
            "planar_distance_range_pc": PLANAR_DISTANCE_RANGE_PC,
            "drawn_planar_range_pc": DRAWN_PLANAR_RANGE_PC,
            "n_stars_per_repeat": args.n_stars,
            "repeats": args.repeats,
            "estimator": "jeans_central",
            "cases": {
                name: {
                    "errors": asdict(case.errors),
                    "max_parallax_error_fraction": case.max_parallax_error_fraction,
                }
                for name, case in CASES.items()
            },
        },
        seed=args.seed,
    )
    record.write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {table}\nWrote {record}")


if __name__ == "__main__":
    main()
