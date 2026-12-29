"""Measure inputs for Null Test 2 from the slice, and check two first-pass choices.

It measures how the mix of low-α stars changes with distance from the Sun, and repeats
the first-pass estimates with corrected radial velocity errors and with a tighter
parallax cut. The choices are in docs/methods/null-test-2.md.

First run fetch_development_slice.py (alone and with --velocities), and
select_first_pass_sample.py.

Usage: uv run python scripts/slice_inputs.py [--draws 1000] [--seed 1]
           [--data-dir data] [--output-dir results]
"""

import argparse
from pathlib import Path

import numpy as np
from first_pass_jeans import (
    ERROR_ARGUMENTS,
    POPULATIONS,
    VELOCITY_ARGUMENTS,
    estimate_window,
    load_tier,
    write,
)
from null_test_2 import ASTROMETRY_FACTOR, SIGMA_KMS
from numpy.typing import NDArray
from select_first_pass_sample import WINDOW_CENTRES_PC, WINDOW_HALF_WIDTH_PC, match

from dualgrav.dustmap import healpix_nested
from dualgrav.kinematics import (
    CORRELATIONS,
    SUN_PLANAR_RADIUS_PC,
    vertical_velocity,
    vertical_velocity_variance,
)
from dualgrav.provenance import load_input
from dualgrav.sample import galactic_position, radial_velocity_error_factor
from dualgrav.units import KMS_TO_PC_PER_MYR

Array = NDArray[np.float64]
Table = dict[str, NDArray]

PATCH_NSIDE = 8
TIGHT_PARALLAX_ERROR = 0.05
COLUMNS = (
    "l",
    "b",
    *VELOCITY_ARGUMENTS,
    "radial_velocity",
    *ERROR_ARGUMENTS,
    *CORRELATIONS,
)


def mix_gradient(spread_slope: float) -> float:
    """Extra loss of the colder half per kpc that gives this change of spread.

    Args:
        spread_slope: Change per kpc in the mean square velocity, as a share of it.

    With equal halves of dispersions c and h, losing the colder half at a rate m
    raises the mean square velocity, (c² + h²) / 2, by m (h² - c²) / 4 per kpc.
    """
    cold, hot = (sigma**2 for sigma in SIGMA_KMS["low_alpha"])
    return spread_slope * 4 * (cold + hot) / 2 / (hot - cold)


def fit_spread(
    squares: Array, window: NDArray, depth: Array, radius: Array, distance: Array
) -> float:
    """Slope with distance from the Sun of the squared velocity over its window mean.

    Args:
        squares: Squared velocities less their error variance.
        window: Number of the window of each star, from 0.
        depth: Distance from the plane less that of the window's centre, in kpc.
        radius: Distance from the Galactic centre less the Sun's, in kpc.
        distance: Distance from the Sun in kpc.
    """
    present = np.unique(window)
    scaled = squares.copy()
    for k in present:
        scaled[window == k] /= squares[window == k].mean()
    inside = [(window == k).astype(float) for k in present]
    design = np.column_stack(
        [*inside, *(each * depth for each in inside), radius, distance]
    )
    return float(np.linalg.lstsq(design, scaled, rcond=None)[0][-1])


def windows_of(stars: Table, population: str) -> Table:
    """Each star of one population in each window, with what the fit needs."""
    _, z = galactic_position(stars["parallax"], stars["l"], stars["b"])
    v = vertical_velocity(
        *(stars[name] for name in (*VELOCITY_ARGUMENTS, "radial_velocity"))
    )
    factors: dict[str, float | Array] = dict.fromkeys(
        ERROR_ARGUMENTS, ASTROMETRY_FACTOR
    )
    factors["radial_velocity_error"] = radial_velocity_error_factor(stars["g_rvs"])
    noise = vertical_velocity_variance(
        *(stars[name] for name in VELOCITY_ARGUMENTS),
        *(stars[name] * factors[name] for name in ERROR_ARGUMENTS),
        *(stars[name] for name in CORRELATIONS),
    )
    distance = 1 / stars["parallax"]
    longitude = np.radians(stars["l"])
    planar = 1000 * distance * np.cos(np.radians(stars["b"]))
    radius = np.hypot(
        SUN_PLANAR_RADIUS_PC - planar * np.cos(longitude), planar * np.sin(longitude)
    )
    patch = healpix_nested(stars["l"], stars["b"], PATCH_NSIDE)
    parts: list[Table] = []
    for k, height in enumerate(WINDOW_CENTRES_PC):
        chosen = stars[population] & (np.abs(z - height) < WINDOW_HALF_WIDTH_PC)
        line = np.polyfit(z[chosen], v[chosen], 1)
        parts.append(
            {
                "squares": (v[chosen] - np.polyval(line, z[chosen])) ** 2
                - noise[chosen],
                "window": np.full(chosen.sum(), k),
                "depth": (np.abs(z[chosen]) - abs(height)) / 1000,
                "radius": (radius[chosen] - SUN_PLANAR_RADIUS_PC) / 1000,
                "distance": distance[chosen],
                "patch": patch[chosen],
            }
        )
    return {key: np.concatenate([p[key] for p in parts]) for key in parts[0]}


def mix_rows(stars: Table, draws: int, seed: int) -> list[dict[str, object]]:
    """Fit the change of mix, in all windows together and in each."""
    table = windows_of(stars, "low_alpha")
    names = ("squares", "window", "depth", "radius", "distance")
    patches = np.unique(table["patch"])
    members = [np.flatnonzero(table["patch"] == p) for p in patches]
    rng = np.random.default_rng(seed)
    rows: list[dict[str, object]] = []
    for label in ("all", *range(len(WINDOW_CENTRES_PC))):
        use = np.full(table["window"].size, True)
        if label != "all":
            use = table["window"] == label
        value = mix_gradient(fit_spread(*(table[n][use] for n in names)))
        drawn = []
        for _ in range(draws):
            picked = rng.integers(patches.size, size=patches.size)
            index = np.concatenate([members[i] for i in picked])
            index = index[use[index]]
            drawn.append(mix_gradient(fit_spread(*(table[n][index] for n in names))))
        error = float(np.std(drawn, ddof=1))
        rows.append(
            {
                "windows": WINDOW_CENTRES_PC[label]
                if isinstance(label, int)
                else label,
                "stars": int(use.sum()),
                "mix_per_kpc": f"{value:.3f}",
                "standard_error": f"{error:.3f}",
                "size_with_two_errors": f"{abs(value) + 2 * error:.3f}",
                "used": label == "all",
            }
        )
    return rows


def check_rows(stars: Table) -> list[dict[str, object]]:
    """First-pass pulls with corrected velocity errors, and with a tighter cut."""
    corrected = stars | {
        "radial_velocity_error": stars["radial_velocity_error"]
        * radial_velocity_error_factor(stars["g_rvs"])
    }
    tight = stars["parallax_error"] < TIGHT_PARALLAX_ERROR * stars["parallax"]
    versions = {
        "first_pass": (stars, np.full(tight.size, True)),
        "corrected_rv_errors": (corrected, np.full(tight.size, True)),
        "parallax_error_5_percent": (stars, tight),
    }
    _, z = galactic_position(stars["parallax"], stars["l"], stars["b"])
    rows: list[dict[str, object]] = []
    for name, (table, keep) in versions.items():
        for population in POPULATIONS:
            for height in WINDOW_CENTRES_PC:
                chosen = keep & table[population]
                chosen &= np.abs(z - height) < WINDOW_HALF_WIDTH_PC
                value, error = estimate_window(
                    {key: table[key][chosen] for key in COLUMNS}, height, True
                )
                rows.append(
                    {
                        "version": name,
                        "population": population,
                        "height_pc": height,
                        "stars": int(chosen.sum()),
                        # Positive towards the plane.
                        "pull_kms_myr": f"{-np.sign(height) * value:.4f}",
                        "error_kms_myr": f"{error:.4f}",
                    }
                )
    return rows


def load_stars(data_dir: Path) -> Table:
    """The Tier 2 first-pass stars with their velocities and brightness."""
    stars = load_tier(data_dir, "tier2")
    selected = load_input(data_dir / "first_pass_tier2.npz")
    rows, others = match(stars, selected)
    if rows.size != stars["source_id"].size:
        raise ValueError("Some stars have no brightness")
    g_rvs = np.empty(rows.size)
    g_rvs[rows] = selected["g_rvs"][others]
    return stars | {"g_rvs": g_rvs}


def main() -> None:
    """Measure the mix, run the checks and write the tables."""
    parser = argparse.ArgumentParser(description="Measure inputs from the slice.")
    parser.add_argument("--draws", type=int, default=1000)
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--data-dir", type=Path, default=Path("data"))
    parser.add_argument("--output-dir", type=Path, default=Path("results"))
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    stars = load_stars(args.data_dir)
    parameters: dict[str, object] = {
        "draws": args.draws,
        "patch_nside": PATCH_NSIDE,
        "astrometry_factor": ASTROMETRY_FACTOR,
        "sigma_kms": SIGMA_KMS["low_alpha"],
        "tight_parallax_error": TIGHT_PARALLAX_ERROR,
        "estimator": "jeans_central",
        "km_s_to_pc_myr": KMS_TO_PC_PER_MYR,
    }
    mix = mix_rows(stars, args.draws, args.seed)
    write(args.output_dir / "slice_mix.csv", mix, parameters, args.seed)
    write(
        args.output_dir / "slice_checks.csv",
        check_rows(stars),
        parameters,
        args.seed,
    )


if __name__ == "__main__":
    main()
