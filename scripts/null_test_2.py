"""Null Test 2: false population differences in a steady Galaxy.

Adds selection, different mean radii, measurement errors, binaries, a changing mix
of stars and wrong labels to a steady mock, one at a time and then together. The
choices and the proposed threshold are in docs/methods/null-test-2.md. The mock needs
no survey data.

Usage: uv run python scripts/null_test_2.py [--repeats N] [--n-stars N] [--seed S]
           [--workers N] [--output-dir results]
"""

import argparse
import os
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict, dataclass, replace
from itertools import repeat
from pathlib import Path

import numpy as np
from first_pass_jeans import (
    ERROR_ARGUMENTS,
    MOCK_HORIZONTAL_SIGMA_KMS,
    MOCK_STARS_IN_WINDOW,
    POPULATIONS,
    POTENTIAL,
    VELOCITY_ARGUMENTS,
    write,
)
from numpy.typing import NDArray
from select_first_pass_sample import WINDOW_CENTRES_PC, WINDOW_HALF_WIDTH_PC
from tilt_table import ACCELERATION_LENGTHS, PULLS, RADIUS_BIN_PC

from dualgrav.estimators import _window
from dualgrav.kinematics import (
    SUN_PLANAR_RADIUS_PC,
    galactocentric_motion,
    vertical_velocity,
    vertical_velocity_variance,
)
from dualgrav.mock import MeasurementErrors, Stars, draw_isothermal, observe
from dualgrav.nulltest import (
    BinaryModel,
    binary_velocities_kms,
    mixture_window_truth,
    radial_weights,
    shift_mean,
    weighted_jeans,
)
from dualgrav.sample import (
    MAX_PARALLAX_ERROR_FRACTION,
    PLANAR_DISTANCE_RANGE_PC,
    galactic_position,
)
from dualgrav.tilt import matching_weights
from dualgrav.units import KMS_TO_PC_PER_MYR

Array = NDArray[np.float64]

SIGMA_KMS = {"low_alpha": (16.0, 21.0), "high_alpha": (37.0,)}
"""Dispersions of the equal parts of each population."""
MEAN_RADIUS_PC = {
    "low_alpha": (8325.0, 8285.0, 8351.0, 8356.0),
    "high_alpha": (8218.0, 8198.0, 8097.0, 8147.0),
}
"""Measured in each window. From docs/results/first-pass.md."""

XP_LOSS, XP_LOSS_FROM_PC, XP_LOSS_AT_PC = 0.3, 200.0, 1150.0
DUST_LOSS, DUST_LOSS_FROM_PC, DUST_LOSS_SCALE_PC = 0.4, 200.0, 200.0
SELECTION_LEFT = 0.2
"""Share of ln(share kept) that a correction leaves. A planning value."""
MIX_GRADIENT_PER_KPC = 0.2
LOW_LABELLED_HIGH, HIGH_LABELLED_LOW = 0.01, 0.05
ZERO_POINT_MAS = 0.01
QUOTED_ERROR_SHARE = 1 / 1.2
"""Quoted proper motion and radial velocity errors, over the true ones."""
BINARIES = BinaryModel(
    fraction=0.46,
    log_period_mean=5.03,
    log_period_spread=2.28,
    min_period_days=100.0,
    primary_mass=1.2,
    min_mass_ratio=0.1,
    baseline_days=34 * 365.25 / 12,
)
# Wide enough that 10% parallax errors move stars across both edges.
DRAWN_PLANAR_RANGE_PC = (300.0, 3000.0)
NOISE_MULTIPLE = 2.50
"""Two-sided Gaussian limit for a 5% false-alarm rate over four windows."""


PERFECT = MeasurementErrors()


@dataclass(frozen=True)
class Case:
    """The effects present in one version of the mock.

    Attributes:
        selection: Share of ln(share kept) that is not corrected.
        radius: Whether the pull falls with radius and the mean radii differ.
        matched: Whether low-α stars are weighted to the radii of high-α stars.
        errors: Random measurement errors.
        quoted: Quoted proper motion and radial velocity errors over the true ones.
        zero_point: Error in every parallax, in mas.
        binaries: Whether stars have unresolved companions.
        mix: Whether the mix of low-α stars changes with distance.
        wrong_labels: Whether some stars are in the wrong population.
        in_threshold: Whether the case describes the corrected analysis.
    """

    selection: float = 0.0
    radius: bool = False
    matched: bool = False
    errors: MeasurementErrors = PERFECT
    quoted: float = 1.0
    zero_point: float = 0.0
    binaries: bool = False
    mix: bool = False
    wrong_labels: bool = False
    in_threshold: bool = True


COMBINED = Case(
    selection=SELECTION_LEFT,
    radius=True,
    matched=True,
    errors=MeasurementErrors(parallax=0.02, proper_motion=0.02, radial_velocity=1.5),
    quoted=QUOTED_ERROR_SHARE,
    zero_point=ZERO_POINT_MAS,
    binaries=True,
    mix=True,
    wrong_labels=True,
)
CASES = {
    "none": Case(),
    "selection": Case(selection=1.0, in_threshold=False),
    "selection_left": Case(selection=SELECTION_LEFT),
    "radius": Case(radius=True, in_threshold=False),
    "radius_matched": Case(radius=True, matched=True),
    "velocity_errors": Case(
        errors=MeasurementErrors(proper_motion=0.02, radial_velocity=1.5),
        quoted=QUOTED_ERROR_SHARE,
    ),
    "distance_errors": Case(errors=MeasurementErrors(parallax=0.02)),
    "distance_errors_at_cut": Case(
        errors=MeasurementErrors(parallax_fraction=0.1), in_threshold=False
    ),
    "distance_errors_truncated": Case(
        errors=MeasurementErrors(parallax=0.05), in_threshold=False
    ),
    "zero_point_plus": Case(zero_point=ZERO_POINT_MAS),
    "zero_point_minus": Case(zero_point=-ZERO_POINT_MAS),
    "binaries": Case(binaries=True),
    "stellar_mix": Case(mix=True),
    "wrong_population": Case(wrong_labels=True),
    "combined_uncorrected": replace(
        COMBINED, selection=1.0, matched=False, in_threshold=False
    ),
    "combined_plus": COMBINED,
    "combined_minus": replace(COMBINED, zero_point=-ZERO_POINT_MAS),
}


@dataclass(frozen=True)
class Pool:
    """Stars of both populations, with their true positions.

    Attributes:
        stars: True heights and velocities, by population.
        binary_v: Velocity from companions in pc/Myr, by population.
        z: True heights of all stars, low-α first.
        radius: True distances from the Galactic centre.
        distance: True distances from the Sun in pc.
        sigma: Dispersion of the part each star was drawn from, in pc/Myr.
        is_high: Whether each star is truly high-α.
        abundance: Number of stars that each entry stands for, so that the
            populations have their real ratio.
        seed: Seed that every case uses to observe the stars.
    """

    stars: dict[str, Stars]
    binary_v: dict[str, Array]
    z: Array
    radius: Array
    distance: Array
    sigma: Array
    is_high: NDArray[np.bool_]
    abundance: Array
    seed: np.random.SeedSequence


def look(
    pool_stars: dict[str, Stars],
    errors: MeasurementErrors,
    seed: np.random.SeedSequence,
) -> dict[str, Array]:
    """Observe both populations. The same seed always gives the same places."""
    seen = [
        observe(
            pool_stars[name],
            MOCK_HORIZONTAL_SIGMA_KMS[name],
            errors,
            np.random.default_rng([*seed.generate_state(4), j]),
            DRAWN_PLANAR_RANGE_PC,
        )
        for j, name in enumerate(POPULATIONS)
    ]
    return {key: np.concatenate([each[key] for each in seen]) for key in seen[0]}


def draw_pool(seed: np.random.SeedSequence, n_stars: int) -> Pool:
    """Draw ``n_stars`` of each population in a steady state."""
    draw_seed, look_seed, binary_seed = seed.spawn(3)
    rng, binary_rng = (np.random.default_rng(s) for s in (draw_seed, binary_seed))
    stars, sigmas = {}, []
    for name, dispersions in SIGMA_KMS.items():
        parts = [
            draw_isothermal(n_stars // len(dispersions), sigma, POTENTIAL, rng)
            for sigma in dispersions
        ]
        stars[name] = Stars(
            np.concatenate([p.z for p in parts]), np.concatenate([p.v for p in parts])
        )
        sigmas += [
            np.full(p.z.size, s) for p, s in zip(parts, dispersions, strict=True)
        ]
    clean = look(stars, PERFECT, look_seed)
    motion = galactocentric_motion(
        *(clean[name] for name in (*VELOCITY_ARGUMENTS, "radial_velocity"))
    )
    z = np.concatenate([stars[name].z for name in POPULATIONS])
    is_high = np.repeat([False, True], [stars[name].z.size for name in POPULATIONS])
    # Give the populations the ratio of the real sample in the windows at ±400 pc.
    near = np.abs(np.abs(z) - 400.0) < WINDOW_HALF_WIDTH_PC
    low, high = (sum(MOCK_STARS_IN_WINDOW[name][1:3]) for name in POPULATIONS)
    ratio = high / low * np.sum(near & ~is_high) / np.sum(near & is_high)
    return Pool(
        stars=stars,
        binary_v={
            name: binary_velocities_kms(stars[name].z.size, BINARIES, binary_rng)
            * KMS_TO_PC_PER_MYR
            for name in POPULATIONS
        },
        z=z,
        radius=motion["radius"],
        distance=1000 / clean["parallax"],
        sigma=np.concatenate(sigmas) * KMS_TO_PC_PER_MYR,
        is_high=is_high,
        abundance=np.where(is_high, ratio, 1.0),
        seed=look_seed,
    )


def log_share_kept(z: Array, is_high: NDArray[np.bool_]) -> Array:
    """Return ln of the share of stars that the catalogues keep."""
    south = np.clip((-z - XP_LOSS_FROM_PC) / (XP_LOSS_AT_PC - XP_LOSS_FROM_PC), 0, None)
    kept = 1 - XP_LOSS * np.minimum(south, 1.5)
    # Below 200 pc no star is used, so the loss is held at its value there.
    above = np.maximum(z - DUST_LOSS_FROM_PC, 0.0)
    dust = DUST_LOSS * np.exp(-above / DUST_LOSS_SCALE_PC)
    return np.log(kept) + np.where(is_high & (z > 0), np.log1p(-dust), 0.0)


def star_weights(case: Case, pool: Pool) -> dict[str, Array]:
    """Weight of every star in the sample labelled as each population."""
    weights = pool.abundance.copy()
    if case.selection:
        weights *= np.exp(case.selection * log_share_kept(pool.z, pool.is_high))
    if case.radius:
        parts = [(PULLS[part], ACCELERATION_LENGTHS[part].value) for part in PULLS]
        weights *= radial_weights(
            pool.z, pool.radius, pool.sigma, parts, SUN_PLANAR_RADIUS_PC
        )
    if case.mix:
        coldest = pool.sigma < 1.01 * SIGMA_KMS["low_alpha"][0] * KMS_TO_PC_PER_MYR
        lost = np.exp(-MIX_GRADIENT_PER_KPC * pool.distance / 1000)
        weights *= np.where(coldest, lost, 1.0)
    to_high = LOW_LABELLED_HIGH if case.wrong_labels else 0.0
    to_low = HIGH_LABELLED_LOW if case.wrong_labels else 0.0
    return {
        "low_alpha": weights * np.where(pool.is_high, to_low, 1 - to_high),
        "high_alpha": weights * np.where(pool.is_high, 1 - to_low, to_high),
    }


def measure(case: Case, pool: Pool) -> tuple[NDArray[np.intp], dict[str, Array]]:
    """Return what the analysis sees, for the stars that pass the cuts.

    The first item is the place of each star in the pool. The second holds measured
    heights, velocities, quoted error variances and radii.
    """
    stars = pool.stars
    if case.binaries:
        stars = {
            name: Stars(each.z, each.v + pool.binary_v[name])
            for name, each in stars.items()
        }
    seen = look(stars, case.errors, pool.seed)
    seen["parallax"] = seen["parallax"] + case.zero_point
    for name in ("pmra_error", "pmdec_error", "radial_velocity_error"):
        seen[name] = seen[name] * case.quoted
    good = seen["parallax_error"] < MAX_PARALLAX_ERROR_FRACTION * seen["parallax"]
    index = np.flatnonzero(good)
    seen = {name: values[index] for name, values in seen.items()}
    planar, z = galactic_position(seen["parallax"], seen["l"], seen["b"])
    low, high = PLANAR_DISTANCE_RANGE_PC
    edge = max(WINDOW_CENTRES_PC) + WINDOW_HALF_WIDTH_PC
    used = (planar > low) & (planar < high) & (np.abs(z) < edge)
    seen = {name: values[used] for name, values in seen.items()}
    arguments = [seen[name] for name in (*VELOCITY_ARGUMENTS, "radial_velocity")]
    motion = galactocentric_motion(*arguments)
    noise = vertical_velocity_variance(
        *(seen[name] for name in (*VELOCITY_ARGUMENTS, *ERROR_ARGUMENTS))
    )
    return index[used], {
        "z": z[used],
        "v": vertical_velocity(*arguments) * KMS_TO_PC_PER_MYR,
        "noise": noise * KMS_TO_PC_PER_MYR**2,
        "radius": motion["radius"],
    }


def match_low_to_high(
    radius: Array, kernel: Array, weights: dict[str, Array]
) -> dict[str, Array]:
    """Weight low-α stars to the radii of the high-α stars, as in ``tilt_table``."""
    low, high = (weights[name] * kernel for name in POPULATIONS)
    first, last = (radius.min() // RADIUS_BIN_PC, radius.max() // RADIUS_BIN_PC + 1)
    edges = np.arange(first, last + 1) * RADIUS_BIN_PC
    # A bin with high-α stars and no low-α stars cannot be matched.
    filled = np.histogram(radius, edges, weights=low)[0] > 0
    index = np.clip(
        np.searchsorted(edges, radius, side="right") - 1, 0, filled.size - 1
    )
    high = np.where(filled[index], high, 0.0)
    factors = matching_weights(radius, radius, edges, low, high)
    return {
        "low_alpha": weights["low_alpha"] * factors,
        "high_alpha": np.where(filled[index], weights["high_alpha"], 0.0),
    }


def estimate(
    case: Case,
    pool: Pool,
    measured: tuple[NDArray[np.intp], dict[str, Array]] | None = None,
) -> Array:
    """Estimate every window, by (population, window), in km/s/Myr.

    ``measured`` is the result of ``measure``, if it is already known.
    """
    index, seen = measure(case, pool) if measured is None else measured
    everywhere = star_weights(case, pool)
    out = np.empty((len(POPULATIONS), len(WINDOW_CENTRES_PC)))
    for k, height in enumerate(WINDOW_CENTRES_PC):
        kernel, _ = _window(seen["z"], height, WINDOW_HALF_WIDTH_PC)
        inside = kernel > 0
        kernel = kernel[inside]
        z, v, noise, radius = (seen[c][inside] for c in ("z", "v", "noise", "radius"))
        rows = index[inside]
        weights = {name: each[rows] for name, each in everywhere.items()}
        if case.radius:
            for name in POPULATIONS:
                wanted = MEAN_RADIUS_PC[name][k]
                weights[name] = weights[name] * shift_mean(
                    radius, weights[name] * kernel, wanted
                )
        if case.matched:
            weights = match_low_to_high(radius, kernel, weights)
        for j, name in enumerate(POPULATIONS):
            value, _ = weighted_jeans(
                z, v, height, WINDOW_HALF_WIDTH_PC, weights[name], noise
            )
            out[j, k] = value / KMS_TO_PC_PER_MYR
    return out


def run_repeat(seed: np.random.SeedSequence, n_stars: int) -> Array:
    """Run every case on one draw of stars, by (case, population, window)."""
    pool = draw_pool(seed, n_stars)
    # Cases that differ only in their weights see the same stars.
    alike: dict[Case, list[str]] = {}
    for name, case in CASES.items():
        key = Case(
            errors=case.errors,
            quoted=case.quoted,
            zero_point=case.zero_point,
            binaries=case.binaries,
        )
        alike.setdefault(key, []).append(name)
    found: dict[str, Array] = {}
    for key, names in alike.items():
        measured = measure(key, pool)
        found |= {name: estimate(CASES[name], pool, measured) for name in names}
    return np.array([found[name] for name in CASES])


def true_pulls() -> Array:
    """Return the exact pull towards the plane, by (population, window)."""
    return np.array(
        [
            [
                -np.sign(height)
                * mixture_window_truth(
                    POTENTIAL,
                    [s * KMS_TO_PC_PER_MYR for s in SIGMA_KMS[name]],
                    [1 / len(SIGMA_KMS[name])] * len(SIGMA_KMS[name]),
                    height,
                    WINDOW_HALF_WIDTH_PC,
                )
                / KMS_TO_PC_PER_MYR
                for height in WINDOW_CENTRES_PC
            ]
            for name in POPULATIONS
        ]
    )


def summarise(results: Array) -> list[dict[str, object]]:
    """Give the false difference in every case and window, as a share of the pull.

    ``added`` is the paired change from the case with no effects. The false
    difference is the exact difference without effects, plus that change.
    """
    # Positive towards the plane.
    percent = 100 / true_pulls()[0]
    pulls = -np.sign(WINDOW_CENTRES_PC) * results
    truth = true_pulls()
    baseline = (truth[0] - truth[1]) * percent
    root = np.sqrt(len(results))
    rows: list[dict[str, object]] = []
    for i, (name, case) in enumerate(CASES.items()):
        # With no effects there is nothing to pair with, so compare with the truth.
        reference = truth if name == "none" else pulls[:, 0]
        added = (pulls[:, i] - reference) * percent
        difference = added[:, 0] - added[:, 1]
        for k, height in enumerate(WINDOW_CENTRES_PC):
            row: dict[str, object] = {"case": name, "height_pc": height}
            for j, population in enumerate(POPULATIONS):
                values = added[:, j, k]
                row[f"{population}_added_pct"] = f"{values.mean():.3f}"
                row[f"{population}_added_se"] = f"{values.std(ddof=1) / root:.3f}"
            mean = difference[:, k].mean()
            error = difference[:, k].std(ddof=1) / root
            rows.append(
                row
                | {
                    "added_difference_pct": f"{mean:.3f}",
                    "added_difference_se": f"{error:.3f}",
                    "baseline_difference_pct": f"{baseline[k]:.3f}",
                    "false_difference_pct": f"{baseline[k] + mean:.3f}",
                    "in_threshold": case.in_threshold,
                }
            )
    return rows


def allowances(rows: list[dict[str, object]]) -> list[dict[str, object]]:
    """Return the allowance for bias, B in docs/methods/null-test-2.md."""
    result: list[dict[str, object]] = []
    for height in WINDOW_CENTRES_PC:
        sizes = {
            str(row["case"]): abs(float(str(row["false_difference_pct"])))
            + 2 * float(str(row["added_difference_se"]))
            for row in rows
            if row["height_pc"] == height and row["in_threshold"]
        }
        largest = max(sizes, key=lambda name: sizes[name])
        result.append(
            {
                "height_pc": height,
                "bias_allowance_pct": f"{sizes[largest]:.3f}",
                "set_by": largest,
                "noise_multiple": NOISE_MULTIPLE,
                "locked": False,
            }
        )
    return result


def main() -> None:
    """Run every case and write the tables."""
    parser = argparse.ArgumentParser(description="Run Null Test 2 on steady mocks.")
    parser.add_argument("--repeats", type=int, default=200)
    parser.add_argument("--n-stars", type=int, default=400_000)
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--workers", type=int, default=os.cpu_count())
    parser.add_argument("--output-dir", type=Path, default=Path("results"))
    args = parser.parse_args()
    if args.repeats < 2:
        parser.error("--repeats must be at least 2, to measure the scatter")
    args.output_dir.mkdir(parents=True, exist_ok=True)

    seeds = np.random.SeedSequence(args.seed).spawn(args.repeats)
    with ProcessPoolExecutor(args.workers) as pool:
        results = np.array(list(pool.map(run_repeat, seeds, repeat(args.n_stars))))
    parameters: dict[str, object] = {
        "potential": {"type": type(POTENTIAL).__name__, **asdict(POTENTIAL)},
        "sigma_kms": SIGMA_KMS,
        "horizontal_sigma_kms": MOCK_HORIZONTAL_SIGMA_KMS,
        "window_centres_pc": WINDOW_CENTRES_PC,
        "window_half_width_pc": WINDOW_HALF_WIDTH_PC,
        "planar_distance_range_pc": PLANAR_DISTANCE_RANGE_PC,
        "drawn_planar_range_pc": DRAWN_PLANAR_RANGE_PC,
        "max_parallax_error_fraction": MAX_PARALLAX_ERROR_FRACTION,
        "mean_radius_pc": MEAN_RADIUS_PC,
        "radius_bin_pc": RADIUS_BIN_PC,
        "acceleration_lengths_pc": {
            part: length.value for part, length in ACCELERATION_LENGTHS.items()
        },
        "xp_loss": [XP_LOSS, XP_LOSS_FROM_PC, XP_LOSS_AT_PC],
        "dust_loss": [DUST_LOSS, DUST_LOSS_FROM_PC, DUST_LOSS_SCALE_PC],
        "mix_gradient_per_kpc": MIX_GRADIENT_PER_KPC,
        "wrong_labels": [LOW_LABELLED_HIGH, HIGH_LABELLED_LOW],
        "stars_in_window": MOCK_STARS_IN_WINDOW,
        "binaries": asdict(BINARIES),
        "cases": {name: asdict(case) for name, case in CASES.items()},
        "noise_multiple": NOISE_MULTIPLE,
        "n_stars_per_population": args.n_stars,
        "repeats": args.repeats,
        "estimator": "jeans_central",
    }
    rows = summarise(results)
    write(args.output_dir / "null_test_2.csv", rows, parameters, args.seed)
    write(
        args.output_dir / "null_test_2_allowance.csv",
        allowances(rows),
        parameters,
        args.seed,
    )


if __name__ == "__main__":
    main()
