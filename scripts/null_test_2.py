"""Null Test 2: false population differences in a steady Galaxy.

Adds selection, different mean radii, measurement errors, binaries, a changing mix
of stars and wrong labels to a steady mock, one at a time and then together. The
choices and the proposed threshold are in docs/methods/null-test-2.md. The mock needs
no survey data.

Usage: uv run python scripts/null_test_2.py [--repeats N] [--n-stars N] [--seed S]
           [--workers N] [--measured-radii DATA_DIR] [--output-dir results]

With --measured-radii, the radius cases take the whole distribution of radius from
the first-pass stars in that folder. Without it, only their mean radius.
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
    match_shares,
    mixture_window_truth,
    radial_weights,
    shift_mean,
    weighted_jeans,
)
from dualgrav.provenance import load_input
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
RADIUS_EDGES = np.arange(6000.0, 11001.0, RADIUS_BIN_PC)
RadiusShares = dict[str, Array]
"""Number of real stars in each step of radius, by (window, step), for a population."""


def radius_shares(data_dir: Path) -> RadiusShares:
    """Count the Tier 2 first-pass stars in each window and step of radius."""
    stars = load_input(data_dir / "first_pass_tier2.npz")
    longitude = np.radians(stars["l_deg"])
    planar = stars["planar_distance_pc"]
    radius = np.hypot(
        SUN_PLANAR_RADIUS_PC - planar * np.cos(longitude), planar * np.sin(longitude)
    )
    if radius.min() < RADIUS_EDGES[0] or radius.max() >= RADIUS_EDGES[-1]:
        raise ValueError("Some stars lie outside the steps of radius")
    return {
        name: np.array(
            [
                np.histogram(
                    radius[
                        stars[name]
                        & (np.abs(stars["height_pc"] - height) < WINDOW_HALF_WIDTH_PC)
                    ],
                    RADIUS_EDGES,
                )[0]
                for height in WINDOW_CENTRES_PC
            ],
            dtype=float,
        )
        for name in POPULATIONS
    }


XP_LOSS, XP_LOSS_FROM_PC, XP_LOSS_AT_PC = 0.3, 200.0, 1150.0
DUST_LOSS, DUST_LOSS_FROM_PC, DUST_LOSS_SCALE_PC = 0.4, 200.0, 200.0
SELECTION_LEFT = 0.2
"""Share of ln(share kept) that a correction leaves. Used in the combined cases."""
SELECTION_ERROR_PERCENT = (28.0, 22.0, 108.0, 21.0)
"""Error left after the selection model's corrections, by window, as a percentage of
the low-α pull. It already includes two standard errors. From
docs/results/selection-model.md."""
MIX_GRADIENT_PER_KPC = 0.477
"""Size of the change of mix in the slice plus two standard errors. From
scripts/slice_inputs.py, see docs/results/null-test-2.md."""
LOW_LABELLED_HIGH, HIGH_LABELLED_LOW = 0.01, 0.05
ZERO_POINT_MAS = 0.015
"""Zinn (2021), arXiv:2101.07252, for giants brighter than G = 10.8."""
ASTROMETRY_FACTOR, WORSE_ASTROMETRY_FACTOR = 1.22, 1.30
"""True parallax and proper motion errors over the quoted ones. Zinn (2021) measured
the first for parallaxes. El-Badry et al. (2021), arXiv:2101.05282, give the second as
a usual upper limit for bright stars."""
VELOCITY_FACTOR = 1.4
"""The same for radial velocities, from Eq. 1 of Babusiaux et al. (2022),
arXiv:2206.05989, at G_RVS = 10."""
BINARIES = BinaryModel(
    # Badenes et al. (2018), arXiv:1711.00660, for giants.
    fraction=0.35,
    log_period_mean=5.03,
    log_period_spread=2.28,
    min_period_days=630.0,
    primary_mass=1.2,
    min_mass_ratio=0.1,
    baseline_days=34 * 365.25 / 12,
)
EQUAL_BINARIES = (BINARIES.fraction, BINARIES.fraction)
"""Share of low-α and of high-α stars with a companion."""
MORE_HIGH_BINARIES = (BINARIES.fraction, 2 * BINARIES.fraction)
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
        errors: Random measurement errors, as quoted.
        astrometry_factor: True parallax and proper motion errors over quoted ones.
        velocity_factor: True radial velocity errors over quoted ones.
        zero_point: Error in every parallax, in mas.
        binaries: Share of low-α and of high-α stars with a companion.
        mix: Extra loss of the colder low-α stars, per kpc from the Sun.
        wrong_labels: Whether some stars are in the wrong population.
        effect: Name of the corrected effect that the case measures alone. Versions
            of one effect share a name. Empty if it is not part of the allowance.
        combined: Whether the case has every corrected effect at once.
    """

    selection: float = 0.0
    radius: bool = False
    matched: bool = False
    errors: MeasurementErrors = PERFECT
    astrometry_factor: float = 1.0
    velocity_factor: float = 1.0
    zero_point: float = 0.0
    binaries: tuple[float, float] = (0.0, 0.0)
    mix: float = 0.0
    wrong_labels: bool = False
    effect: str = ""
    combined: bool = False


COMBINED = Case(
    selection=SELECTION_LEFT,
    radius=True,
    matched=True,
    errors=MeasurementErrors(parallax=0.02, proper_motion=0.02, radial_velocity=1.5),
    astrometry_factor=ASTROMETRY_FACTOR,
    velocity_factor=VELOCITY_FACTOR,
    zero_point=ZERO_POINT_MAS,
    binaries=EQUAL_BINARIES,
    mix=MIX_GRADIENT_PER_KPC,
    wrong_labels=True,
    combined=True,
)
PARALLAX_ERRORS = MeasurementErrors(parallax=0.02)
CASES = {
    "none": Case(),
    "selection": Case(selection=1.0),
    "selection_left": Case(selection=SELECTION_LEFT, effect="selection"),
    "radius": Case(radius=True),
    "radius_matched": Case(radius=True, matched=True, effect="radius"),
    "velocity_errors": Case(
        errors=MeasurementErrors(proper_motion=0.02, radial_velocity=1.5),
        astrometry_factor=ASTROMETRY_FACTOR,
        velocity_factor=VELOCITY_FACTOR,
        effect="velocity_errors",
    ),
    "distance_errors": Case(
        errors=PARALLAX_ERRORS,
        astrometry_factor=ASTROMETRY_FACTOR,
        effect="distance_errors",
    ),
    "distance_errors_worse": Case(
        errors=PARALLAX_ERRORS, astrometry_factor=WORSE_ASTROMETRY_FACTOR
    ),
    "distance_errors_at_cut": Case(errors=MeasurementErrors(parallax_fraction=0.1)),
    "distance_errors_truncated": Case(errors=MeasurementErrors(parallax=0.05)),
    "zero_point_plus": Case(zero_point=ZERO_POINT_MAS, effect="zero_point"),
    "zero_point_minus": Case(zero_point=-ZERO_POINT_MAS, effect="zero_point"),
    "binaries": Case(binaries=EQUAL_BINARIES, effect="binaries"),
    "binaries_more_high": Case(binaries=MORE_HIGH_BINARIES, effect="binaries"),
    "stellar_mix_plus": Case(mix=MIX_GRADIENT_PER_KPC, effect="stellar_mix"),
    "stellar_mix_minus": Case(mix=-MIX_GRADIENT_PER_KPC, effect="stellar_mix"),
    "wrong_population": Case(wrong_labels=True, effect="wrong_population"),
    "combined_uncorrected": replace(
        COMBINED, selection=1.0, matched=False, combined=False
    ),
} | {
    f"combined_{zero_name}_{mix_name}": replace(
        COMBINED, zero_point=zero * ZERO_POINT_MAS, mix=mix * MIX_GRADIENT_PER_KPC
    )
    for zero_name, zero in (("plus", 1), ("minus", -1))
    for mix_name, mix in (("plus", 1), ("minus", -1))
}
"""In a combined case, the first sign is that of the zero point and the second that of
the stellar mix."""


@dataclass(frozen=True)
class Pool:
    """Stars of both populations, with their true positions.

    Attributes:
        stars: True heights and velocities, by population.
        binary_v: Velocity in pc/Myr that a companion would add, by population.
        binary_draw: Number from 0 to 1 for each star, by population. The star has a
            companion if this is below the share that do.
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
    binary_draw: dict[str, Array]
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
            name: binary_velocities_kms(
                stars[name].z.size, replace(BINARIES, fraction=1.0), binary_rng
            )
            * KMS_TO_PC_PER_MYR
            for name in POPULATIONS
        },
        binary_draw={
            name: binary_rng.random(stars[name].z.size) for name in POPULATIONS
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
        lost = np.exp(-case.mix * pool.distance / 1000)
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
    if any(case.binaries):
        stars = {
            name: Stars(
                stars[name].z,
                stars[name].v
                + np.where(pool.binary_draw[name] < share, pool.binary_v[name], 0.0),
            )
            for name, share in zip(POPULATIONS, case.binaries, strict=True)
        }
    factors = {
        "parallax_error": case.astrometry_factor,
        "pmra_error": case.astrometry_factor,
        "pmdec_error": case.astrometry_factor,
        "radial_velocity_error": case.velocity_factor,
    }
    true_errors = MeasurementErrors(
        parallax=case.errors.parallax * case.astrometry_factor,
        proper_motion=case.errors.proper_motion * case.astrometry_factor,
        radial_velocity=case.errors.radial_velocity * case.velocity_factor,
        parallax_fraction=case.errors.parallax_fraction * case.astrometry_factor,
    )
    seen = look(stars, true_errors, pool.seed)
    seen["parallax"] = seen["parallax"] + case.zero_point
    for name, factor in factors.items():
        seen[name] = seen[name] / factor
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
    shares: RadiusShares | None = None,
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
                before = weights[name] * kernel
                factors = (
                    shift_mean(radius, before, MEAN_RADIUS_PC[name][k])
                    if shares is None
                    else match_shares(radius, before, RADIUS_EDGES, shares[name][k])
                )
                weights[name] = weights[name] * factors
        if case.matched:
            weights = match_low_to_high(radius, kernel, weights)
        for j, name in enumerate(POPULATIONS):
            value, _ = weighted_jeans(
                z, v, height, WINDOW_HALF_WIDTH_PC, weights[name], noise
            )
            out[j, k] = value / KMS_TO_PC_PER_MYR
    return out


def run_repeat(
    seed: np.random.SeedSequence, n_stars: int, shares: RadiusShares | None = None
) -> Array:
    """Run every case on one draw of stars, by (case, population, window)."""
    pool = draw_pool(seed, n_stars)
    # Cases that differ only in their weights see the same stars.
    alike: dict[Case, list[str]] = {}
    for name, case in CASES.items():
        key = Case(
            errors=case.errors,
            astrometry_factor=case.astrometry_factor,
            velocity_factor=case.velocity_factor,
            zero_point=case.zero_point,
            binaries=case.binaries,
        )
        alike.setdefault(key, []).append(name)
    found: dict[str, Array] = {}
    for key, names in alike.items():
        measured = measure(key, pool)
        found |= {name: estimate(CASES[name], pool, measured, shares) for name in names}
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


def added_pulls(results: Array) -> Array:
    """Return what each case adds to each pull, as a percentage of the low-α pull.

    The change is paired with the case with no effects, on the same stars. That case
    has nothing to pair with, so it is compared with the exact pull.

    Args:
        results: Estimates by (repeat, case, population, window).
    """
    # Positive towards the plane.
    pulls = -np.sign(WINDOW_CENTRES_PC) * results
    truth = true_pulls()
    clean = list(CASES).index("none")
    added = pulls - pulls[:, [clean]]
    added[:, clean] = pulls[:, clean] - truth
    return 100 * added / truth[0]


def baseline_difference() -> Array:
    """Return the exact difference without effects, in percent, by window."""
    truth = true_pulls()
    return 100 * (truth[0] - truth[1]) / truth[0]


def mean_and_error(values: Array) -> tuple[Array, Array]:
    """Average over repeats, and the standard error of the average."""
    return values.mean(axis=0), values.std(axis=0, ddof=1) / np.sqrt(len(values))


def summarise(results: Array) -> list[dict[str, object]]:
    """Give the false difference in every case and window, as a share of the pull."""
    added = added_pulls(results)
    pulls, pull_errors = mean_and_error(added)
    means, errors = mean_and_error(added[:, :, 0] - added[:, :, 1])
    baseline = baseline_difference()
    rows: list[dict[str, object]] = []
    for i, (name, case) in enumerate(CASES.items()):
        for k, height in enumerate(WINDOW_CENTRES_PC):
            row: dict[str, object] = {"case": name, "height_pc": height}
            for j, population in enumerate(POPULATIONS):
                row[f"{population}_added_pct"] = f"{pulls[i, j, k]:.3f}"
                row[f"{population}_added_se"] = f"{pull_errors[i, j, k]:.3f}"
            rows.append(
                row
                | {
                    "added_difference_pct": f"{means[i, k]:.3f}",
                    "added_difference_se": f"{errors[i, k]:.3f}",
                    "baseline_difference_pct": f"{baseline[k]:.3f}",
                    "false_difference_pct": f"{baseline[k] + means[i, k]:.3f}",
                    "effect": case.effect,
                    "combined": case.combined,
                }
            )
    return rows


def allowances(results: Array) -> list[dict[str, object]]:
    """Return the allowance for bias, B in docs/methods/null-test-2.md.

    B is the larger of two sizes, each with two standard errors added. One is the sum
    of the sizes of all the effects, taking the larger version of each, and of the
    exact baseline. The other is the largest combined case. In the sum, the error
    measured by the selection model stands in place of the assumed selection loss.
    """
    added = added_pulls(results)
    difference = added[:, :, 0] - added[:, :, 1]
    means, errors = mean_and_error(difference)
    baseline = baseline_difference()
    effects: dict[str, list[int]] = {}
    for i, case in enumerate(CASES.values()):
        if case.effect and case.effect != "selection":
            effects.setdefault(case.effect, []).append(i)
    together = [i for i, case in enumerate(CASES.values()) if case.combined]
    names = list(CASES)
    rows: list[dict[str, object]] = []
    for k, height in enumerate(WINDOW_CENTRES_PC):
        chosen = [
            max(each, key=lambda i: abs(means[i, k])) for each in effects.values()
        ]
        # Add up within each repeat, because the effects share their stars.
        total, total_error = mean_and_error(
            difference[:, chosen, k] @ np.sign(means[chosen, k])
        )
        summed = abs(baseline[k]) + total + 2 * total_error
        summed += SELECTION_ERROR_PERCENT[k]
        sizes = {i: abs(baseline[k] + means[i, k]) + 2 * errors[i, k] for i in together}
        largest = max(together, key=lambda i: sizes[i])
        rows.append(
            {
                "height_pc": height,
                "bias_allowance_pct": f"{max(summed, sizes[largest]):.3f}",
                "sum_of_effects_pct": f"{summed:.3f}",
                "largest_combined_pct": f"{sizes[largest]:.3f}",
                "largest_combined_case": names[largest],
                "versions_used": " ".join(names[i] for i in chosen),
                "noise_multiple": NOISE_MULTIPLE,
                "locked": False,
            }
        )
    return rows


def main() -> None:
    """Run every case and write the tables."""
    parser = argparse.ArgumentParser(description="Run Null Test 2 on steady mocks.")
    parser.add_argument("--repeats", type=int, default=200)
    parser.add_argument("--n-stars", type=int, default=400_000)
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--workers", type=int, default=os.cpu_count())
    parser.add_argument("--measured-radii", type=Path)
    parser.add_argument("--output-dir", type=Path, default=Path("results"))
    args = parser.parse_args()
    if args.repeats < 2:
        parser.error("--repeats must be at least 2, to measure the scatter")
    args.output_dir.mkdir(parents=True, exist_ok=True)

    shares = None
    if args.measured_radii:
        shares = radius_shares(args.measured_radii)
    seeds = np.random.SeedSequence(args.seed).spawn(args.repeats)
    with ProcessPoolExecutor(args.workers) as pool:
        results = np.array(
            list(pool.map(run_repeat, seeds, repeat(args.n_stars), repeat(shares)))
        )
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
        "radius_shares": None
        if shares is None
        else {name: each.tolist() for name, each in shares.items()},
        "radius_bin_pc": RADIUS_BIN_PC,
        "acceleration_lengths_pc": {
            part: length.value for part, length in ACCELERATION_LENGTHS.items()
        },
        "xp_loss": [XP_LOSS, XP_LOSS_FROM_PC, XP_LOSS_AT_PC],
        "dust_loss": [DUST_LOSS, DUST_LOSS_FROM_PC, DUST_LOSS_SCALE_PC],
        "selection_error_percent": SELECTION_ERROR_PERCENT,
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
        allowances(results),
        parameters,
        args.seed,
    )


if __name__ == "__main__":
    main()
