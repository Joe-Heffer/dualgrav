"""Size velocity errors, selection effects and a third population.

The choices were fixed first, in docs/methods/errors-and-selection.md. Without
--real, this uses the toy model only, and needs no data. It takes about ten seconds.

For --real, first run fetch_development_slice.py with no option, with --velocities
and with --dr4, then select_first_pass_sample.py.

Usage: uv run python scripts/errors_table.py [--real] [--data-dir data]
           [--output-dir results]
"""

import argparse
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict, replace
from itertools import pairwise
from pathlib import Path

import numpy as np
from first_pass_jeans import (
    ERROR_ARGUMENTS,
    POPULATIONS,
    POTENTIAL,
    VELOCITY_ARGUMENTS,
    load_tier,
    write,
)
from numpy.typing import NDArray
from select_first_pass_sample import (
    LINE,
    WINDOW_CENTRES_PC,
    WINDOW_HALF_WIDTH_PC,
    match,
)
from tilt_table import SCALE_LENGTHS

from dualgrav import sample
from dualgrav.compute import available_cpus
from dualgrav.disturbances import breathing_kick, uniform_kick
from dualgrav.estimators import acceleration_error
from dualgrav.kinematics import (
    CORRELATIONS,
    SUN_RADIUS_PC,
    vertical_velocity,
    vertical_velocity_variance_parts,
)
from dualgrav.metrics import rms, windowed_rms
from dualgrav.provenance import load_input
from dualgrav.sample import galactic_position
from dualgrav.simulation import Grid, simulate
from dualgrav.systematics import (
    fit_sigma_squared,
    selection_error,
    smoothing_share,
    velocity_error_share,
)
from dualgrav.tilt import Measured, aligned_cross_term, remove_flow, tilt_term
from dualgrav.tilt import window_mean as mean_in_window
from dualgrav.units import KMS_TO_PC_PER_MYR

KICKS = {"uniform": uniform_kick(), "breathing": breathing_kick()}
GRID = Grid()
LONG_GRID = replace(GRID, v_max=300.0, n_v=3001, t_max=1000.0)

# Error against dispersion.
SIGMAS_KMS = (8.0, 12.0, 16.0, 20.0, 25.0, 30.0, 37.0, 45.0)
HEIGHTS = (200.0, 400.0, 800.0)
WINDOWS = ((0.0, 100.0), (100.0, 300.0), (300.0, 600.0), (600.0, 1000.0))
BASELINE_ESTIMATORS = ("jeans_central", "least_squares")
SELECTION_PER_KPC = 0.1
TILT_LEFT = 0.3
RADIAL_RATIO = 1.7
STARS = 1_000_000

# The sigma-squared fit.
FIT_SIGMAS_KMS = (12.0, 18.0, 25.0, 35.0)
PAIR_KMS = (12.0, 25.0)
FIT_WINDOW = (100.0, 300.0)

MAGNITUDE_LIMITS = (12.0, 13.0, 14.0)
ASSUMED_PAIRS_KMS = ((12.0, 25.0), (16.0, 21.0), (19.0, 37.0))
PARTS = ("radial_velocity", "proper_motion", "parallax", "correlations")
MIN_STARS = 2_000


def disturbance_errors(job: tuple[str, float]) -> dict[str, NDArray[np.float64]]:
    """Return the error of each estimator over time, by (time, height)."""
    kick, sigma = job
    run = simulate(sigma, KICKS[kick], POTENTIAL, HEIGHTS, LONG_GRID)
    truth = POTENTIAL.acceleration(HEIGHTS)
    return {
        name: acceleration_error(run, truth, name) for name in BASELINE_ESTIMATORS
    } | {"times": run.times}


def tilt_left(sigma_kms: float, height: float) -> float:
    """Size of the tilt that is left uncorrected, in km/s/Myr."""
    cross = float(
        aligned_cross_term(
            (RADIAL_RATIO * sigma_kms) ** 2, sigma_kms**2, SUN_RADIUS_PC, height
        )
    )
    term = tilt_term(Measured(cross, 0.0), SUN_RADIUS_PC, SCALE_LENGTHS["low_alpha"])
    return TILT_LEFT * abs(term[0])


def star_noise(sigma_kms: float, height: float) -> float:
    """Error from the number of stars in the window, in km/s/Myr."""
    z = np.linspace(-20_000.0, 20_000.0, 40_001)
    sigma = sigma_kms * KMS_TO_PC_PER_MYR
    density = np.exp(-POTENTIAL.potential(z) / sigma**2)
    inside = np.abs(z - height) < WINDOW_HALF_WIDTH_PC
    number = STARS * density[inside].sum() / density.sum()
    error = np.sqrt(3 / number) * sigma**2 / WINDOW_HALF_WIDTH_PC
    return float(error / KMS_TO_PC_PER_MYR)


def baseline_rows(
    errors: dict[tuple[str, float], dict[str, NDArray[np.float64]]],
) -> list[dict[str, object]]:
    """Combine every error for each dispersion, and mark the best."""
    rows = []
    for estimator in BASELINE_ESTIMATORS:
        for kick in KICKS:
            for i, height in enumerate(HEIGHTS):
                for window in WINDOWS:
                    group: list[dict[str, object]] = []
                    totals = []
                    for sigma in SIGMAS_KMS:
                        run = errors[kick, sigma]
                        disturbed = float(
                            windowed_rms(run[estimator][:, i], run["times"], window)
                        )
                        fixed = float(selection_error(sigma, SELECTION_PER_KPC))
                        fixed += tilt_left(sigma, height)
                        noise = star_noise(sigma, height)
                        totals.append(np.sqrt(disturbed**2 + fixed**2 + noise**2))
                        group.append(
                            {
                                "estimator": estimator,
                                "kick": kick,
                                "height_pc": height,
                                "window_start_myr": window[0],
                                "window_stop_myr": window[1],
                                "sigma_kms": sigma,
                                "disturbance": f"{disturbed:.4f}",
                                "selection_and_tilt": f"{fixed:.4f}",
                                "noise": f"{noise:.4f}",
                                "total": f"{totals[-1]:.4f}",
                            }
                        )
                    for index, row in enumerate(group):
                        row["best"] = index == int(np.argmin(totals))
                    rows += group
    return rows


def port_rows() -> list[dict[str, object]]:
    """Repeat the early selection, smoothing and sigma-squared figures."""
    values: list[tuple[str, float, float, float]] = []
    for sigma, early in zip(PAIR_KMS, (0.015, 0.064), strict=True):
        found = float(selection_error(sigma, SELECTION_PER_KPC))
        values.append((f"selection, {sigma:.0f} km/s", early, found, 0.0005))
    shares = {12.0: (-3.6, 7.0), 25.0: (-2.2, 1.6)}
    for sigma, early_shares in shares.items():
        found_shares = 100 * smoothing_share(POTENTIAL, sigma, (400, 800), 100, 4)
        values += [
            (f"smoothing %, {sigma:.0f} km/s, {height} pc", early, float(found), 0.05)
            for height, early, found in zip(
                (400, 800), early_shares, found_shares, strict=True
            )
        ]
    errors, times = {}, np.array([])
    for kick, sigmas in (("uniform", FIT_SIGMAS_KMS), ("breathing", PAIR_KMS)):
        runs = [simulate(s, KICKS[kick], POTENTIAL, (400.0,), GRID) for s in sigmas]
        truth = POTENTIAL.acceleration((400.0,))
        times = runs[0].times
        errors[kick] = np.array(
            [acceleration_error(run, truth, "least_squares")[:, 0] for run in runs]
        )
    chosen = (times >= FIT_WINDOW[0]) & (times < FIT_WINDOW[1])
    fitted, gradient = fit_sigma_squared(FIT_SIGMAS_KMS, errors["uniform"])
    exact, _ = fit_sigma_squared(PAIR_KMS, errors["breathing"])
    values += [
        ("four-population fit, uniform", 0.17, float(rms(fitted[chosen])), 0.005),
        (
            "25 km/s alone, uniform",
            0.07,
            float(rms(errors["uniform"][2, chosen])),
            0.005,
        ),
        ("false gradient, % per kpc", 14, 100 * float(gradient[chosen].std()), 0.5),
        ("two-population fit, breathing", 0.180, float(rms(exact[chosen])), 0.0005),
        (
            "25 km/s alone, breathing",
            0.034,
            float(rms(errors["breathing"][1, chosen])),
            0.0005,
        ),
    ]
    return [
        {
            "quantity": name,
            "early": early,
            "package": f"{found:.4f}",
            "matches": bool(abs(found - early) <= rounding + 0.002),
        }
        for name, early, found, rounding in values
    ]


def motions(stars: dict[str, NDArray]) -> dict[str, NDArray[np.float64]]:
    """Height, vertical velocity, and the parts of its error variance."""
    arguments = [stars[name] for name in VELOCITY_ARGUMENTS]
    distance, z = galactic_position(stars["parallax"], stars["l"], stars["b"])
    parts = vertical_velocity_variance_parts(
        *arguments, *(stars[name] for name in (*ERROR_ARGUMENTS, *CORRELATIONS))
    )
    v = vertical_velocity(
        *(stars[name] for name in (*VELOCITY_ARGUMENTS, "radial_velocity"))
    )
    total = np.sum([parts[name] for name in PARTS], axis=0)
    return {"distance": distance, "z": z, "v": v, "noise": total, **parts}


def dispersion(
    motion: dict[str, NDArray[np.float64]], member: NDArray[np.bool_], height: float
) -> Measured:
    """Dispersion in a window in km/s, with the errors' variance subtracted."""
    inside = member & (np.abs(motion["z"] - height) < WINDOW_HALF_WIDTH_PC)
    z = motion["z"][inside]
    v = remove_flow(motion["v"][inside], [z])
    variance = mean_in_window(
        v**2 - motion["noise"][inside], z, height, WINDOW_HALF_WIDTH_PC
    )
    sigma = float(np.sqrt(variance.value))
    return Measured(sigma, variance.error / (2 * sigma))


def error_columns(
    motion: dict[str, NDArray[np.float64]], member: NDArray[np.bool_]
) -> dict[str, object]:
    """Root mean square velocity error of some stars, and the share of each part."""
    noise = motion["noise"][member]
    row: dict[str, object] = {
        "stars": int(member.sum()),
        "rms_error_kms": f"{np.sqrt(noise.mean()):.3f}",
        "median_error_kms": f"{np.median(np.sqrt(noise)):.3f}",
    }
    for name in PARTS:
        row[f"{name}_share"] = f"{motion[name][member].mean() / noise.mean():.3f}"
    return row


def dr3_rows(stars: dict[str, NDArray]) -> list[dict[str, object]]:
    """Velocity errors in the first-pass sample, and the false difference."""
    motion = motions(stars)
    rows = []
    for height in WINDOW_CENTRES_PC:
        window = np.abs(motion["z"] - height) < WINDOW_HALF_WIDTH_PC
        shares = {}
        group = []
        for name in POPULATIONS:
            member = window & stars[name]
            sigma = dispersion(motion, stars[name], height).value
            shares[name] = velocity_error_share(np.sqrt(motion["noise"][member]), sigma)
            group.append(
                {"height_pc": height, "population": name}
                | error_columns(motion, member)
                | {"false_pull_percent": f"{100 * shares[name]:.3f}"}
            )
        difference = 100 * (shares["low_alpha"] - shares["high_alpha"])
        rows += [
            row | {"false_difference_percent": f"{difference:.3f}"} for row in group
        ]
    return rows


def third_population_rows(stars: dict[str, NDArray]) -> list[dict[str, object]]:
    """Counts and dispersions of low-α halves, beside the two populations."""
    motion = motions(stars)
    low = stars["low_alpha"]
    offset = stars["alpha_m"] - LINE.alpha(stars["m_h"])
    near = offset > np.median(offset[low])
    rich = stars["m_h"] > np.median(stars["m_h"][low])
    splits = {
        "alpha (chosen)": {"low_far": low & ~near, "low_near": low & near},
        "metallicity (alternative)": {"low_rich": low & rich, "low_poor": low & ~rich},
    }
    rows = []
    for height in WINDOW_CENTRES_PC:
        window = np.abs(motion["z"] - height) < WINDOW_HALF_WIDTH_PC
        for split, halves in splits.items():
            groups = {"low_alpha": low, **halves, "high_alpha": stars["high_alpha"]}
            found = {
                name: dispersion(motion, member, height)
                for name, member in groups.items()
            }
            counts = {name: int((window & m).sum()) for name, m in groups.items()}
            ordered = [name for name in groups if name != "low_alpha"]
            separate = all(
                abs(found[a].value - found[b].value)
                > max(
                    3 * np.hypot(found[a].error, found[b].error),
                    0.1 * min(found[a].value, found[b].value),
                )
                for a, b in pairwise(ordered)
            )
            useful = separate and min(counts[name] for name in halves) >= MIN_STARS
            rows += [
                {
                    "split": split,
                    "height_pc": height,
                    "population": name,
                    "stars": counts[name],
                    "sigma_kms": f"{found[name].value:.2f}",
                    "sigma_error": f"{found[name].error:.2f}",
                    "window_passes": useful,
                }
                for name in groups
            ]
    return rows


def load_dr4(data_dir: Path) -> dict[str, NDArray]:
    """Read the DR4 stars, with the archive's correction to the parallax."""
    table = load_input(data_dir / "slice_dr4.npy")
    stars = {name: table[name] for name in table.dtype.names}
    stars["parallax"] = stars["parallax"] - stars["tentative_parallax_bias"]
    return stars


def below(counts: NDArray, limit: float) -> int:
    """Number of stars brighter than a limit, from counts in half magnitudes."""
    return int(counts["stars"][counts["brightest_g_rvs"] < limit].sum())


def dr4_rows(
    stars: dict[str, NDArray],
    tier2_ids: NDArray[np.int64],
    first_pass: dict[str, NDArray],
    sigmas: dict[float, dict[str, float]],
    archive: dict[str, NDArray],
) -> tuple[list[dict[str, object]], list[dict[str, object]]]:
    """Count red clump candidates in DR4, and size their velocity errors."""
    in_tier2 = np.isin(stars["source_id"], tier2_ids)
    usable = np.isfinite(stars["parallax"]) & (stars["parallax"] > 0)
    for name in ("pmra", "pmdec", *ERROR_ARGUMENTS, *CORRELATIONS):
        usable &= np.isfinite(stars[name])
    counts: list[dict[str, object]] = [
        {
            "g_rvs_limit": limit,
            "region": "slice",
            "stars": below(archive["stars"], limit),
            "candidates": below(archive["candidates"], limit),
            "tier2_members": int((in_tier2 & (stars["grvs_mag"] < limit)).sum()),
        }
        for limit in MAGNITUDE_LIMITS
    ]
    stars = {name: values[usable] for name, values in stars.items()}
    in_tier2 = in_tier2[usable]
    motion = motions(stars)
    masks = sample.cut_masks(
        stars["l"],
        motion["distance"],
        motion["z"],
        stars["grvs_mag"],
        stars["parallax"],
        stars["parallax_error"],
        stars["ruwe"],
    )
    # The magnitude limit is varied below.
    volume = np.all([masks[name] for name in masks if name != "brightness"], axis=0)
    populations = {"all": np.ones(volume.size, bool)}
    dr4_index, first_index = match(stars, first_pass)
    for name in POPULATIONS:
        populations[name] = np.zeros(volume.size, bool)
        populations[name][dr4_index] = first_pass[name][first_index]
    rows = []
    for limit in MAGNITUDE_LIMITS:
        bright = volume & (stars["grvs_mag"] < limit)
        counts.append(
            {
                "g_rvs_limit": limit,
                "region": "first-pass volume",
                "stars": "",
                "candidates": int(bright.sum()),
                "tier2_members": int((bright & in_tier2).sum()),
            }
        )
        for height in WINDOW_CENTRES_PC:
            window = bright & (np.abs(motion["z"] - height) < WINDOW_HALF_WIDTH_PC)
            for name, group in populations.items():
                member = window & group
                error = np.sqrt(motion["noise"][member])
                row = {"g_rvs_limit": limit, "height_pc": height, "population": name}
                row |= error_columns(motion, member)
                pairs = {f"{a:.0f}_{b:.0f}": (a, b) for a, b in ASSUMED_PAIRS_KMS}
                measured = sigmas[height]
                pairs["measured"] = (measured["low_alpha"], measured["high_alpha"])
                for label, (cold, hot) in pairs.items():
                    false = velocity_error_share(error, cold)
                    false -= velocity_error_share(error, hot)
                    row[f"false_percent_{label}"] = f"{100 * false:.3f}"
                rows.append(row)
    return counts, rows


def magnitude_rows(
    stars: dict[str, NDArray], archive: dict[str, NDArray]
) -> list[dict[str, object]]:
    """Radial velocity errors and star counts in steps of half a magnitude."""
    rows = []
    candidates = dict(archive["candidates"].tolist())
    for bright, number in archive["stars"].tolist():
        inside = (stars["grvs_mag"] >= bright) & (stars["grvs_mag"] < bright + 0.5)
        errors = stars["radial_velocity_error"][inside]
        seen = bool(inside.any())
        rows.append(
            {
                "g_rvs_from": bright,
                "g_rvs_to": bright + 0.5,
                "stars": number,
                "candidates": candidates.get(bright, 0),
                "median_rv_error_kms": f"{np.median(errors):.3f}" if seen else "",
                "rms_rv_error_kms": f"{rms(errors):.3f}" if seen else "",
            }
        )
    return rows


def real(data_dir: Path) -> dict[str, list[dict[str, object]]]:
    """Return every table that uses real stars."""
    stars = load_tier(data_dir, "tier2")
    selected = load_input(data_dir / "first_pass_tier2.npz")
    rows, selected_rows = match(stars, selected)
    if not np.array_equal(rows, np.arange(stars["l"].size)):
        raise ValueError("The first-pass stars are not in order")
    stars |= {name: selected[name][selected_rows] for name in ("m_h", "alpha_m")}
    motion = motions(stars)
    sigmas = {
        height: {
            name: dispersion(motion, stars[name], height).value for name in POPULATIONS
        }
        for height in WINDOW_CENTRES_PC
    }
    dr4 = load_dr4(data_dir)
    tier2_ids = load_input(data_dir / "slice_tier2.npy")["source_id"]
    archive = {
        kind: load_input(data_dir / f"slice_dr4_{kind}_counts.npy")
        for kind in ("stars", "candidates")
    }
    counts, errors = dr4_rows(dr4, tier2_ids, stars, sigmas, archive)
    return {
        "dr3": dr3_rows(stars),
        "populations": third_population_rows(stars),
        "dr4_counts": counts,
        "dr4": errors,
        "dr4_magnitudes": magnitude_rows(dr4, archive),
    }


def main() -> None:
    """Write the toy model tables, or those of real stars with --real."""
    parser = argparse.ArgumentParser(description="Size errors and selection effects.")
    parser.add_argument("--real", action="store_true")
    parser.add_argument("--data-dir", type=Path, default=Path("data"))
    parser.add_argument("--output-dir", type=Path, default=Path("results"))
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    parameters: dict[str, object] = {
        "potential": asdict(POTENTIAL),
        "window_centres_pc": WINDOW_CENTRES_PC,
        "window_half_width_pc": WINDOW_HALF_WIDTH_PC,
        "acceleration_unit": "km/s/Myr",
    }
    if args.real:
        tables = real(args.data_dir)
        parameters |= {
            "magnitude_limits": MAGNITUDE_LIMITS,
            "assumed_pairs_kms": ASSUMED_PAIRS_KMS,
        }
    else:
        jobs = [(kick, sigma) for kick in KICKS for sigma in SIGMAS_KMS]
        with ProcessPoolExecutor(min(4, available_cpus())) as pool:
            errors = dict(zip(jobs, pool.map(disturbance_errors, jobs), strict=True))
        tables = {"baseline": baseline_rows(errors), "ports": port_rows()}
        parameters |= {
            "grid": asdict(LONG_GRID),
            "fit_grid": asdict(GRID),
            "sigmas_kms": SIGMAS_KMS,
            "heights_pc": HEIGHTS,
            "windows_myr": WINDOWS,
            "selection_per_kpc": SELECTION_PER_KPC,
            "tilt_left": TILT_LEFT,
            "radial_ratio": RADIAL_RATIO,
            "stars": STARS,
            "fit_sigmas_kms": FIT_SIGMAS_KMS,
        }
    for name, rows in tables.items():
        write(args.output_dir / f"errors_{name}.csv", rows, parameters, None)


if __name__ == "__main__":
    main()
