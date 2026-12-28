"""Estimate the size of two effects that the first pass leaves out.

These are the tilt term, and the different mean radii of the populations. Neither
changes the first-pass estimates. The choices are in docs/methods/first-pass-jeans.md.

First run the scripts that first_pass_jeans.py --real needs. It takes a few seconds.

Usage: uv run python scripts/tilt_table.py [--data-dir data] [--output-dir results]
"""

import argparse
from dataclasses import asdict, replace
from functools import partial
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
from select_first_pass_sample import WINDOW_CENTRES_PC, WINDOW_HALF_WIDTH_PC

from dualgrav.estimators import _window
from dualgrav.kinematics import (
    CORRELATIONS,
    ROTATION_KMS,
    SUN_HORIZONTAL_KMS,
    SUN_RADIUS_PC,
    galactocentric_motion,
    radial_noise,
    vertical_velocity_variance,
)
from dualgrav.sample import galactic_position
from dualgrav.tilt import (
    Measured,
    ScaleLengths,
    aligned_cross_term,
    matching_weights,
    radius_effect,
    remove_flow,
    tilt_term,
    window_mean,
)
from dualgrav.units import KMS_TO_PC_PER_MYR

# Density: Bland-Hawthorn and Gerhard (2016), doi:10.1146/annurev-astro-081915-023441.
# Cross term: Cheng et al. (2024), arXiv:2309.17405.
SCALE_LENGTHS = {
    "low_alpha": ScaleLengths(Measured(2600.0, 500.0), Measured(4530.0, 1610.0)),
    "high_alpha": ScaleLengths(Measured(2000.0, 200.0), Measured(5030.0, 1360.0)),
}
# The disc's pull is taken to fall with radius as the density of the thin disc does.
# The halo's length is that of the NFW halo of McMillan (2017), arXiv:1608.00971, near
# the Sun. Its error allows for other shapes. See docs/methods/first-pass-jeans.md.
ACCELERATION_LENGTHS = {
    "disc": Measured(2600.0, 500.0),
    "halo": Measured(5100.0, 1000.0),
}
PULLS = {
    "disc": replace(POTENTIAL, halo_density=0.0),
    "halo": replace(POTENTIAL, surface_density=0.0),
}
RADIUS_BIN_PC = 100.0
"""Width of the bins of radius in which the populations are matched."""

FLOWS = {"height_radius_azimuth": True, "height": False}
"""Whether the mean flow may change across the plane. The first is the main result."""


def matched_radii(
    stars: dict[str, NDArray],
    z: NDArray[np.float64],
    radius: NDArray[np.float64],
    height: float,
) -> dict[str, object]:
    """Weight low-α stars to the radii of the high-α stars, and size what is left.

    High-α stars set the sampling noise, so they are the ones left unweighted. The
    effective number of low-α stars is (Σw)²/Σw².
    """
    kernel, _ = _window(z, height, WINDOW_HALF_WIDTH_PC)
    low, high = ((kernel > 0) & stars[name] for name in POPULATIONS)
    edges = np.arange(
        np.floor(radius[low | high].min() / RADIUS_BIN_PC),
        np.ceil(radius[low | high].max() / RADIUS_BIN_PC) + 1,
    )
    edges *= RADIUS_BIN_PC
    # A bin with high-α stars and no low-α stars cannot be matched.
    filled = np.histogram(radius[low], edges)[0] > 0
    index = np.searchsorted(edges, radius, side="right") - 1
    usable = high & filled[np.clip(index, 0, filled.size - 1)]
    factors = matching_weights(
        radius[low], radius[usable], edges, kernel[low], kernel[usable]
    )
    weights = factors * kernel[low]
    left = np.average(radius[low], weights=weights)
    left -= np.average(radius[usable], weights=kernel[usable])
    before = kernel[low].sum() ** 2 / (kernel[low] ** 2).sum()
    after = weights.sum() ** 2 / (weights**2).sum()
    return {
        "matched_radius_low_minus_high_pc": f"{left:.1f}",
        "matched_low_alpha_effective_share": f"{after / before:.3f}",
        "high_alpha_stars_not_matched": int(high.sum() - usable.sum()),
    }


def tilt_rows(stars: dict[str, NDArray], tier: str) -> list[dict[str, object]]:
    """Return one row for each window and form of the mean flow."""
    _, z = galactic_position(stars["parallax"], stars["l"], stars["b"])
    arguments = [stars[name] for name in VELOCITY_ARGUMENTS]
    motion = galactocentric_motion(
        stars["ra"],
        stars["dec"],
        stars["parallax"],
        stars["pmra"],
        stars["pmdec"],
        stars["radial_velocity"],
    )
    radial_noise_variance, cross_noise = radial_noise(stars)
    vertical_noise_variance = vertical_velocity_variance(
        *arguments, *(stars[name] for name in (*ERROR_ARGUMENTS, *CORRELATIONS))
    )
    toy_pull = {
        part: np.abs(potential.acceleration(z)) / KMS_TO_PC_PER_MYR
        for part, potential in PULLS.items()
    }
    rows = []
    for height in WINDOW_CENTRES_PC:
        window = np.abs(z - height) < WINDOW_HALF_WIDTH_PC
        for flow, across_plane in FLOWS.items():
            row: dict[str, object] = {"tier": tier, "height_pc": height, "flow": flow}
            pulls, radii, toy_pulls = {}, {}, {}
            for name in POPULATIONS:
                member = window & stars[name]

                mean = partial(
                    window_mean,
                    z=z[member],
                    height=height,
                    half_width=WINDOW_HALF_WIDTH_PC,
                )

                radius = motion["radius"][member]
                positions = [z[member]]
                if across_plane:
                    positions += [radius, motion["azimuth"][member]]
                v_radius = remove_flow(motion["v_radius"][member], positions)
                v_z = remove_flow(motion["v_z"][member], positions)
                radial = mean(v_radius**2 - radial_noise_variance[member])
                vertical = mean(v_z**2 - vertical_noise_variance[member])
                cross = mean(v_radius * v_z - cross_noise[member])
                false_cross = mean(cross_noise[member]).value
                aligned = aligned_cross_term(
                    radial.value, vertical.value, radius, z[member]
                )
                radii[name] = mean(radius)
                toy_pulls[name] = {
                    part: mean(pull[member]).value for part, pull in toy_pull.items()
                }
                term, sampling, scale = tilt_term(
                    cross, radii[name].value, SCALE_LENGTHS[name]
                )
                # Positive towards the plane, as in the first-pass results.
                pull = Measured(
                    float(-np.sign(height) * term), float(np.hypot(sampling, scale))
                )
                pulls[name] = pull
                share = 100 / sum(toy_pulls[name].values())
                sigma = np.sqrt(radial.value)
                row |= {
                    f"{name}_stars": int(member.sum()),
                    f"{name}_sigma_radius_kms": f"{sigma:.2f}",
                    f"{name}_sigma_radius_error": f"{radial.error / (2 * sigma):.2f}",
                    f"{name}_sigma_z_kms": f"{np.sqrt(vertical.value):.2f}",
                    f"{name}_cross_kms2": f"{cross.value:.1f}",
                    f"{name}_cross_error": f"{cross.error:.1f}",
                    f"{name}_cross_from_noise": f"{false_cross:.2f}",
                    f"{name}_cross_if_aligned": f"{mean(aligned).value:.1f}",
                    f"{name}_mean_radius_pc": f"{radii[name].value:.0f}",
                    f"{name}_tilt_pull": f"{pull.value:.4f}",
                    f"{name}_tilt_sampling_error": f"{sampling:.4f}",
                    f"{name}_tilt_scale_length_error": f"{scale:.4f}",
                    f"{name}_tilt_error": f"{pull.error:.4f}",
                    f"{name}_tilt_percent_of_toy": f"{pull.value * share:.1f}",
                    f"{name}_tilt_percent_error": f"{pull.error * share:.1f}",
                }
            low, high = (pulls[name] for name in POPULATIONS)
            offset = Measured(
                radii["low_alpha"].value - radii["high_alpha"].value,
                float(np.hypot(radii["low_alpha"].error, radii["high_alpha"].error)),
            )
            parts = {
                part: float(np.mean([each[part] for each in toy_pulls.values()]))
                for part in PULLS
            }
            typical = sum(parts.values())
            change, change_error = radius_effect(
                list(parts.values()),
                offset,
                [ACCELERATION_LENGTHS[part] for part in parts],
            )
            row |= {
                "toy_pull": f"{typical:.4f}",
                "toy_halo_share_percent": f"{100 * parts['halo'] / typical:.1f}",
                "tilt_low_minus_high": f"{low.value - high.value:.4f}",
                "tilt_low_minus_high_error": f"{np.hypot(low.error, high.error):.4f}",
                "radius_low_minus_high_pc": f"{offset.value:.1f}",
                "radius_low_minus_high_error": f"{offset.error:.1f}",
                "radius_effect_low_minus_high": f"{change:.4f}",
                "radius_effect_error": f"{change_error:.4f}",
                "radius_effect_percent_of_toy": f"{100 * change / typical:.2f}",
                "radius_effect_percent_error": f"{100 * change_error / typical:.2f}",
            } | matched_radii(stars, z, motion["radius"], height)
            rows.append(row)
    return rows


def main() -> None:
    """Write the table for both tiers."""
    parser = argparse.ArgumentParser(description="Size the effects left out.")
    parser.add_argument("--data-dir", type=Path, default=Path("data"))
    parser.add_argument("--output-dir", type=Path, default=Path("results"))
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    rows = []
    for tier in ("tier2", "tier1"):
        rows += tilt_rows(load_tier(args.data_dir, tier), tier)
    parameters: dict[str, object] = {
        "window_centres_pc": WINDOW_CENTRES_PC,
        "window_half_width_pc": WINDOW_HALF_WIDTH_PC,
        "scale_lengths_pc": {k: asdict(v) for k, v in SCALE_LENGTHS.items()},
        "acceleration_lengths_pc": {
            part: asdict(length) for part, length in ACCELERATION_LENGTHS.items()
        },
        "radius_bin_pc": RADIUS_BIN_PC,
        "potential": {"type": type(POTENTIAL).__name__, **asdict(POTENTIAL)},
        "sun_radius_pc": SUN_RADIUS_PC,
        "rotation_kms": ROTATION_KMS,
        "sun_horizontal_kms": SUN_HORIZONTAL_KMS,
        "acceleration_unit": "km/s/Myr",
    }
    write(args.output_dir / "tilt.csv", rows, parameters, None)


if __name__ == "__main__":
    main()
