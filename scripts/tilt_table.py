"""Estimate the size of two effects that the first pass leaves out.

These are the tilt term, and the different mean radii of the populations. Neither
changes the first-pass estimates. The choices are in docs/methods/first-pass-jeans.md.

First run the scripts that first_pass_jeans.py --real needs. It takes a few seconds.

Usage: uv run python scripts/tilt_table.py [--data-dir data] [--output-dir results]
"""

import argparse
from dataclasses import asdict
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
# Gravity is taken to fall with radius as the density of the thin disc does.
ACCELERATION_LENGTH = Measured(2600.0, 500.0)
FLOWS = {"height_radius_azimuth": True, "height": False}
"""Whether the mean flow may change across the plane. The first is the main result."""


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
    toy_pull = np.abs(POTENTIAL.acceleration(z)) / KMS_TO_PC_PER_MYR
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
                toy_pulls[name] = mean(toy_pull[member]).value
                term, sampling, scale = tilt_term(
                    cross, radii[name].value, SCALE_LENGTHS[name]
                )
                # Positive towards the plane, as in the first-pass results.
                pull = Measured(
                    float(-np.sign(height) * term), float(np.hypot(sampling, scale))
                )
                pulls[name] = pull
                share = 100 / toy_pulls[name]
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
            typical = float(np.mean(list(toy_pulls.values())))
            change, change_error = radius_effect(typical, offset, ACCELERATION_LENGTH)
            row |= {
                "toy_pull": f"{typical:.4f}",
                "tilt_low_minus_high": f"{low.value - high.value:.4f}",
                "tilt_low_minus_high_error": f"{np.hypot(low.error, high.error):.4f}",
                "radius_low_minus_high_pc": f"{offset.value:.1f}",
                "radius_low_minus_high_error": f"{offset.error:.1f}",
                "radius_effect_low_minus_high": f"{change:.4f}",
                "radius_effect_error": f"{change_error:.4f}",
                "radius_effect_percent_of_toy": f"{100 * change / typical:.2f}",
                "radius_effect_percent_error": f"{100 * change_error / typical:.2f}",
            }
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
        "acceleration_length_pc": asdict(ACCELERATION_LENGTH),
        "potential": {"type": type(POTENTIAL).__name__, **asdict(POTENTIAL)},
        "sun_radius_pc": SUN_RADIUS_PC,
        "rotation_kms": ROTATION_KMS,
        "sun_horizontal_kms": SUN_HORIZONTAL_KMS,
        "acceleration_unit": "km/s/Myr",
    }
    write(args.output_dir / "tilt.csv", rows, parameters, None)


if __name__ == "__main__":
    main()
