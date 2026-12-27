"""Compute the frames for the animations on the documentation site.

Cold and hot populations receive a uniform, breathing or mixed kick in the fixed
potential. The script writes three things for docs/javascripts/animations.js:

* an image for each kick and population, holding the density in height and
  velocity at every frame
* the number density against height at every frame
* the error in the Jeans estimate, with the mean velocity subtracted, over time

Usage: uv run python scripts/animation_data.py [--output-dir results]
"""

import argparse
import json
from dataclasses import asdict
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import to_rgb
from numpy.typing import NDArray

from dualgrav.disturbances import Kick, breathing_kick, mixed_kick, uniform_kick
from dualgrav.dynamics import trace_back
from dualgrav.estimators import acceleration_error
from dualgrav.populations import COLD_SIGMA_KMS, HOT_SIGMA_KMS, isothermal
from dualgrav.potentials import DiscHaloPotential, Potential
from dualgrav.provenance import run_metadata
from dualgrav.simulation import Grid, simulate
from dualgrav.units import KMS_TO_PC_PER_MYR

KICK_AMPLITUDE_KMS = 5.0
BREATHING_SCALE_HEIGHT = 500.0
KICKS = {
    "uniform": uniform_kick(KICK_AMPLITUDE_KMS),
    "breathing": breathing_kick(KICK_AMPLITUDE_KMS, BREATHING_SCALE_HEIGHT),
    "mixed": mixed_kick(KICK_AMPLITUDE_KMS, BREATHING_SCALE_HEIGHT),
}
POPULATIONS = {"cold": COLD_SIGMA_KMS, "hot": HOT_SIGMA_KMS}
COLOURS = {"cold": "#257de0", "hot": "#f47230"}
ESTIMATOR = "jeans_central"
ERROR_HEIGHT_PC = 400.0
FRAME_STEP_MYR = 5
ATLAS_COLUMNS = 11

# Axes of the density images, and of the number density profiles.
PHASE_Z_PC = np.linspace(-2000, 2000, 161)
PHASE_V_KMS = np.linspace(-80, 80, 121)
PROFILE_Z_PC = np.linspace(-800, 800, 81)
PROFILE_V_KMS = np.linspace(-90, 90, 361)


def origins(
    z_pc: NDArray[np.float64],
    v_kms: NDArray[np.float64],
    potential: Potential,
    grid: Grid,
) -> list[tuple[NDArray[np.float64], NDArray[np.float64]]]:
    """Find where the stars at each grid point were at t = 0, for every frame.

    The potential is fixed, so this serves every kick and population.
    """
    z, v = np.meshgrid(z_pc, v_kms * KMS_TO_PC_PER_MYR)
    return list(
        trace_back(
            z,
            v,
            potential,
            grid.dt,
            round(FRAME_STEP_MYR / grid.dt),
            round(grid.t_max / FRAME_STEP_MYR),
        )
    )


def densities(
    traced: list[tuple[NDArray[np.float64], NDArray[np.float64]]],
    kick: Kick,
    sigma_kms: float,
    potential: Potential,
) -> NDArray[np.float64]:
    """Return f with axes (frame, velocity, height) from traced orbits."""
    return np.array(
        [isothermal(z0, v0 - kick(z0), sigma_kms, potential) for z0, v0 in traced]
    )


def number_density(f: NDArray[np.float64]) -> NDArray[np.float64]:
    """Return ν(z) at each frame, as a share of the undisturbed peak.

    The first argument has axes (frame, velocity, height). A kick moves stars in
    velocity only, so the first frame has the undisturbed number density.
    """
    number = f.sum(axis=1)
    return number / number[0].max()


def atlas(f: NDArray[np.float64], colour: str) -> NDArray[np.uint8]:
    """Tile the frames into one image, with the density as opacity.

    Opacity is the square root of the density, which shows the faint outer
    pattern. Frames run along rows, and velocity increases up each frame.
    """
    frames, n_v, n_z = f.shape
    rows = -(-frames // ATLAS_COLUMNS)
    image = np.zeros((rows * n_v, ATLAS_COLUMNS * n_z, 4), dtype=np.uint8)
    image[..., :3] = np.round(255 * np.array(to_rgb(colour)))
    for index, frame in enumerate(f):
        row, column = divmod(index, ATLAS_COLUMNS)
        alpha = np.round(255 * np.sqrt(np.clip(frame[::-1], 0, 1)))
        image[row * n_v : (row + 1) * n_v, column * n_z : (column + 1) * n_z, 3] = alpha
    return image


def main() -> None:
    """Compute the frames and write them with their metadata."""
    parser = argparse.ArgumentParser(description="Compute frames for animations.")
    parser.add_argument("--output-dir", type=Path, default=Path("results"))
    output_dir = parser.parse_args().output_dir
    output_dir.mkdir(parents=True, exist_ok=True)

    potential, grid = DiscHaloPotential(), Grid()
    truth = potential.acceleration([ERROR_HEIGHT_PC])
    phase = origins(PHASE_Z_PC, PHASE_V_KMS, potential, grid)
    profile = origins(PROFILE_Z_PC, PROFILE_V_KMS, potential, grid)

    errors, profiles = {}, {}
    for kick_name, kick in KICKS.items():
        for population, sigma in POPULATIONS.items():
            f = densities(phase, kick, sigma, potential)
            path = output_dir / f"animation_{kick_name}_{population}.png"
            plt.imsave(path, atlas(f, COLOURS[population]))
            snapshots = simulate(sigma, kick, potential, [ERROR_HEIGHT_PC], grid)
            error = acceleration_error(snapshots, truth, ESTIMATOR)[:, 0]
            errors[f"{kick_name}_{population}"] = np.round(error, 4).tolist()
        nu = number_density(densities(profile, kick, COLD_SIGMA_KMS, potential))
        profiles[kick_name] = np.round(nu, 4).tolist()

    metadata = run_metadata(
        {
            "potential": {"type": type(potential).__name__, **asdict(potential)},
            "grid": asdict(grid),
            "sigma_kms": POPULATIONS,
            "kicks": list(KICKS),
            "kick_amplitude_kms": KICK_AMPLITUDE_KMS,
            "breathing_scale_height_pc": BREATHING_SCALE_HEIGHT,
            "estimator": ESTIMATOR,
            "error_height_pc": ERROR_HEIGHT_PC,
        },
        seed=None,
    )
    data = {
        "frame_step_myr": FRAME_STEP_MYR,
        "error_step_myr": grid.t_output,
        "atlas_columns": ATLAS_COLUMNS,
        "phase_z_pc": [PHASE_Z_PC[0], PHASE_Z_PC[-1], PHASE_Z_PC.size],
        "phase_v_kms": [PHASE_V_KMS[0], PHASE_V_KMS[-1], PHASE_V_KMS.size],
        "profile_z_pc": PROFILE_Z_PC.tolist(),
        "errors_kms_per_myr": errors,
        "profiles": profiles,
        "metadata": metadata,
    }
    path = output_dir / "animation.json"
    path.write_text(json.dumps(data, separators=(",", ":")) + "\n", encoding="utf-8")
    print(f"Wrote {path} and the images beside it")


if __name__ == "__main__":
    main()
