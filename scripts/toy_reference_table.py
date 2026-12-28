"""Run the toy model and write its table of errors, a figure and metadata.

Cold and hot populations receive a uniform or breathing kick in a fixed
potential. The script measures the error in three steady-state estimates of the
acceleration.

Usage: uv run python scripts/toy_reference_table.py [--output-dir results]
"""

import argparse
import csv
import json
from dataclasses import asdict
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from numpy.typing import NDArray

from dualgrav.disturbances import breathing_kick, uniform_kick
from dualgrav.estimators import ESTIMATORS, acceleration_error
from dualgrav.metrics import TIME_WINDOWS, windowed_rms
from dualgrav.populations import COLD_SIGMA_KMS, HOT_SIGMA_KMS
from dualgrav.potentials import DiscHaloPotential
from dualgrav.provenance import run_metadata
from dualgrav.simulation import Grid, simulate
from dualgrav.units import KMS_TO_PC_PER_MYR

HEIGHTS = (400.0, 800.0)
KICK_AMPLITUDE_KMS = 5.0
BREATHING_SCALE_HEIGHT = 500.0
KICKS = {
    "uniform": uniform_kick(KICK_AMPLITUDE_KMS),
    "breathing": breathing_kick(KICK_AMPLITUDE_KMS, BREATHING_SCALE_HEIGHT),
}
POPULATIONS = {"cold": COLD_SIGMA_KMS, "hot": HOT_SIGMA_KMS}
ESTIMATOR_LABELS = {
    "least_squares": "Least squares",
    "jeans_central": "Jeans, mean subtracted",
    "jeans_raw": "Jeans, ⟨v²⟩",
}
COLOURS = {"cold": "#257de0", "hot": "#f47230"}

Errors = dict[tuple[str, str, str], NDArray[np.float64]]
"""Errors in km/s/Myr by (kick, population, estimator)."""


def write_table(path: Path, errors: Errors, times: NDArray, truth_kms: NDArray) -> None:
    """Write one row per kick, height, time window, estimator and population."""
    with path.open("w", newline="", encoding="utf-8") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(
            [
                "kick",
                "height_pc",
                "window_start_myr",
                "window_stop_myr",
                "estimator",
                "population",
                "sigma_kms",
                "true_acceleration_kms_per_myr",
                "rms_error_kms_per_myr",
            ]
        )
        for (kick, population, estimator), error in errors.items():
            for window in TIME_WINDOWS:
                values = windowed_rms(error, times, window)
                for height, truth, value in zip(
                    HEIGHTS, truth_kms, values, strict=True
                ):
                    writer.writerow(
                        [
                            kick,
                            height,
                            *window,
                            estimator,
                            population,
                            POPULATIONS[population],
                            f"{truth:.4f}",
                            f"{value:.4f}",
                        ]
                    )


def plot_errors(path: Path, errors: Errors, times: NDArray, i_height: int) -> None:
    """Plot error against time, with a panel for each estimator and kick."""
    ink, muted = "#191919", "#666666"
    fig, axes = plt.subplots(
        len(ESTIMATORS), len(KICKS), figsize=(9, 8.5), sharex=True, sharey=True
    )
    for row, estimator in zip(axes, ESTIMATORS, strict=True):
        for ax, kick in zip(row, KICKS, strict=True):
            ax.axhline(0, color=muted, linewidth=0.8)
            for population, sigma in POPULATIONS.items():
                ax.plot(
                    times[1:],
                    errors[kick, population, estimator][1:, i_height],
                    color=COLOURS[population],
                    linewidth=1.5,
                    label=f"{population.capitalize()} ({sigma:.0f} km/s)",
                )
            ax.set_title(
                f"{ESTIMATOR_LABELS[estimator]}, {kick} kick",
                loc="left",
                fontsize=10,
                color=ink,
            )
            ax.set_xlim(0, times[-1])
            ax.grid(axis="y", color="#e5e5e5", linewidth=0.6)
            ax.set_axisbelow(True)
            ax.spines[["top", "right"]].set_visible(False)
            ax.spines[["left", "bottom"]].set_color("#cccccc")
            ax.tick_params(colors=muted, labelsize=9)
    fig.supxlabel("Time after kick (Myr)", fontsize=10, color=muted)
    fig.supylabel("Acceleration error (km/s/Myr)", fontsize=10, color=muted)
    fig.suptitle(
        f"Toy model: steady-state acceleration error {HEIGHTS[i_height]:.0f} pc "
        "above the plane",
        x=0.02,
        ha="left",
        fontsize=12,
        color=ink,
    )
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(
        handles,
        labels,
        loc="upper left",
        bbox_to_anchor=(0.01, 0.97),
        ncols=2,
        frameon=False,
        fontsize=10,
        labelcolor=muted,
    )
    fig.tight_layout(rect=(0, 0, 1, 0.955))
    fig.savefig(path, dpi=200)
    plt.close(fig)


def main() -> None:
    """Run every case and write the results."""
    parser = argparse.ArgumentParser(description="Run the toy model from end to end.")
    parser.add_argument("--output-dir", type=Path, default=Path("results"))
    output_dir = parser.parse_args().output_dir
    output_dir.mkdir(parents=True, exist_ok=True)

    potential, grid = DiscHaloPotential(), Grid()
    truth = potential.acceleration(HEIGHTS)
    errors: Errors = {}
    times = np.empty(0)
    for kick_name, kick in KICKS.items():
        for population, sigma in POPULATIONS.items():
            snapshots = simulate(sigma, kick, potential, HEIGHTS, grid)
            times = snapshots.times
            for name in ESTIMATORS:
                errors[kick_name, population, name] = acceleration_error(
                    snapshots, truth, name
                )

    metadata = run_metadata(
        {
            "potential": {"type": type(potential).__name__, **asdict(potential)},
            "grid": asdict(grid),
            "heights_pc": HEIGHTS,
            "sigma_kms": POPULATIONS,
            "kicks": list(KICKS),
            "kick_amplitude_kms": KICK_AMPLITUDE_KMS,
            "breathing_scale_height_pc": BREATHING_SCALE_HEIGHT,
            "estimators": list(ESTIMATORS),
            "time_windows_myr": TIME_WINDOWS,
        },
        seed=None,
    )
    stem = output_dir / "toy_reference"
    table, figure, record = (
        stem.with_suffix(suffix) for suffix in (".csv", ".png", ".json")
    )
    write_table(table, errors, times, truth / KMS_TO_PC_PER_MYR)
    plot_errors(figure, errors, times, i_height=0)
    record.write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    for path in (table, figure, record):
        print(f"Wrote {path}")


if __name__ == "__main__":
    main()
