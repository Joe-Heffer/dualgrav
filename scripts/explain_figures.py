"""Draw figures that explain the method, and write their metadata.

One figure shows the development slice of decision 0002. The other shows a toy
population after a breathing kick, and the error in a steady-state estimate.
Neither uses survey data.

Usage: uv run python scripts/explain_figures.py [--output-dir results]
"""

import argparse
import json
from dataclasses import asdict
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.axes import Axes
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Circle, Rectangle, Wedge

from dualgrav.disturbances import breathing_kick
from dualgrav.dynamics import trace_back
from dualgrav.estimators import acceleration_error
from dualgrav.populations import COLD_SIGMA_KMS, HOT_SIGMA_KMS, isothermal
from dualgrav.potentials import DiscHaloPotential
from dualgrav.provenance import run_metadata
from dualgrav.simulation import Grid, simulate
from dualgrav.units import KMS_TO_PC_PER_MYR

# The development slice and first-pass sample, from decision 0002.
LONGITUDE_DEG = (60.0, 120.0)
DISTANCE_KPC = (0.5, 2.0)
ABS_HEIGHT_PC = (200.0, 1200.0)
MEASUREMENT_HEIGHTS_PC = (400.0, 800.0)
SUN_HEIGHT_PC = 20.8

KICK_AMPLITUDE_KMS = 5.0
BREATHING_SCALE_HEIGHT = 500.0
SNAPSHOT_TIMES_MYR = (0, 200, 500)
SNAPSHOT_STEP_MYR = 100
ERROR_HEIGHT_PC = 400.0
ESTIMATOR = "jeans"
POPULATIONS = {"cold": COLD_SIGMA_KMS, "hot": HOT_SIGMA_KMS}

COLOURS = {"cold": "#257de0", "hot": "#f47230"}
PALE_BLUE = "#cce3fd"
INK, MUTED, BASELINE, GRIDLINE = "#191919", "#666666", "#c2c2c2", "#e7e7e7"
STYLE = {
    "font.size": 10,
    "text.color": INK,
    "axes.labelcolor": MUTED,
    "xtick.color": MUTED,
    "ytick.color": MUTED,
    "axes.edgecolor": BASELINE,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.titlelocation": "left",
    "axes.titlesize": 11,
}


def draw_slice_from_above(ax: Axes) -> None:
    """Draw the slice seen from the north Galactic pole.

    The Galactic centre (l = 0°) is down the page, so l = 90°, the direction of
    rotation, is to the right.
    """
    edge = 3.2
    start, stop = (longitude - 90 for longitude in LONGITUDE_DEG)
    inner, outer = DISTANCE_KPC
    ax.add_patch(Wedge((0, 0), edge, start, stop, color=PALE_BLUE, linewidth=0))
    ax.add_patch(
        Wedge(
            (0, 0),
            outer,
            start,
            stop,
            width=outer - inner,
            color=COLOURS["cold"],
            linewidth=0,
        )
    )
    for radius in (1, 2, 3):
        ax.add_patch(
            Circle(
                (0, 0), radius, fill=False, edgecolor=GRIDLINE, linewidth=0.8, zorder=0
            )
        )
    ax.plot(0, 0, "o", markersize=9, color=INK)
    ax.text(-0.15, 0.15, "Sun", ha="right")
    ax.annotate(
        "", (0, -3.1), (0, -2.2), arrowprops={"arrowstyle": "->", "color": MUTED}
    )
    ax.text(-0.15, -2.75, "to Galactic centre", ha="right", color=MUTED)
    for longitude, y in zip(LONGITUDE_DEG, (-1.85, 1.72), strict=True):
        ax.text(2.55, y, f"l = {longitude:.0f}°", color=MUTED)
    centred = {"ha": "center", "va": "center"}
    ax.text(1.25, 0, "First-pass\nsample", color="white", weight="bold", **centred)
    ax.text(2.6, 0, "Rest of\nslice", **centred)
    ax.text(-1.6, 1.35, "Kept for the\nfinal result", color=MUTED, **centred)
    ax.set(
        xlim=(-3.3, 3.4),
        ylim=(-3.3, 3.3),
        aspect="equal",
        xlabel="Distance along the plane (kpc)",
        ylabel="Distance along the plane (kpc)",
        title="From above: which stars we may use",
    )


def draw_slice_from_side(ax: Axes) -> None:
    """Draw the heights sampled on each side of the plane."""
    inner, outer = DISTANCE_KPC
    low, high = ABS_HEIGHT_PC
    centred = {"ha": "center", "va": "center"}
    for side in (1, -1):
        ax.add_patch(
            Rectangle(
                (inner, low if side > 0 else -high),
                outer - inner,
                high - low,
                color=COLOURS["cold"],
                linewidth=0,
            )
        )
        for height in MEASUREMENT_HEIGHTS_PC:
            y = side * height
            ax.plot(
                [inner, outer], [y, y], color="white", linewidth=1.5, linestyle="--"
            )
            ax.text(
                outer + 0.04,
                y,
                f"{y:.0f} pc".replace("-", "−"),
                va="center",
                color=MUTED,
            )
        ax.text(
            (inner + outer) / 2,
            side * 1010,
            "First-pass sample",
            color="white",
            weight="bold",
            **centred,
        )
    ax.axhline(0, color=BASELINE, linewidth=1)
    ax.plot(0, SUN_HEIGHT_PC, "o", markersize=9, color=INK)
    ax.text(0.06, 90, "Sun")
    ax.text(
        (inner + outer) / 2,
        0,
        "Near the plane: left out",
        color=MUTED,
        bbox={"facecolor": "white", "edgecolor": "none"},
        **centred,
    )
    ax.set(
        xlim=(-0.1, 2.4),
        ylim=(-1350, 1350),
        xlabel="Distance along the plane (kpc)",
        ylabel="Height above the plane (pc)",
        title="From the side: heights we measure at (dashed)",
    )


def plot_slice(path: Path) -> None:
    """Draw the development slice from above and from the side."""
    fig, (above, side) = plt.subplots(1, 2, figsize=(11, 5.2), layout="constrained")
    draw_slice_from_above(above)
    draw_slice_from_side(side)
    fig.savefig(path, dpi=200)
    plt.close(fig)


def plot_toy(path: Path, potential: DiscHaloPotential, grid: Grid) -> None:
    """Draw the cold population after a kick, and the error in both populations."""
    kick = breathing_kick(KICK_AMPLITUDE_KMS, BREATHING_SCALE_HEIGHT)
    heights = np.linspace(-1200, 1200, 301)
    velocities_kms = np.linspace(-60, 60, 301)
    z, v = np.meshgrid(heights, velocities_kms * KMS_TO_PC_PER_MYR)
    origins = list(
        trace_back(
            z,
            v,
            potential,
            grid.dt,
            round(SNAPSHOT_STEP_MYR / grid.dt),
            max(SNAPSHOT_TIMES_MYR) // SNAPSHOT_STEP_MYR,
        )
    )
    fig = plt.figure(figsize=(11, 8), layout="constrained")
    layout = fig.add_gridspec(2, len(SNAPSHOT_TIMES_MYR))
    colour_map = LinearSegmentedColormap.from_list(
        "blues", ["#ffffff", PALE_BLUE, "#84b9f3", "#257de0", "#0e3d7e"]
    )
    panels = []
    for column, time in enumerate(SNAPSHOT_TIMES_MYR):
        z0, v0 = origins[time // SNAPSHOT_STEP_MYR]
        f = isothermal(z0, v0 - kick(z0), COLD_SIGMA_KMS, potential)
        ax = fig.add_subplot(layout[0, column])
        # The square root makes the faint outer pattern visible.
        image = ax.pcolormesh(
            heights,
            velocities_kms,
            np.sqrt(f / f.max()),
            cmap=colour_map,
            vmin=0,
            vmax=1,
        )
        ax.set(
            title=f"{time} Myr later" if time else "Just after the kick",
            xlabel="Height (pc)",
        )
        panels.append(ax)
    panels[0].set_ylabel("Vertical velocity (km/s)")
    bar = fig.colorbar(image, ax=panels, ticks=[0, 0.5, 1])
    bar.ax.set_yticklabels(["0", "25%", "100%"])
    bar.set_label("Cold star density, share of peak")
    bar.outline.set_visible(False)

    ax = fig.add_subplot(layout[1, :])
    truth = potential.acceleration([ERROR_HEIGHT_PC])
    truth_kms = np.abs(truth) / KMS_TO_PC_PER_MYR
    ax.axhline(0, color=MUTED, linewidth=1)
    for population, sigma in POPULATIONS.items():
        snapshots = simulate(sigma, kick, potential, [ERROR_HEIGHT_PC], grid)
        error = acceleration_error(snapshots, truth, ESTIMATOR) / truth_kms
        ax.plot(
            snapshots.times,
            100 * error[:, 0],
            color=COLOURS[population],
            linewidth=2,
            label=f"{population.capitalize()} population ({sigma:.0f} km/s)",
        )
    ax.grid(axis="y", color=GRIDLINE, linewidth=0.6)
    ax.set_axisbelow(True)
    ax.legend(frameon=False, loc="upper right")
    ax.set(
        xlim=(0, grid.t_max),
        xlabel="Time since the kick (Myr)",
        ylabel="Error, % of true acceleration",
        title=f"Error in measured gravity at {ERROR_HEIGHT_PC:.0f} pc, "
        "if we assume the disc is undisturbed",
    )
    fig.suptitle(
        "Simulated toy model: a breathing kick winds up the cold stars and biases "
        "the gravity estimate\nFixed potential, no self-gravity, Jeans estimator, "
        f"{KICK_AMPLITUDE_KMS:.0f} km/s kick",
        x=0.01,
        ha="left",
        fontsize=11,
    )
    fig.savefig(path, dpi=200)
    plt.close(fig)


def main() -> None:
    """Draw both figures and write their metadata."""
    parser = argparse.ArgumentParser(description="Draw figures of the method.")
    parser.add_argument("--output-dir", type=Path, default=Path("results"))
    output_dir = parser.parse_args().output_dir
    output_dir.mkdir(parents=True, exist_ok=True)

    potential, grid = DiscHaloPotential(), Grid()
    metadata = run_metadata(
        {
            "slice": {
                "longitude_deg": LONGITUDE_DEG,
                "distance_kpc": DISTANCE_KPC,
                "abs_height_pc": ABS_HEIGHT_PC,
                "measurement_heights_pc": MEASUREMENT_HEIGHTS_PC,
                "sun_height_pc": SUN_HEIGHT_PC,
            },
            "toy": {
                "potential": {"type": type(potential).__name__, **asdict(potential)},
                "grid": asdict(grid),
                "sigma_kms": POPULATIONS,
                "kick": "breathing",
                "kick_amplitude_kms": KICK_AMPLITUDE_KMS,
                "breathing_scale_height_pc": BREATHING_SCALE_HEIGHT,
                "snapshot_times_myr": SNAPSHOT_TIMES_MYR,
                "error_height_pc": ERROR_HEIGHT_PC,
                "estimator": ESTIMATOR,
            },
        },
        seed=None,
    )
    slice_figure, toy_figure, record = (
        output_dir / f"explain_{name}"
        for name in ("slice.png", "toy.png", "figures.json")
    )
    with plt.rc_context(STYLE):
        plot_slice(slice_figure)
        plot_toy(toy_figure, potential, grid)
    record.write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    for path in (slice_figure, toy_figure, record):
        print(f"Wrote {path}")


if __name__ == "__main__":
    main()
