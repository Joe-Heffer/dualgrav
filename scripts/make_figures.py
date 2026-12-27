"""Draw figures that explain the method.

The first shows where the development slice is. It is a diagram, with no stars.
The second shows the toy model after a breathing kick: how cold and hot
populations settle, and the error in a steady-state acceleration estimate from
each. It is simulated.

Usage: uv run python scripts/make_figures.py [--output-dir results]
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
from matplotlib.patches import Rectangle, Wedge

from dualgrav.disturbances import breathing_kick
from dualgrav.estimators import acceleration_error
from dualgrav.populations import COLD_SIGMA_KMS, HOT_SIGMA_KMS
from dualgrav.potentials import DiscHaloPotential
from dualgrav.provenance import run_metadata
from dualgrav.simulation import Grid, Snapshots, simulate
from dualgrav.units import KMS_TO_PC_PER_MYR

# The slice and the first-pass cuts, from docs/decisions/0002-development-slice.md.
LONGITUDES_DEG = (60.0, 120.0)
DISTANCES_KPC = (0.5, 2.0)
SAMPLE_HEIGHTS_PC = (200.0, 1200.0)
WINDOW_CENTRES_PC = (400.0, 800.0)
WINDOW_HALF_WIDTH_PC = 200.0
SUN_HEIGHT_PC = 20.8

POTENTIAL = DiscHaloPotential()
KICK_AMPLITUDE_KMS = 5.0
BREATHING_SCALE_HEIGHT = 500.0
POPULATIONS = {"cold": COLD_SIGMA_KMS, "hot": HOT_SIGMA_KMS}
ESTIMATOR = "jeans"
ERROR_HEIGHT_PC = 400.0
ERROR_GRID = Grid()
# The maps need every height but few times, and a coarser velocity grid.
MAP_HEIGHTS_PC = np.linspace(-1200, 1200, 241)
MAP_V_MAX_KMS = 60.0
MAP_GRID = Grid(v_max=MAP_V_MAX_KMS * KMS_TO_PC_PER_MYR, n_v=241, t_output=200.0)

INK, MUTED, PALE = "#191919", "#666666", "#cccccc"
SLICE_COLOUR = "#257de0"
COLOURS = {"cold": "#257de0", "hot": "#f47230"}


def style(ax: Axes, title: str) -> None:
    """Apply the shared look to one panel."""
    ax.set_title(title, loc="left", fontsize=10, color=INK)
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color(PALE)
    ax.tick_params(colors=MUTED, labelsize=9)
    ax.xaxis.label.set(color=MUTED, fontsize=9)
    ax.yaxis.label.set(color=MUTED, fontsize=9)


def draw_slice_from_above(ax: Axes) -> None:
    """Draw the slice in the plane, with the Galactic centre to the right.

    Longitude l is the angle at the Sun, from the Galactic centre towards the
    direction of rotation. Seen from the north, the disc rotates clockwise, which
    puts l = 90° at the top.
    """
    near, far = DISTANCES_KPC
    edge = 2.6
    ax.add_patch(
        Wedge((0, 0), 10, *LONGITUDES_DEG, color=SLICE_COLOUR, alpha=0.12, lw=0)
    )
    ax.add_patch(
        Wedge((0, 0), far, *LONGITUDES_DEG, width=far - near, color=SLICE_COLOUR, lw=0)
    )
    for longitude in LONGITUDES_DEG:
        angle = np.radians(longitude)
        ax.plot(
            [0, 10 * np.cos(angle)], [0, 10 * np.sin(angle)], color=SLICE_COLOUR, lw=1
        )
        ax.text(
            2.45 * np.cos(angle) + np.sign(np.cos(angle)) * 0.12,
            2.45 * np.sin(angle),
            f"l = {longitude:.0f}°",
            ha="left" if np.cos(angle) > 0 else "right",
            va="center",
            fontsize=9,
            color=INK,
        )
    ax.text(0, 1.25, "First-pass\nsample", ha="center", va="center", color="white")
    ax.text(0, 2.28, "Slice, at any\ndistance", ha="center", va="center", color=INK)
    ax.plot(0, 0, "o", color=INK, ms=7)
    ax.text(-0.12, -0.12, "Sun", ha="right", va="top", color=INK)
    arrow = {"arrowstyle": "->", "color": MUTED}
    ax.annotate("", (1.5, 0), (0.15, 0), arrowprops=arrow)
    ax.text(1.5, -0.12, "To Galactic centre", ha="right", va="top", color=MUTED)
    ax.annotate("", (-1.7, 1.2), (-1.7, 0.2), arrowprops=arrow)
    ax.text(-1.7, 0.1, "Rotation", ha="center", va="top", color=MUTED)
    ax.set(xlim=(-edge, edge), ylim=(-0.6, edge), aspect="equal")
    ax.set(xlabel="Distance towards Galactic centre (kpc)")
    ax.set(ylabel="Distance towards rotation (kpc)")
    style(ax, "From above")


def draw_slice_from_side(ax: Axes) -> None:
    """Draw the sample's heights, with the two height windows on each side."""
    near, far = DISTANCES_KPC
    low, high = (height / 1000 for height in SAMPLE_HEIGHTS_PC)
    ax.axvspan(0, 10, color=SLICE_COLOUR, alpha=0.12, lw=0)
    ax.text(1.25, 1.3, "Slice, at any height", ha="center", va="center", color=INK)
    ax.axhline(0, color=MUTED, lw=1)
    ax.text(2.55, 0.03, "Galactic plane", ha="right", va="bottom", color=MUTED)
    for side in (1, -1):
        ax.add_patch(
            Rectangle(
                (near, min(side * low, side * high)),
                far - near,
                high - low,
                color=SLICE_COLOUR,
                lw=0,
            )
        )
        for centre in WINDOW_CENTRES_PC:
            middle = side * centre / 1000
            half = WINDOW_HALF_WIDTH_PC / 1000
            ax.plot([2.08, 2.08], [middle - half + 0.02, middle + half - 0.02], c=INK)
            ax.text(
                2.14, middle, f"{side * centre:+.0f} pc\nwindow", va="center", color=INK
            )
        ax.text(
            (near + far) / 2,
            side * (low + high) / 2,
            "First-pass sample",
            ha="center",
            va="center",
            color="white",
        )
    ax.plot(0, SUN_HEIGHT_PC / 1000, "o", color=INK, ms=7)
    ax.text(0, 0.1, "Sun", ha="center", va="bottom", color=INK)
    ax.set(xlim=(-0.2, 2.6), ylim=(-1.4, 1.4), aspect="equal")
    ax.set(xlabel="Distance from the Sun along the plane (kpc)")
    ax.set(ylabel="Height above the plane (kpc)")
    style(ax, "From the side")


def plot_slice(path: Path) -> None:
    """Draw the development slice from above and from the side."""
    fig, axes = plt.subplots(
        1, 2, figsize=(10.5, 5), width_ratios=(1.45, 1), layout="constrained"
    )
    draw_slice_from_above(axes[0])
    draw_slice_from_side(axes[1])
    fig.suptitle(
        "The development slice: the part of the sky used to build the analysis",
        x=0.01,
        ha="left",
        fontsize=12,
        color=INK,
    )
    fig.supxlabel(
        "Diagram of the cuts in decision 0002. No stars are plotted.",
        x=0.01,
        ha="left",
        fontsize=9,
        color=MUTED,
    )
    fig.savefig(path, dpi=200)
    plt.close(fig)


def plot_toy_model(
    path: Path, maps: dict[str, Snapshots], errors: dict[str, Snapshots]
) -> None:
    """Draw each population settling after the kick, above its error over time."""
    times = maps["cold"].times
    fig = plt.figure(figsize=(10.5, 9), layout="constrained")
    grid = fig.add_gridspec(3, len(times), height_ratios=(1, 1, 1.1))
    for row, (population, snapshots) in enumerate(maps.items()):
        colours = LinearSegmentedColormap.from_list(
            population, ["white", COLOURS[population], INK]
        )
        for column, time in enumerate(times):
            ax = fig.add_subplot(grid[row, column])
            image = ax.pcolormesh(
                snapshots.velocities / KMS_TO_PC_PER_MYR,
                snapshots.heights,
                snapshots.f[column, :, 1],
                cmap=colours,
                vmin=0,
                vmax=1,
                rasterized=True,
            )
            ax.axhline(ERROR_HEIGHT_PC, color=MUTED, lw=0.8, ls="--")
            when = "just after kick" if time == 0 else f"{time:.0f} Myr"
            style(ax, f"{population.capitalize()}, {when}")
            ax.set_xticks([-50, 0, 50])
            ax.tick_params(labelbottom=row == 1, labelleft=column == 0)
            if column == 0:
                ax.set_ylabel("Height (pc)", color=MUTED)
            if row == 1:
                ax.set_xlabel("Vertical velocity (km/s)", color=MUTED)
        bar = fig.colorbar(image, ax=ax, pad=0.02)
        bar.set_label("Phase-space density (peak = 1)", color=MUTED, fontsize=9)
        bar.ax.tick_params(colors=MUTED, labelsize=9)
        bar.outline.set_visible(False)

    ax = fig.add_subplot(grid[2, :])
    ax.axhline(0, color=MUTED, lw=0.8)
    truth = POTENTIAL.acceleration([ERROR_HEIGHT_PC])
    for population, snapshots in errors.items():
        error = acceleration_error(snapshots, truth, ESTIMATOR)[:, 0]
        ax.plot(
            snapshots.times[1:],
            error[1:],
            color=COLOURS[population],
            lw=2,
            label=f"{population.capitalize()} ({POPULATIONS[population]:.0f} km/s)",
        )
    ax.set(xlim=(0, ERROR_GRID.t_max), xlabel="Time after kick (Myr)")
    ax.set(ylabel="Estimate minus truth (km/s/Myr)")
    ax.grid(axis="y", color="#e5e5e5", lw=0.6)
    ax.legend(frameon=False, fontsize=9, labelcolor=MUTED, loc="upper right", ncols=2)
    style(
        ax,
        f"Error in the {ESTIMATOR.capitalize()} estimate of acceleration, "
        f"{ERROR_HEIGHT_PC:.0f} pc above the plane (dashed lines). "
        f"True value: {truth[0] / KMS_TO_PC_PER_MYR:.2f} km/s/Myr",
    )
    fig.suptitle(
        "Simulated: two populations settle after the same breathing kick",
        x=0.01,
        ha="left",
        fontsize=12,
        color=INK,
    )
    fig.supxlabel(
        f"1D toy model with a fixed potential and no self-gravity. The kick is "
        f"{KICK_AMPLITUDE_KMS:.0f} km/s away from the plane at large heights. "
        "No real data.",
        x=0.01,
        ha="left",
        fontsize=9,
        color=MUTED,
    )
    fig.savefig(path, dpi=200)
    plt.close(fig)


def main() -> None:
    """Draw every figure and record how it was made."""
    parser = argparse.ArgumentParser(description="Draw figures of the method.")
    parser.add_argument("--output-dir", type=Path, default=Path("results"))
    output_dir = parser.parse_args().output_dir
    output_dir.mkdir(parents=True, exist_ok=True)

    kick = breathing_kick(KICK_AMPLITUDE_KMS, BREATHING_SCALE_HEIGHT)
    maps, errors = (
        {
            population: simulate(sigma, kick, POTENTIAL, heights, grid)
            for population, sigma in POPULATIONS.items()
        }
        for heights, grid in (
            (MAP_HEIGHTS_PC, MAP_GRID),
            ([ERROR_HEIGHT_PC], ERROR_GRID),
        )
    )
    metadata = run_metadata(
        {
            "development_slice": {
                "simulated": False,
                "longitudes_deg": LONGITUDES_DEG,
                "distances_kpc": DISTANCES_KPC,
                "sample_heights_pc": SAMPLE_HEIGHTS_PC,
                "window_centres_pc": WINDOW_CENTRES_PC,
                "window_half_width_pc": WINDOW_HALF_WIDTH_PC,
                "sun_height_pc": SUN_HEIGHT_PC,
            },
            "toy_model": {
                "simulated": True,
                "potential": {"type": type(POTENTIAL).__name__, **asdict(POTENTIAL)},
                "sigma_kms": POPULATIONS,
                "kick": "breathing",
                "kick_amplitude_kms": KICK_AMPLITUDE_KMS,
                "breathing_scale_height_pc": BREATHING_SCALE_HEIGHT,
                "estimator": ESTIMATOR,
                "error_height_pc": ERROR_HEIGHT_PC,
                "error_grid": asdict(ERROR_GRID),
                "map_heights_pc": MAP_HEIGHTS_PC.tolist(),
                "map_grid": asdict(MAP_GRID),
            },
        },
        seed=None,
    )
    slice_figure = output_dir / "figure_development_slice.png"
    toy_figure = output_dir / "figure_toy_model.png"
    record = output_dir / "figures.json"
    plot_slice(slice_figure)
    plot_toy_model(toy_figure, maps, errors)
    record.write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    for path in (slice_figure, toy_figure, record):
        print(f"Wrote {path}")


if __name__ == "__main__":
    main()
