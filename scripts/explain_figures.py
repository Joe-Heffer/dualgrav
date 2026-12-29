"""Draw figures that explain the method, and write their metadata.

The figures show the development slice and the choice of two populations from
docs/methods/, the populations in the toy model, and a toy population after a
breathing kick with the error in a steady-state estimate. The last figure shows the
first-pass estimates from real stars. None of these reads survey data. Star counts are
copied from docs/methods/sample.md, and estimates from docs/results/first-pass.md.

Two more figures show the real stars: their chemistry, and their numbers against height.
They are drawn only if scripts/select_first_pass_sample.py has written the stars to the
data folder. Copies are kept in docs/images/, because the site build has no survey data.

Usage: uv run python scripts/explain_figures.py [--data-dir data]
           [--output-dir results]
"""

import argparse
import json
from dataclasses import asdict
from itertools import pairwise
from pathlib import Path
from typing import Any, cast

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.artist import Artist
from matplotlib.axes import Axes
from matplotlib.colors import LinearSegmentedColormap, LogNorm
from matplotlib.patches import Circle, Patch, Rectangle, Wedge
from select_first_pass_sample import LINE

from dualgrav.disturbances import breathing_kick
from dualgrav.dynamics import trace_back
from dualgrav.estimators import acceleration_error
from dualgrav.populations import COLD_SIGMA_KMS, HOT_SIGMA_KMS, isothermal
from dualgrav.potentials import DiscHaloPotential
from dualgrav.provenance import load_input, run_metadata
from dualgrav.simulation import Grid, simulate
from dualgrav.units import KMS_TO_PC_PER_MYR

# The development slice and first-pass sample, from docs/methods/sample.md.
LONGITUDE_DEG = (60.0, 120.0)
DISTANCE_KPC = (0.5, 2.0)
ABS_HEIGHT_PC = (200.0, 1200.0)
MEASUREMENT_HEIGHTS_PC = (400.0, 800.0)
SUN_HEIGHT_PC = 20.8
TIER = 2
G_RVS_LIMIT = 13
PARALLAX_ERROR_LIMIT_PERCENT = 10
RUWE_LIMIT = 1.4
ALPHA_GAP_DEX = 0.05
MINIMUM_STARS = {"high": 10_000, "low": 2_000}
# Tier 2 results from docs/methods/sample.md. The data are not read here.
STAR_COUNTS = {"low": 41_781, "gap": 4_945, "high": 5_114}
LINE_MINIMA = (
    (-0.55, 0.191),
    (-0.45, 0.187),
    (-0.35, 0.161),
    (-0.25, 0.153),
    (0.05, 0.085),
)
# Tier 2 `jeans_central` results from docs/results/first-pass.md: the pull towards the
# plane and its standard error in km/s/Myr, at each height in pc.
FIRST_PASS_PULL = {
    "low": {
        -800: (1.68, 0.23),
        -400: (1.39, 0.06),
        400: (1.46, 0.05),
        800: (1.61, 0.15),
    },
    "high": {
        -800: (2.99, 0.76),
        -400: (1.14, 0.60),
        400: (-0.46, 0.62),
        800: (1.45, 0.74),
    },
}
FIRST_PASS_DIFFERENCE = {
    -800: (-1.31, 0.79),
    -400: (0.26, 0.61),
    400: (1.91, 0.62),
    800: (0.16, 0.75),
}
# Range and bin width in dex of the figure of real stars, for [M/H] and [α/M].
ABUNDANCE_RANGE = ((-1.0, 0.5), (-0.1, 0.35))
ABUNDANCE_BIN_DEX = (0.02, 0.006)
COUNT_STEP_PC = 100
ODD_WINDOW_PC = (200, 600)

KICK_AMPLITUDE_KMS = 5.0
BREATHING_SCALE_HEIGHT = 500.0
SNAPSHOT_TIMES_MYR = (0, 200, 500)
SNAPSHOT_STEP_MYR = 100
ERROR_HEIGHT_PC = 400.0
ESTIMATOR = "jeans_central"
POPULATIONS = {"cold": COLD_SIGMA_KMS, "hot": HOT_SIGMA_KMS}

COLOURS = {"cold": "#257de0", "hot": "#f47230"}
PALE_BLUE = "#cce3fd"
INK, MUTED, BASELINE, GRIDLINE = "#191919", "#666666", "#c2c2c2", "#e7e7e7"
STYLE: dict[str, Any] = {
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
    centred: dict[str, Any] = {"ha": "center", "va": "center"}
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
    centred: dict[str, Any] = {"ha": "center", "va": "center"}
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


def draw_selection_steps(ax: Axes) -> None:
    """Draw the cuts from all stars to two populations, as a chain of boxes."""
    inner, outer = DISTANCE_KPC
    low, high = ABS_HEIGHT_PC
    steps = (
        "All stars in Gaia",
        f"Galactic longitude {LONGITUDE_DEG[0]:.0f}° to {LONGITUDE_DEG[1]:.0f}°",
        f"{inner} to {outer:.0f} kpc away, {low:.0f} to {high:,.0f} pc from the plane",
        f"Primary red clump stars (Yu and Chen, Tier {TIER})",
        (
            f"G_RVS below {G_RVS_LIMIT}, parallax error below "
            f"{PARALLAX_ERROR_LIMIT_PERCENT}%,\nRUWE below {RUWE_LIMIT}, "
            "valid radial velocity"
        ),
        "Split by [α/M] from AspGap",
    )
    centred: dict[str, Any] = {"ha": "center", "va": "center"}
    box = {"boxstyle": "round,pad=0.5", "facecolor": "white", "edgecolor": BASELINE}
    rows = np.linspace(0.95, 0.27, len(steps))
    for y, text in zip(rows, steps, strict=True):
        ax.text(0.5, y, text, bbox=box, **centred)
    arrow = {"arrowstyle": "->", "color": MUTED}
    for upper, lower in pairwise(rows):
        ax.annotate("", (0.5, lower + 0.05), (0.5, upper - 0.05), arrowprops=arrow)
    for x, group, colour in ((0.2, "high", "hot"), (0.8, "low", "cold")):
        ax.annotate("", (x, 0.14), (0.5, rows[-1] - 0.045), arrowprops=arrow)
        ax.text(
            x,
            0.07,
            "High-α" if group == "high" else "Low-α",
            color="white",
            weight="bold",
            bbox=box | {"facecolor": COLOURS[colour], "edgecolor": "none"},
            **centred,
        )
        ax.text(
            x,
            -0.04,
            f"at least {MINIMUM_STARS[group]:,} wanted\nper window and side",
            color=MUTED,
            **centred,
        )
    ax.set(xlim=(0, 1), ylim=(-0.1, 1), title="From all stars to two populations")
    ax.axis("off")


def draw_dividing_line(ax: Axes) -> None:
    """Draw the fixed line and gap between the populations, with no stars."""
    metals = np.linspace(-1.0, 0.4, 281)
    line = LINE.alpha(metals)
    half = ALPHA_GAP_DEX / 2
    bottom, top = -0.05, 0.3
    ax.fill_between(
        metals, line + half, top, color=COLOURS["hot"], alpha=0.85, linewidth=0
    )
    ax.fill_between(
        metals, bottom, line - half, color=COLOURS["cold"], alpha=0.85, linewidth=0
    )
    ax.plot(metals, line, color=INK, linestyle="--", linewidth=1)
    ax.plot(*zip(*LINE_MINIMA, strict=True), "o", color=INK, label="Fitted minima")
    centred: dict[str, Any] = {
        "ha": "center",
        "va": "center",
        "color": "white",
        "weight": "bold",
    }
    ax.text(-0.3, 0.25, "High-α population", **centred)
    ax.text(-0.3, 0.04, "Low-α population", **centred)
    ax.legend(frameon=False, loc="upper right", labelcolor="white")
    ax.set(
        xlim=(metals[0], metals[-1]),
        ylim=(bottom, top),
        xlabel="Metals, [M/H] (dex)",
        ylabel="Alpha elements, [α/M] (dex)",
        title=f"The fixed line, with a gap of {ALPHA_GAP_DEX} dex",
    )


def draw_star_counts(ax: Axes) -> None:
    """Draw how the Tier 2 sample divides between the two populations."""
    total = sum(STAR_COUNTS.values())
    colours = {"low": COLOURS["cold"], "gap": BASELINE, "high": COLOURS["hot"]}
    names = {"low": "Low-α", "gap": "In the gap, not used", "high": "High-α"}
    for row, (group, count) in enumerate(STAR_COUNTS.items()):
        ax.barh(row, count, color=colours[group], height=0.6)
        ax.text(
            count + 500,
            row,
            f"{count:,} ({100 * count / total:.0f}%)",
            va="center",
            color=MUTED,
        )
    ax.set_yticks(range(len(STAR_COUNTS)), [names[group] for group in STAR_COUNTS])
    ax.invert_yaxis()
    ax.set(
        xlim=(0, 55_000),
        xlabel="Stars (Tier 2, all heights)",
        title=f"The split of {total:,} stars is far from even",
    )


def plot_selection(path: Path) -> None:
    """Draw how the two populations of real stars are chosen."""
    fig = plt.figure(figsize=(11, 6.8), layout="constrained")
    layout = fig.add_gridspec(2, 2, width_ratios=(1.1, 1), height_ratios=(2, 1))
    draw_selection_steps(fig.add_subplot(layout[:, 0]))
    draw_dividing_line(fig.add_subplot(layout[0, 1]))
    draw_star_counts(fig.add_subplot(layout[1, 1]))
    fig.savefig(path, dpi=200)
    plt.close(fig)


def abundance_groups(stars: dict[str, np.ndarray]) -> dict[str, np.ndarray]:
    """Masks for the low-α stars, the stars in the gap and the high-α stars."""
    high, low = LINE.split(stars["m_h"], stars["alpha_m"])
    return {"low": low, "gap": ~high & ~low, "high": high}


def plot_abundance(path: Path, stars: dict[str, np.ndarray]) -> int:
    """Draw the real stars in chemistry. Return how many lie outside the axes."""
    metals, alpha = stars["m_h"], stars["alpha_m"]
    edges = [
        np.linspace(low, high, round((high - low) / width) + 1)
        for (low, high), width in zip(ABUNDANCE_RANGE, ABUNDANCE_BIN_DEX, strict=True)
    ]
    names = {"low": "Low-α", "gap": "In the gap, not used", "high": "High-α"}
    ramps = {
        "low": (PALE_BLUE, COLOURS["cold"], "#0e3d7e"),
        "gap": (GRIDLINE, "#999999", "#4d4d4d"),
        "high": ("#fde0d0", COLOURS["hot"], "#8a3208"),
    }
    groups = abundance_groups(stars)
    counts = {
        group: np.histogram2d(metals[mask], alpha[mask], edges)[0]
        for group, mask in groups.items()
    }
    # One scale for every group, so that equal depth of colour means equal counts.
    norm = LogNorm(1, max(count.max() for count in counts.values()))
    fig, ax = plt.subplots(figsize=(9, 5.8), layout="constrained")
    handles: list[Artist] = []
    for group, count in counts.items():
        ax.pcolormesh(
            *edges,
            np.ma.masked_equal(count, 0).T,
            cmap=LinearSegmentedColormap.from_list(group, ramps[group]),
            norm=norm,
        )
        label = f"{names[group]}: {np.count_nonzero(groups[group]):,} stars"
        handles.append(Patch(color=ramps[group][1], label=label))
    x = np.linspace(*ABUNDANCE_RANGE[0], 301)
    handles += ax.plot(
        x, LINE.alpha(x), color=INK, linestyle="--", linewidth=1, label="Dividing line"
    )
    ax.legend(handles=handles[::-1], frameon=False, loc="upper right")
    ax.set(
        xlim=ABUNDANCE_RANGE[0],
        ylim=ABUNDANCE_RANGE[1],
        xlabel="Metals, [M/H] (dex)",
        ylabel="Alpha elements, [α/M] (dex)",
    )
    fig.suptitle(
        f"Real stars: {metals.size:,} red clump stars (Tier {TIER}), split by "
        f"chemistry\nDarker means more stars, on a logarithmic scale up to "
        f"{norm.vmax:.0f} per cell. Not corrected for missing stars.",
        x=0.01,
        ha="left",
        fontsize=11,
    )
    fig.savefig(path, dpi=200)
    plt.close(fig)
    return int(metals.size - sum(count.sum() for count in counts.values()))


def height_counts(stars: dict[str, np.ndarray]) -> dict[str, dict[str, list[int]]]:
    """Count stars in steps of height, moving away from the plane on each side."""
    low, high = ABS_HEIGHT_PC
    edges = np.arange(low, high + COUNT_STEP_PC, COUNT_STEP_PC)
    groups = abundance_groups(stars)
    return {
        group: {
            side: np.histogram(sign * stars["height_pc"][groups[group]], edges)[
                0
            ].tolist()
            for side, sign in (("south", -1), ("north", 1))
        }
        for group in ("low", "high")
    }


def plot_height_counts(path: Path, counts: dict[str, dict[str, list[int]]]) -> None:
    """Draw how each population of real stars thins out with height."""
    low, high = ABS_HEIGHT_PC
    centres = np.arange(low, high, COUNT_STEP_PC) + COUNT_STEP_PC / 2
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.6), layout="constrained")
    for ax, group, colour in zip(axes, counts, ("cold", "hot"), strict=True):
        ax.axvspan(*ODD_WINDOW_PC, color=GRIDLINE, alpha=0.6, linewidth=0)
        for side, sign in (("south", -1), ("north", 1)):
            n = np.array(counts[group][side])
            ax.errorbar(
                sign * centres,
                n,
                np.sqrt(n),
                fmt="o-",
                color=COLOURS[colour],
                markersize=5,
                linewidth=1.5,
            )
        ax.grid(axis="y", color=GRIDLINE, linewidth=0.6)
        ax.set_axisbelow(True)
        ax.set(
            xlim=(-high, high),
            ylim=(0, None),
            xlabel="Height (pc)",
            title=f"{group.capitalize()}-α stars",
        )
    axes[0].set_ylabel(f"Stars in each {COUNT_STEP_PC} pc step")
    axes[1].text(np.mean(ODD_WINDOW_PC), 15, "+400 pc window", ha="center", color=MUTED)
    fig.suptitle(
        "Real stars: numbers against height, over the same area at every height\n"
        "The scales differ. Bars are one standard error. "
        "Not corrected for missing stars.",
        x=0.01,
        ha="left",
        fontsize=11,
    )
    fig.savefig(path, dpi=200)
    plt.close(fig)


def plot_real_stars(stars_file: Path, output_dir: Path) -> None:
    """Draw the figures that need survey data, with their own metadata."""
    with load_input(stars_file) as archive:
        stars = {name: archive[name] for name in ("m_h", "alpha_m", "height_pc")}
    abundance, heights, record = (
        output_dir / f"first_pass_{name}"
        for name in ("abundance.png", "heights.png", "stars.json")
    )
    outside = plot_abundance(abundance, stars)
    counts = height_counts(stars)
    plot_height_counts(heights, counts)
    metadata = run_metadata(
        {
            "stars_file": stars_file.name,
            "dividing_line": asdict(LINE),
            "alpha_gap_dex": ALPHA_GAP_DEX,
            "star_counts": {
                group: int(np.count_nonzero(mask))
                for group, mask in abundance_groups(stars).items()
            },
            "abundance_range_dex": ABUNDANCE_RANGE,
            "abundance_bin_width_dex": ABUNDANCE_BIN_DEX,
            "stars_outside_abundance_axes": outside,
            "abs_height_pc": ABS_HEIGHT_PC,
            "height_step_pc": COUNT_STEP_PC,
            "height_counts_away_from_plane": counts,
        },
        seed=None,
    )
    record.write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    for path in (abundance, heights, record):
        print(f"Wrote {path}")


def plot_toy_populations(path: Path, potential: DiscHaloPotential) -> None:
    """Draw the two toy populations before any kick, with equal total numbers."""
    fig, (speeds, heights) = plt.subplots(1, 2, figsize=(11, 4.2), layout="constrained")
    v_kms = np.linspace(-80, 80, 801)
    z = np.linspace(-3000, 3000, 1201)
    for population, sigma in POPULATIONS.items():
        label = f"{population.capitalize()} population ({sigma:.0f} km/s)"
        # At fixed height the velocities are Gaussian with dispersion sigma.
        for ax, x, f in (
            (speeds, v_kms, np.exp(-((v_kms / sigma) ** 2) / 2)),
            (
                heights,
                z,
                isothermal(z, np.zeros_like(z), sigma, potential),
            ),
        ):
            share = 100 * f / f.sum() / (x[1] - x[0])
            ax.plot(x, share, color=COLOURS[population], linewidth=2, label=label)
    speeds.set(
        xlabel="Vertical velocity (km/s)",
        ylabel="Share of population, % per km/s",
        title="Hot stars move faster",
        ylim=(0, None),
    )
    heights.set(
        xlim=(-1500, 1500),
        xlabel="Height (pc)",
        ylabel="Share of population, % per pc",
        title="So they reach greater heights",
        ylim=(0, None),
    )
    speeds.legend(frameon=False, fontsize=9, loc="upper left")
    fig.suptitle(
        "Simulated toy model: two populations made separately, equal numbers, no kick",
        x=0.01,
        ha="left",
        fontsize=11,
    )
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
    images = []
    for column, time in enumerate(SNAPSHOT_TIMES_MYR):
        z0, v0 = origins[time // SNAPSHOT_STEP_MYR]
        f = isothermal(z0, v0 - kick(z0), COLD_SIGMA_KMS, potential)
        ax = fig.add_subplot(layout[0, column])
        # The square root makes the faint outer pattern visible.
        images.append(
            ax.pcolormesh(
                heights,
                velocities_kms,
                np.sqrt(f / f.max()),
                cmap=colour_map,
                vmin=0,
                vmax=1,
            )
        )
        ax.set(
            title=f"{time} Myr later" if time else "Just after the kick",
            xlabel="Height (pc)",
        )
        panels.append(ax)
    panels[0].set_ylabel("Vertical velocity (km/s)")
    bar = fig.colorbar(images[-1], ax=panels, ticks=[0, 0.5, 1])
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
        "the gravity estimate\nFixed potential, no self-gravity, Jeans estimator "
        "with the mean velocity subtracted, "
        f"{KICK_AMPLITUDE_KMS:.0f} km/s kick",
        x=0.01,
        ha="left",
        fontsize=11,
    )
    fig.savefig(path, dpi=200)
    plt.close(fig)


def plot_first_pass(path: Path) -> None:
    """Draw the first-pass estimates from real stars, and their difference."""
    fig, (pulls, difference) = plt.subplots(
        1, 2, figsize=(11, 4.8), sharey=True, layout="constrained"
    )
    ticks = np.arange(len(FIRST_PASS_DIFFERENCE))
    bars = {"fmt": "o", "markersize": 7, "linewidth": 2, "capsize": 0}
    for group, colour, shift in (("low", "cold", -0.1), ("high", "hot", 0.1)):
        values, errors = zip(*FIRST_PASS_PULL[group].values(), strict=True)
        pulls.errorbar(
            ticks + shift,
            values,
            errors,
            color=COLOURS[colour],
            label=f"{group.capitalize()}-α stars",
            **bars,
        )
    values, errors = zip(*FIRST_PASS_DIFFERENCE.values(), strict=True)
    difference.errorbar(ticks, values, errors, color=INK, **bars)
    heights = [f"{height:+d}".replace("-", "−") for height in FIRST_PASS_DIFFERENCE]
    for ax in (pulls, difference):
        ax.axhline(0, color=MUTED, linewidth=1, zorder=0)
        ax.grid(axis="y", color=GRIDLINE, linewidth=0.6)
        ax.set_axisbelow(True)
        ax.set_xticks(ticks, heights)
        ax.set(xlim=(-0.5, ticks[-1] + 0.5), xlabel="Height (pc)")
    pulls.legend(frameon=False, loc="upper right")
    pulls.set(
        ylabel="Pull towards the plane (km/s/Myr)",
        title="Estimate from each population",
    )
    difference.set(title="Low-α minus high-α")
    fig.suptitle(
        "Real stars, first pass: not a measurement of gravity, because missing stars "
        "are not modelled\nJeans estimator with the mean velocity subtracted. "
        "Bars are one standard error, for sampling noise only.",
        x=0.01,
        ha="left",
        fontsize=11,
    )
    fig.savefig(path, dpi=200)
    plt.close(fig)


def main() -> None:
    """Draw the figures and write their metadata."""
    parser = argparse.ArgumentParser(description="Draw figures of the method.")
    parser.add_argument("--data-dir", type=Path, default=Path("data"))
    parser.add_argument("--output-dir", type=Path, default=Path("results"))
    args = parser.parse_args()
    output_dir = args.output_dir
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
            "selection": {
                "tier": TIER,
                "g_rvs_limit": G_RVS_LIMIT,
                "parallax_error_limit_percent": PARALLAX_ERROR_LIMIT_PERCENT,
                "ruwe_limit": RUWE_LIMIT,
                "alpha_gap_dex": ALPHA_GAP_DEX,
                "minimum_stars": MINIMUM_STARS,
                "dividing_line": asdict(LINE),
                "tier2_star_counts": STAR_COUNTS,
                "line_minima": LINE_MINIMA,
            },
            "first_pass": {
                "pull": FIRST_PASS_PULL,
                "difference": FIRST_PASS_DIFFERENCE,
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
    (
        slice_figure,
        selection_figure,
        populations_figure,
        toy_figure,
        first_pass,
        record,
    ) = (
        output_dir / f"explain_{name}"
        for name in (
            "slice.png",
            "selection.png",
            "populations.png",
            "toy.png",
            "first_pass.png",
            "figures.json",
        )
    )
    with plt.rc_context(cast(Any, STYLE)):
        plot_slice(slice_figure)
        plot_selection(selection_figure)
        plot_toy_populations(populations_figure, potential)
        plot_toy(toy_figure, potential, grid)
        plot_first_pass(first_pass)
        stars_file = args.data_dir / f"first_pass_tier{TIER}.npz"
        if stars_file.exists():
            plot_real_stars(stars_file, output_dir)
        else:
            print(f"Skipped the figures of real stars: {stars_file} does not exist")
    record.write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    for path in (
        slice_figure,
        selection_figure,
        populations_figure,
        toy_figure,
        first_pass,
        record,
    ):
        print(f"Wrote {path}")


if __name__ == "__main__":
    main()
