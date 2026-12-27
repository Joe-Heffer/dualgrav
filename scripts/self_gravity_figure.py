"""Draw the error against time in the self-gravitating disc.

The disc receives a uniform, breathing or mixed kick. The figure shows the error
in the cold and hot populations, and the difference between them, 400 pc north of
the plane. It stops at 300 Myr, because later times are not accurate enough (see
docs/methods/convergence.md).

Usage: uv run python scripts/self_gravity_figure.py [--output-dir results]
"""

import argparse
import json
from dataclasses import asdict
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from self_gravity_table import (
    BREATHING_SCALE_HEIGHT,
    HEIGHT,
    KICK_AMPLITUDE_KMS,
    KICKS,
    N_PARTICLES,
    WINDOWS,
)

from dualgrav.estimators import acceleration_error
from dualgrav.populations import COLD_SIGMA_KMS, HOT_SIGMA_KMS
from dualgrav.provenance import run_metadata
from dualgrav.selfgravity import (
    SELF_GRAVITY_GRID,
    SelfGravitatingDisc,
    Table,
    simulate_self_gravitating,
)
from dualgrav.simulation import Grid

ESTIMATOR = "jeans_central"
INK, MUTED, BASELINE, GRIDLINE = "#191919", "#666666", "#c2c2c2", "#e7e7e7"
LINES = {
    "Cold error": {"color": "#257de0", "linewidth": 3.5},
    "Hot error": {"color": "#f47230", "linewidth": 1.5},
    "Cold minus hot": {"color": INK, "linewidth": 1.5, "linestyle": "--"},
}


def main() -> None:
    """Run the three kicks, draw the figure and write its metadata."""
    parser = argparse.ArgumentParser(description="Draw the self-gravity errors.")
    parser.add_argument("--output-dir", type=Path, default=Path("results"))
    output_dir = parser.parse_args().output_dir
    output_dir.mkdir(parents=True, exist_ok=True)

    disc, table = SelfGravitatingDisc(), Table()
    grid = Grid(**{**asdict(SELF_GRAVITY_GRID), "t_max": WINDOWS[-1][1]})
    kicks = [name for name in KICKS if name != "none"]
    fig, axes = plt.subplots(
        1, len(kicks), figsize=(11, 4.4), sharey=True, layout="constrained"
    )
    for ax, name in zip(axes, kicks, strict=True):
        run = simulate_self_gravitating(
            disc, KICKS[name], [HEIGHT], grid, table, N_PARTICLES
        )
        cold, hot = (
            acceleration_error(run.snapshots[sigma], run.true_acceleration, ESTIMATOR)
            for sigma in (COLD_SIGMA_KMS, HOT_SIGMA_KMS)
        )
        times = run.snapshots[HOT_SIGMA_KMS].times
        ax.axhline(0, color=BASELINE, linewidth=1)
        for (label, style), error in zip(
            LINES.items(), (cold, hot, cold - hot), strict=True
        ):
            ax.plot(times[1:], error[1:, 0], label=label, **style)
        ax.set_title(f"{name.capitalize()} kick", loc="left", fontsize=11, color=INK)
        ax.set_xlim(0, grid.t_max)
        ax.grid(axis="y", color=GRIDLINE, linewidth=0.6)
        ax.set_axisbelow(True)
        ax.spines[["top", "right"]].set_visible(False)
        ax.spines[["left", "bottom"]].set_color(BASELINE)
        ax.tick_params(colors=MUTED, labelsize=9)
        ax.set_xlabel("Time after kick (Myr)", color=MUTED)
    axes[0].set_ylabel("Acceleration error (km/s/Myr)", color=MUTED)
    fig.legend(
        *axes[0].get_legend_handles_labels(),
        loc="outside lower left",
        ncols=len(LINES),
        frameon=False,
    )
    fig.suptitle(
        f"Simulated, with self-gravity: Jeans estimator with the mean velocity "
        f"subtracted, {HEIGHT:.0f} pc north of the plane",
        x=0.01,
        ha="left",
        fontsize=11,
        color=INK,
    )
    figure = output_dir / "self_gravity_errors.png"
    fig.savefig(figure, dpi=200)
    plt.close(fig)

    metadata = run_metadata(
        {
            "disc": asdict(disc),
            "grid": asdict(grid),
            "table": asdict(table),
            "particles_per_population": N_PARTICLES,
            "height_pc": HEIGHT,
            "kicks": kicks,
            "kick_amplitude_kms": KICK_AMPLITUDE_KMS,
            "breathing_scale_height_pc": BREATHING_SCALE_HEIGHT,
            "estimator": ESTIMATOR,
        },
        seed=None,
    )
    record = figure.with_suffix(".json")
    record.write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    for path in (figure, record):
        print(f"Wrote {path}")


if __name__ == "__main__":
    main()
