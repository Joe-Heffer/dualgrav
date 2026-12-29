"""Audit star counts and mean velocity in the first-pass sample. Exploratory.

It asks where stars are lost, whether a wrong mid-plane explains the difference
between north and south, and what the losses do to the first-pass estimates. It
changes no cut and no first-pass result. See docs/results/count-audit.md.

First run fetch_development_slice.py three times (alone, with --velocities and with
--parent), and select_first_pass_sample.py.

Usage: uv run python scripts/audit_counts.py [--data-dir data]
           [--output-dir results]
"""

import argparse
import csv
import json
from itertools import pairwise, product
from pathlib import Path
from typing import Any

import matplotlib.pyplot as plt
import numpy as np
from first_pass_jeans import load_tier
from numpy.typing import NDArray
from select_first_pass_sample import (
    LINE,
    WINDOW_CENTRES_PC,
    WINDOW_HALF_WIDTH_PC,
    match,
)

from dualgrav import sample
from dualgrav.counts import fit_offset, fit_symmetric, weighted_pull
from dualgrav.kinematics import (
    CORRELATIONS,
    vertical_velocity,
    vertical_velocity_variance,
)
from dualgrav.provenance import load_input, run_metadata
from dualgrav.units import KMS_TO_PC_PER_MYR

LAYER_PC = 100.0
"""Height step for shares and corrections."""
FIT_STEP_PC = 50.0
VELOCITY_STEP_PC = 200.0
OFFSETS_PC = np.arange(-300.0, 301.0, 2.0)
DEGREES = (1, 2, 3)
LONGITUDE_RANGES = ((60, 120), (60, 80), (80, 100), (100, 120))
MAP_LONGITUDE_STEP = 10
MAP_LATITUDES = (5, 10, 15, 20, 30, 40, 90)
DUST_LONGITUDE_STEP = 5
DUST_LATITUDE_STEP = 2
DUST_LIMITS = (0.0, 0.02, 0.04, 0.08, 0.15, np.inf)
"""Limits in A_Ks for classes of dust, in magnitudes."""
CLEAN_DUST = (0.04, 0.08)
"""Two limits in A_Ks below which a cell counts as clean."""
DUST_LONGITUDE_GROUP = 20
DUST_MIN_STARS = 10
DUST_HEIGHTS_PC = (200, 300, 400, 500, 600)
POPULATIONS = ("low_alpha", "high_alpha")

Table = dict[str, NDArray]


def layer_edges(step: float) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    """Lower and upper edges of height bins on both sides, from south to north."""
    low, high = sample.HEIGHT_RANGE_PC
    edges = np.arange(low, high + step / 2, step)
    return (
        np.concatenate([-edges[:0:-1], edges[:-1]]),
        np.concatenate([-edges[-2::-1], edges[1:]]),
    )


def layer_counts(z: NDArray[np.float64], step: float) -> NDArray[np.float64]:
    """Count stars in each height bin."""
    low, high = layer_edges(step)
    return np.array(
        [np.count_nonzero((z >= a) & (z < b)) for a, b in zip(low, high, strict=True)],
        dtype=float,
    )


def layer_index(z: NDArray[np.float64]) -> NDArray[np.int64]:
    """Number of the layer that holds each star. Stars must be in the sample range."""
    low, _ = layer_edges(LAYER_PC)
    return np.searchsorted(low, z, side="right") - 1


def share(part: NDArray, whole: NDArray) -> NDArray[np.float64]:
    """Divide, giving NaN where there are no stars."""
    return np.divide(part, whole, out=np.full(len(part), np.nan), where=whole > 0)


def load_sample(data_dir: Path, tier: str) -> Table:
    """Selected stars with chemistry, velocity and the catalogue's dust estimate."""
    stars: Table = dict(load_tier(data_dir, tier))
    selected = load_input(data_dir / f"first_pass_{tier}.npz")
    rows, others = match(stars_as_array(stars), selected)
    if rows.size != stars["b"].size:
        raise ValueError("Some selected stars are missing")
    names = ("l_deg", "height_pc", "m_h", "alpha_m", "alpha_m_error")
    stars |= {name: selected[name][others] for name in names}
    catalogue = load_input(data_dir / f"slice_{tier}.npy")
    _, others = match(stars_as_array(stars), catalogue)
    stars["a_ks"] = catalogue["A_Ks"][others].astype(float)
    stars["v"] = vertical_velocity(
        stars["ra"],
        stars["dec"],
        stars["parallax"],
        stars["pmra"],
        stars["pmdec"],
        stars["radial_velocity"],
    )
    stars["v_variance"] = vertical_velocity_variance(
        stars["ra"],
        stars["dec"],
        stars["parallax"],
        stars["pmra"],
        stars["pmdec"],
        *(
            stars[f"{name}_error"]
            for name in ("parallax", "pmra", "pmdec", "radial_velocity")
        ),
        *(stars[name] for name in CORRELATIONS),
    )
    stars["gap"] = ~stars["low_alpha"] & ~stars["high_alpha"]
    return stars


def stars_as_array(stars: Table) -> Table:
    """Return the identifiers, in the order that ``match`` keeps."""
    if (np.diff(stars["source_id"]) <= 0).any():
        raise ValueError("Stars must be sorted by identifier")
    return {"source_id": stars["source_id"]}


def load_parent(data_dir: Path) -> Table:
    """Giants near the red clump in the sample volume, with the steps each passes."""
    parent = np.sort(load_input(data_dir / "slice_parent.npy"), order="source_id")
    chemistry = load_input(data_dir / "slice_parent_aspgap.npy")
    corrected = parent["parallax"] - sample.parallax_zero_point(
        parent["phot_g_mean_mag"],
        parent["nu_eff_used_in_astrometry"],
        parent["pseudocolour"],
        parent["ecl_lat"],
        parent["astrometric_params_solved"],
    )
    distance, height = sample.galactic_position(corrected, parent["l"], parent["b"])
    cuts = sample.cut_masks(
        parent["l"],
        distance,
        height,
        parent["grvs_mag"],
        corrected,
        parent["parallax_error"],
        parent["ruwe"],
    )
    abundances = np.full((2, parent.size), np.nan)
    rows, others = match(parent, chemistry)
    abundances[:, rows] = chemistry["moh_xp"][others], chemistry["aom_xp"][others]
    high, low = LINE.split(*abundances)
    inside = cuts["longitude"] & cuts["distance"] & cuts["height"]
    table = {
        "source_id": parent["source_id"],
        "distance_pc": 1000 / corrected,
        "l_deg": parent["l"],
        "b_deg": parent["b"],
        "height_pc": height,
        "parallax_error": cuts["parallax_error"],
        "ruwe": cuts["ruwe"],
        "brightness": cuts["brightness"],
        "radial_velocity": np.isfinite(parent["radial_velocity_error"]),
        "xp_spectrum": parent["has_xp_continuous"] == 1,
        "aspgap": np.isfinite(abundances).all(axis=0),
        "high_alpha": high,
        "low_alpha": low,
    }
    for tier in ("tier2", "tier1"):
        catalogue = load_input(data_dir / f"slice_{tier}.npy")["source_id"]
        table[tier] = np.isin(parent["source_id"], catalogue)
    return {name: values[inside] for name, values in table.items()}


STEPS = ("parallax_error", "ruwe", "brightness", "radial_velocity", "xp_spectrum")


def step_rows(parent: Table) -> list[dict[str, object]]:
    """Share of the parent stars that is kept at each step, by height."""
    low_edges, high_edges = layer_edges(LAYER_PC)
    z = parent["height_pc"]
    rows = []
    for low, high in LONGITUDE_RANGES:
        keep = (parent["l_deg"] >= low) & (parent["l_deg"] < high)
        counts = {"parent": layer_counts(z[keep], LAYER_PC)}
        for step in STEPS:
            keep = keep & parent[step]
            counts[step] = layer_counts(z[keep], LAYER_PC)
        for name in ("aspgap", "tier2", "tier1"):
            counts[name] = layer_counts(z[keep & parent[name]], LAYER_PC)
        for population in POPULATIONS:
            member = keep & parent[population]
            counts[population] = layer_counts(z[member], LAYER_PC)
            counts[f"{population}_in_tier2"] = layer_counts(
                z[member & parent["tier2"]], LAYER_PC
            )
        for i, (a, b) in enumerate(zip(low_edges, high_edges, strict=True)):
            rows.append(
                {"longitude": f"{low}-{high}", "height_low_pc": a, "height_high_pc": b}
                | {name: int(values[i]) for name, values in counts.items()}
            )
    return rows


def completeness(parent: Table, stars: Table) -> NDArray[np.float64]:
    """Share of parent stars that pass the steps before chemistry, at each star.

    The cells are 10° of longitude by one height layer. The share is not allowed to
    depend on chemistry, which is unknown for the stars that are lost.
    """
    kept = np.logical_and.reduce([parent[name] for name in STEPS])

    def cell(table: Table) -> NDArray[np.int64]:
        column = ((table["l_deg"] - 60) // MAP_LONGITUDE_STEP).astype(int)
        return column * 100 + layer_index(table["height_pc"])

    cells = cell(parent)
    whole = np.bincount(cells, minlength=1000)
    part = np.bincount(cells[kept], minlength=1000)
    return share(part, whole)[cell(stars)]


def dust_of_cells(stars: Table) -> NDArray[np.float64]:
    """Median A_Ks of the low-α stars in each star's cell of sky and height.

    A star's own A_Ks may depend on its chemistry, so it cannot be used to compare
    the populations. Cells with few low-α stars give NaN.
    """
    cells = np.stack(
        [
            stars["l_deg"] // DUST_LONGITUDE_STEP,
            stars["b"] // DUST_LATITUDE_STEP,
            layer_index(stars["height_pc"]),
        ]
    ).astype(int)
    _, index = np.unique(cells, axis=1, return_inverse=True)
    index = index.ravel()
    result = np.full(index.max() + 1, np.nan)
    low = stars["low_alpha"]
    order = np.argsort(index[low], kind="stable")
    groups, starts = np.unique(index[low][order], return_index=True)
    for group, values in zip(
        groups, np.split(stars["a_ks"][low][order], starts[1:]), strict=True
    ):
        if values.size >= DUST_MIN_STARS:
            result[group] = np.median(values)
    return result[index]


def dust_rows(stars: Table, dust: NDArray[np.float64]) -> list[dict[str, object]]:
    """High-α share by dust, at the same height."""
    z = stars["height_pc"]
    rows: list[dict[str, object]] = []
    for side, k, j in product(
        (-1, 1), range(len(DUST_HEIGHTS_PC) - 1), range(len(DUST_LIMITS) - 1)
    ):
        a, b = DUST_HEIGHTS_PC[k : k + 2]
        chosen = (z * side >= a) & (z * side < b)
        chosen &= (dust >= DUST_LIMITS[j]) & (dust < DUST_LIMITS[j + 1])
        n = int(chosen.sum())
        if n == 0:
            continue
        fraction = stars["high_alpha"][chosen].mean()
        low = chosen & stars["low_alpha"]
        alpha_error = np.median(stars["alpha_m_error"][chosen])
        rows.append(
            {
                "side": "north" if side > 0 else "south",
                "height_low_pc": a,
                "height_high_pc": b,
                "dust_low": DUST_LIMITS[j],
                "dust_high": DUST_LIMITS[j + 1],
                "stars": n,
                "high_alpha": int(stars["high_alpha"][chosen].sum()),
                "high_alpha_share": f"{fraction:.4f}",
                "share_error": f"{np.sqrt(fraction * (1 - fraction) / n):.4f}",
                "low_alpha_median_alpha_m": f"{np.median(stars['alpha_m'][low]):.4f}",
                "low_alpha_median_m_h": f"{np.median(stars['m_h'][low]):.4f}",
                "median_alpha_m_error": f"{alpha_error:.4f}",
            }
        )
    return rows


def dust_weights(
    stars: Table,
    dust: NDArray[np.float64],
    clean_limit: float,
    match_longitude: bool,
) -> NDArray[np.float64]:
    """Weights that give dusty cells the high-α share of clean cells.

    The share is compared with clean cells at the same distance from the plane, on
    both sides together. This assumes that the true share is the same on both sides.
    It is a test of size and not a correction.

    Args:
        stars: The selected stars.
        dust: Dust in the cell of each star, from ``dust_of_cells``.
        clean_limit: Cells with less dust than this are clean.
        match_longitude: Whether to compare only within 20° of longitude, because
            the true share may change with distance from the Galactic centre.
            Otherwise the share is taken to depend on height alone. Layers without
            clean cells keep a weight of one.
    """
    layer = (np.abs(stars["height_pc"]) // LAYER_PC).astype(int)
    index = layer_index(stars["height_pc"])
    high, clean = stars["high_alpha"], dust < clean_limit
    group = np.zeros(high.size, int)
    if match_longitude:
        group = (stars["l_deg"] // DUST_LONGITUDE_GROUP).astype(int)
    weights = np.ones(high.size)
    for k, g in product(np.unique(index), np.unique(group)):
        here = (index == k) & (group == g)
        dusty = here & (dust >= clean_limit)
        same = clean & (group == g) & (layer == layer[index == k][0])
        if not dusty.any() or not same.any():
            continue
        seen = np.count_nonzero(high & dusty)
        wanted = high[same].mean() * np.count_nonzero(dusty)
        # Spread over all high-α stars in the layer. The layer's total is what counts.
        total = np.count_nonzero(high & here)
        if total == 0:
            continue
        weights[here & high] = (total - seen + wanted) / total
    return weights


def map_rows(stars: Table, parent: Table) -> list[dict[str, object]]:
    """Counts, dust, abundance errors and losses by longitude, latitude and height."""
    kept = np.logical_and.reduce([parent[name] for name in STEPS])
    heights = np.arange(200, 1201, 200)
    rows = []
    for l_low, side, i, j in product(
        range(60, 120, MAP_LONGITUDE_STEP),
        (-1, 1),
        range(len(MAP_LATITUDES) - 1),
        range(len(heights) - 1),
    ):

        def inside(
            table: Table,
            b_name: str,
            box: tuple[int, int, int, int] = (l_low, side, i, j),
        ) -> NDArray[np.bool_]:
            l_low, side, i, j = box
            b, z = table[b_name] * side, table["height_pc"] * side
            return (
                (table["l_deg"] >= l_low)
                & (table["l_deg"] < l_low + MAP_LONGITUDE_STEP)
                & (b >= MAP_LATITUDES[i])
                & (b < MAP_LATITUDES[i + 1])
                & (z >= heights[j])
                & (z < heights[j + 1])
            )

        here = inside(stars, "b")
        whole = inside(parent, "b_deg")
        if not here.any():
            continue
        alpha_error = np.median(stars["alpha_m_error"][here])
        rows.append(
            {
                "longitude_low": l_low,
                "side": "north" if side > 0 else "south",
                "abs_latitude_low": MAP_LATITUDES[i],
                "abs_latitude_high": MAP_LATITUDES[i + 1],
                "abs_height_low_pc": heights[j],
                "abs_height_high_pc": heights[j + 1],
            }
            | {
                name: int((here & stars[name]).sum())
                for name in ("low_alpha", "high_alpha", "gap")
            }
            | {
                "median_a_ks": f"{np.median(stars['a_ks'][here]):.4f}",
                "median_alpha_m_error": f"{alpha_error:.4f}",
                "parent": int(whole.sum()),
                "parent_kept": int((whole & kept).sum()),
                "parent_without_xp": int((whole & ~parent["xp_spectrum"]).sum()),
            }
        )
    return rows


def north_south_rows(
    stars: Table, parent: Table, quality: NDArray[np.float64], tier: str
) -> list[dict[str, object]]:
    """Stars north of the plane for each one south, by height and overall."""
    z, z_parent = stars["height_pc"], parent["height_pc"]
    low, high = sample.HEIGHT_RANGE_PC
    ranges = [(low, high), *((a, a + LAYER_PC) for a in np.arange(low, high, LAYER_PC))]
    groups = {
        "parent": (z_parent, np.ones(z_parent.size)),
        "low_alpha": (z[stars["low_alpha"]], quality[stars["low_alpha"]]),
        "high_alpha": (z[stars["high_alpha"]], quality[stars["high_alpha"]]),
    }
    rows = []
    for (a, b), (name, (heights, weight)) in product(ranges, groups.items()):
        north = (heights >= a) & (heights < b)
        south = (-heights >= a) & (-heights < b)
        ratio = north.sum() / south.sum()
        error = ratio * np.sqrt(1 / north.sum() + 1 / south.sum())
        corrected = weight[north].sum() / weight[south].sum()
        rows.append(
            {
                "tier": tier,
                "group": name,
                "abs_height_low_pc": a,
                "abs_height_high_pc": b,
                "north": int(north.sum()),
                "south": int(south.sum()),
                "ratio": f"{ratio:.3f}",
                "ratio_error": f"{error:.3f}",
                "ratio_after_losses": f"{corrected:.3f}",
            }
        )
    return rows


def offset_rows(stars: Table, parent: Table, tier: str) -> list[dict[str, object]]:
    """Test a wrong mid-plane against the counts, alone and shared."""
    low, high = layer_edges(FIT_STEP_PC)
    counts = {
        name: layer_counts(stars["height_pc"][stars[name]], FIT_STEP_PC)
        for name in POPULATIONS
    }
    counts["parent"] = layer_counts(parent["height_pc"], FIT_STEP_PC)
    groups = {name: [name] for name in counts} | {"both_populations": [*POPULATIONS]}
    rows = []
    for degree, (group, names) in product(DEGREES, groups.items()):
        data = [counts[name] for name in names]
        same = [fit_symmetric(low, high, c, 0.0, degree) for c in data]
        sides = [fit_symmetric(low, high, c, 0.0, degree, True) for c in data]
        best, least, most, fits = fit_offset(low, high, data, OFFSETS_PC, degree)
        rows.append(
            {
                "tier": tier,
                "group": group,
                "degree": degree,
                "bins": low.size * len(data),
                "deviance_no_offset": f"{sum(f.deviance for f in same):.1f}",
                "deviance_free_sides": f"{sum(f.deviance for f in sides):.1f}",
                "north_south_factor": " ".join(
                    f"{np.exp(f.coefficients[-1]):.3f}" for f in sides
                ),
                "deviance_offset": f"{sum(f.deviance for f in fits):.1f}",
                "offset_pc": best,
                "offset_low_pc": least,
                "offset_high_pc": most,
            }
        )
    return rows


def velocity_rows(stars: Table, tier: str) -> list[dict[str, object]]:
    """Mean vertical velocity of each population in steps of height."""
    rows = []
    z = stars["height_pc"]
    for (low, high), name in product(LONGITUDE_RANGES, POPULATIONS):
        for a, b in zip(*layer_edges(VELOCITY_STEP_PC), strict=True):
            chosen = stars[name] & (z >= a) & (z < b)
            chosen &= (stars["l_deg"] >= low) & (stars["l_deg"] < high)
            speeds = stars["v"][chosen]
            rows.append(
                {
                    "tier": tier,
                    "population": name,
                    "longitude": f"{low}-{high}",
                    "height_low_pc": a,
                    "height_high_pc": b,
                    "stars": speeds.size,
                    "mean_v_kms": f"{speeds.mean():.2f}",
                    "mean_error_kms": f"{speeds.std(ddof=1) / speeds.size**0.5:.2f}",
                    "sigma_kms": f"{speeds.std(ddof=1):.2f}",
                }
            )
    return rows


def window_squares(
    stars: Table, chosen: NDArray[np.bool_], height: float
) -> NDArray[np.float64]:
    """Squared velocities about a straight line in height, less the error variance.

    The result is in (pc/Myr)², for the chosen stars of one window.
    """
    offset = (stars["height_pc"][chosen] - height) / WINDOW_HALF_WIDTH_PC
    v = stars["v"][chosen]
    residual = v - np.polyval(np.polyfit(offset, v, 1), offset)
    return (residual**2 - stars["v_variance"][chosen]) * KMS_TO_PC_PER_MYR**2


def window_rows(
    stars: Table, weights: dict[str, NDArray[np.float64]], tier: str
) -> list[dict[str, object]]:
    """Repeat the first-pass estimate with each set of weights."""
    rows = []
    z = stars["height_pc"]
    for (low, high), name, height in product(
        LONGITUDE_RANGES, POPULATIONS, WINDOW_CENTRES_PC
    ):
        chosen = stars[name] & (np.abs(z - height) < WINDOW_HALF_WIDTH_PC)
        chosen &= (stars["l_deg"] >= low) & (stars["l_deg"] < high)
        squares = window_squares(stars, chosen, height)
        for label, weight in weights.items():
            row: dict[str, object] = {
                "tier": tier,
                "population": name,
                "longitude": f"{low}-{high}",
                "height_pc": height,
                "weights": label,
                "stars": int(chosen.sum()),
            }
            for part, values in (
                ("estimate", squares),
                ("density_part", np.full(squares.size, squares.mean())),
            ):
                value, error = weighted_pull(
                    z[chosen], values, height, WINDOW_HALF_WIDTH_PC, weight[chosen]
                )
                row[part] = f"{value / KMS_TO_PC_PER_MYR:.4f}"
                row[f"{part}_error"] = f"{error / KMS_TO_PC_PER_MYR:.4f}"
            rows.append(row)
    return rows


def plot(path: Path, steps: list[dict[str, Any]], dusty: list[dict[str, Any]]) -> None:
    """Draw the two losses: spectra in the south, and high-α stars behind dust."""
    fig, (left, right) = plt.subplots(1, 2, figsize=(11, 4.4), layout="constrained")
    rows = [row for row in steps if row["longitude"] == "60-120"]
    middle = np.array([(r["height_low_pc"] + r["height_high_pc"]) / 2 for r in rows])
    before = np.array([row["radial_velocity"] for row in rows])
    after = np.array([row["xp_spectrum"] for row in rows])
    for side in (middle < 0, middle > 0):
        left.plot(middle[side], 100 * after[side] / before[side], "o-", color="#2a78d6")
    left.set(
        xlabel="Height (pc)",
        ylabel="Stars with an XP spectrum (%)",
        ylim=(0, 105),
        title="Spectra are missing far south of the plane",
    )
    colours = {"north": "#c4501b", "south": "#2a78d6"}
    labels = [f"{a:g}–{b:g}" for a, b in pairwise(DUST_LIMITS[:-1])]
    labels.append(f"over {DUST_LIMITS[-2]:g}")
    for shift, (side_name, colour) in zip((-0.06, 0.06), colours.items(), strict=True):
        points = []
        for j, limit in enumerate(DUST_LIMITS[:-1]):
            chosen = [
                r
                for r in dusty
                if r["side"] == side_name
                and r["dust_low"] == limit
                and r["height_low_pc"] == DUST_HEIGHTS_PC[0]
            ]
            if chosen and chosen[0]["stars"] >= 100:
                row = chosen[0]
                points.append(
                    (j, float(row["high_alpha_share"]), float(row["share_error"]))
                )
        x, y, error = np.array(points).T
        right.errorbar(
            x + shift, 100 * y, 100 * error, fmt="o-", color=colour, label=side_name
        )
    right.set_xticks(range(len(labels)), labels)
    right.set(
        xlabel="Dust in the cell, median A_Ks of low-α stars (mag)",
        ylabel="High-α share of stars (%)",
        ylim=(0, None),
        title="Fewer high-α stars are found behind dust, at 200–300 pc",
    )
    right.legend(frameon=False)
    for axis in (left, right):
        axis.grid(axis="y", color="#e4e4e4", linewidth=0.6)
        axis.set_axisbelow(True)
        axis.spines[["top", "right"]].set_visible(False)
    fig.suptitle(
        "Real stars, exploratory. Bars are one standard error.",
        x=0.01,
        ha="left",
        fontsize=11,
    )
    fig.savefig(path, dpi=200)
    plt.close(fig)


def main() -> None:
    """Write every table, the figure and one record of the run."""
    parser = argparse.ArgumentParser(description="Audit the first-pass counts.")
    parser.add_argument("--data-dir", type=Path, default=Path("data"))
    parser.add_argument("--output-dir", type=Path, default=Path("results"))
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    parent = load_parent(args.data_dir)
    tables: dict[str, list[dict[str, object]]] = {"steps": step_rows(parent)}
    for name in ("north_south", "offset", "velocity", "windows"):
        tables[name] = []
    for tier in ("tier2", "tier1"):
        stars = load_sample(args.data_dir, tier)
        dust = dust_of_cells(stars)
        one = np.ones(dust.size)
        quality = 1 / completeness(parent, stars)
        weights = {"none": one, "losses": quality}
        for limit, matched in product(CLEAN_DUST, (False, True)):
            label = f"dust_{limit}{'_same_longitude' if matched else ''}"
            weights[label] = dust_weights(stars, dust, limit, matched)
            weights[f"losses_and_{label}"] = quality * weights[label]
        tables["north_south"] += north_south_rows(stars, parent, quality, tier)
        tables["offset"] += offset_rows(stars, parent, tier)
        tables["velocity"] += velocity_rows(stars, tier)
        tables["windows"] += window_rows(stars, weights, tier)
        if tier == "tier2":
            tables["map"] = map_rows(stars, parent)
            tables["dust"] = dust_rows(stars, dust)
    for name, rows in tables.items():
        path = args.output_dir / f"count_audit_{name}.csv"
        with path.open("w", newline="", encoding="utf-8") as file:
            writer = csv.DictWriter(file, list(rows[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
        print(f"Wrote {path}")
    plot(args.output_dir / "count_audit.png", tables["steps"], tables["dust"])
    metadata = run_metadata(
        {
            "layer_pc": LAYER_PC,
            "fit_step_pc": FIT_STEP_PC,
            "offset_range_pc": [OFFSETS_PC[0], OFFSETS_PC[-1]],
            "steps": STEPS,
            "dust_cell": {
                "longitude_deg": DUST_LONGITUDE_STEP,
                "latitude_deg": DUST_LATITUDE_STEP,
                "height_pc": LAYER_PC,
                "minimum_low_alpha_stars": DUST_MIN_STARS,
            },
            "clean_dust_below_a_ks": CLEAN_DUST,
            "dust_longitude_group_deg": DUST_LONGITUDE_GROUP,
            "loss_cell_longitude_deg": MAP_LONGITUDE_STEP,
            "acceleration_unit": "km/s/Myr",
        },
        seed=None,
    )
    record = args.output_dir / "count_audit.json"
    record.write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {record}")


if __name__ == "__main__":
    main()
