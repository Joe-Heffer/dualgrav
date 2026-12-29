"""Model the stars lost to missing XP spectra and to dust, in the development slice.

It fits the share of stars kept, checks the fits on stars that were left out, and
measures how wrong the corrected population difference may still be. It changes no
first-pass result. The model and the pass marks were fixed before the dust map was
used. See docs/methods/selection-model.md.

First run fetch_development_slice.py four times (alone, with --velocities, with
--parent and with --dust), and select_first_pass_sample.py.

Usage: uv run python scripts/selection_model.py [--draws 200] [--seed 1]
           [--data-dir data] [--output-dir results]
"""

import argparse
import csv
import json
import os
from collections.abc import Callable
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from audit_counts import (
    DUST_LATITUDE_STEP,
    DUST_LIMITS,
    DUST_LONGITUDE_STEP,
    STEPS,
    dust_of_cells,
    layer_index,
    load_parent,
    load_sample,
    window_squares,
)
from fetch_development_slice import DUST_NSIDE, dust_cells
from null_test_2 import true_pulls
from numpy.typing import NDArray
from select_first_pass_sample import WINDOW_CENTRES_PC, WINDOW_HALF_WIDTH_PC, match

from dualgrav.counts import weighted_pull
from dualgrav.dustmap import dust_in_front, healpix_nested, shell_edges
from dualgrav.kinematics import SUN_RADIUS_PC
from dualgrav.provenance import load_input, run_metadata
from dualgrav.selection import (
    cluster_ratio,
    fit_logistic,
    logistic,
    smoothed_share,
)
from dualgrav.units import KMS_TO_PC_PER_MYR

Array = NDArray[np.float64]
Table = dict[str, NDArray]

POPULATIONS = ("low_alpha", "high_alpha")
TIER = "tier2"
MAP_NSIDE = 16
PATCH_NSIDE = 8
PRIOR_STARS = 10.0
LAYER_PC = 100.0
CLASS_LIMITS = (0.07, 0.14, 0.28, 0.55)
"""Limits of the classes of dust, in the map's unit E."""
CATALOGUE_LIMITS = DUST_LIMITS[1:-1]
"""Limits of the classes of the catalogue's own dust, in A_Ks."""
VERSIONS = ("main", "catalogue_dust", "own_sides", "smooth_dust")
FOLDS = 5
MAX_DUST = 0.28
"""Dust limit in the map's unit E, tried after the first results had been seen."""
MARK_ERRORS = 3.0
"""Standard errors from 1 within which every ratio must lie, in marks 1 and 3."""
MARK_GAIN_ERRORS = 2.0
"""Standard errors by which dust must improve the prediction, in mark 2."""


@dataclass(frozen=True)
class DustFit:
    """A fitted chance that a star is kept as one population.

    Attributes:
        version: Which form of the dust terms was used.
        coefficients: One for each term of ``design``.
    """

    version: str
    coefficients: Array


def dust_classes(stars: Table, version: str) -> tuple[NDArray[np.int64], int]:
    """Class of dust in front of each star, and the number of classes."""
    if version != "catalogue_dust":
        found = np.searchsorted(CLASS_LIMITS, stars["dust"], side="right")
        return found, len(CLASS_LIMITS) + 1
    known = np.isfinite(stars["cell_a_ks"])
    found = np.searchsorted(CATALOGUE_LIMITS, stars["cell_a_ks"], side="right")
    # Stars in cells without a value have a class of their own, the last one.
    return np.where(known, found, len(CATALOGUE_LIMITS) + 1), len(CATALOGUE_LIMITS) + 2


def dust_terms(stars: Table, version: str) -> Array:
    """Terms that are zero for a star with no dust in front of it."""
    if version == "smooth_dust":
        return np.column_stack([stars["dust"], stars["dust"] ** 2])
    found, number = dust_classes(stars, version)
    return np.eye(number)[found][:, 1:]


def place_terms(stars: Table, version: str) -> Array:
    """Terms that depend only on where a star is."""
    layer = (np.abs(stars["height_pc"]) // LAYER_PC).astype(int) - 2
    radius = (stars["radius_pc"] - SUN_RADIUS_PC) / 1000
    terms = [np.eye(10)[layer], radius[:, None], radius[:, None] ** 2]
    if version == "own_sides":
        terms.append((stars["height_pc"] > 0).astype(float)[:, None])
    return np.column_stack(terms)


def fit_dust(
    stars: Table, population: str, version: str, weights: Array | None = None
) -> DustFit:
    """Fit the chance that a star is kept and labelled as one population."""
    terms = [place_terms(stars, version)]
    if version != "no_dust":
        terms.append(dust_terms(stars, version))
    return DustFit(
        version, fit_logistic(np.column_stack(terms), stars[population], weights)
    )


def chance(fit: DustFit, stars: Table, with_dust: bool = True) -> Array:
    """Chance that each star is kept, with its own dust or with none."""
    place = place_terms(stars, fit.version)
    eta = place @ fit.coefficients[: place.shape[1]]
    if with_dust and fit.version != "no_dust":
        eta += dust_terms(stars, fit.version) @ fit.coefficients[place.shape[1] :]
    return logistic(eta)


def share_behind_dust(fit: DustFit, stars: Table) -> Array:
    """Share of stars that dust lets through, compared with the least dusty class."""
    share = chance(fit, stars) / chance(fit, stars, with_dust=False)
    if fit.version == "catalogue_dust":
        share[~np.isfinite(stars["cell_a_ks"])] = 1.0
    return share


def fit_map(parent: Table, weights: Array | None = None) -> Array:
    """Share of stars kept before chemistry, in each cell of the sky map."""
    n_cells = 12 * MAP_NSIDE**2
    return smoothed_share(
        parent["kept"],
        parent["map_cell"],
        np.arange(n_cells) // (MAP_NSIDE // PATCH_NSIDE) ** 2,
        n_cells,
        PRIOR_STARS,
        weights,
    )


def catalogue_dust_of(parent: Table, stars: Table) -> Array:
    """Give parent stars the audit's dust, from the cells of the selected stars."""

    def cell(table: Table, b_name: str) -> NDArray[np.int64]:
        longitude = (table["l_deg"] // DUST_LONGITUDE_STEP).astype(int)
        latitude = (table[b_name] // DUST_LATITUDE_STEP).astype(int) + 50
        return (longitude * 100 + latitude) * 100 + layer_index(table["height_pc"])

    values = dust_of_cells(stars)
    cells, first = np.unique(cell(stars, "b"), return_index=True)
    wanted = cell(parent, "b_deg")
    row = np.minimum(np.searchsorted(cells, wanted), cells.size - 1)
    return np.where(cells[row] == wanted, values[first][row], np.nan)


def dust_of(data_dir: Path, name: str, table: Table) -> tuple[Array, float]:
    """Dust in front of each star from one map, and the distance the map reaches.

    Stars beyond the map get the dust out to its edge.
    """
    centres = load_input(data_dir / f"slice_dust_{name}_distances.npy")
    density = load_input(data_dir / f"slice_dust_{name}.npy")
    cells = dust_cells()
    wanted = healpix_nested(table["l_deg"], table["b_deg"], DUST_NSIDE)
    column = np.minimum(np.searchsorted(cells, wanted), cells.size - 1)
    if density.shape != (centres.size, cells.size) or (cells[column] != wanted).any():
        raise ValueError("The dust map does not cover every star")
    edge = float(shell_edges(centres)[-1])
    distance = np.minimum(table["distance_pc"], edge)
    return dust_in_front(density, centres, column, distance), edge


def add_places(data_dir: Path, table: Table) -> float:
    """Add the sky cells, radius and dust of each star. Return the map's reach in pc.

    The table needs ``l_deg``, ``b_deg`` and ``distance_pc``.
    """
    table["map_cell"] = healpix_nested(table["l_deg"], table["b_deg"], MAP_NSIDE)
    table["patch"] = table["map_cell"] // (MAP_NSIDE // PATCH_NSIDE) ** 2
    longitude = np.radians(table["l_deg"])
    planar = table["distance_pc"] * np.cos(np.radians(table["b_deg"]))
    table["radius_pc"] = np.hypot(
        SUN_RADIUS_PC - planar * np.cos(longitude), planar * np.sin(longitude)
    )
    table["dust"], edge = dust_of(data_dir, "2kpc", table)
    return edge


def load_tables(data_dir: Path) -> tuple[Table, Table, dict[str, object]]:
    """Return the parent stars, the first-pass stars, and facts about both.

    Some first-pass stars lie outside the parent sample's limits in colour and
    brightness. They are not used to fit the model, but they are still corrected.
    """
    parent = load_parent(data_dir)
    parent["kept"] = np.logical_and.reduce([parent[name] for name in STEPS])
    edge = add_places(data_dir, parent)
    main_dust, main_edge = dust_of(data_dir, "main", parent)
    stars = load_sample(data_dir, TIER)
    selected = load_input(data_dir / f"first_pass_{TIER}.npz")
    rows, others = match(stars, selected)
    if rows.size != stars["source_id"].size:
        raise ValueError("Some selected stars are missing")
    stars["b_deg"] = selected["b_deg"][others]
    stars["distance_pc"] = 1000 / selected["parallax_corrected_mas"][others]
    add_places(data_dir, stars)
    stars["cell_a_ks"] = dust_of_cells(stars)
    parent["cell_a_ks"] = catalogue_dust_of(parent, stars)
    for name in POPULATIONS:
        parent[name] = parent[name] & parent["aspgap"] & parent[TIER]
    # Both maps start at different distances, so compare them where both reach.
    near = parent["distance_pc"] < main_edge
    shared = np.isin(stars["source_id"], parent["source_id"])
    return (
        parent,
        stars,
        {
            "parent_stars": int(parent["kept"].size),
            "first_pass_stars": int(shared.size),
            "first_pass_stars_in_parent": int(shared.sum()),
            "share_beyond_map": float((stars["distance_pc"] > edge).mean()),
            "map_edge_pc": edge,
            "main_map_correlation": float(
                np.corrcoef(parent["dust"][near], main_dust[near])[0, 1]
            ),
            "main_map_median_difference": float(
                np.median((parent["dust"] - main_dust)[near])
            ),
        },
    )


def mark_rows(parent: Table, rng: np.random.Generator) -> list[dict[str, object]]:
    """Check each step on stars that were not used to fit it."""
    rows: list[dict[str, object]] = []

    def add_ratio(
        mark: int, group: str, found: Array, predicted: Array, patch: NDArray
    ) -> None:
        ratio, error = cluster_ratio(found, predicted, patch)
        rows.append(
            {
                "mark": mark,
                "group": group,
                "stars": found.size,
                "value": ratio,
                "error": error,
                "passes": abs(ratio - 1) < MARK_ERRORS * error,
            }
        )

    half = rng.random(parent["kept"].size) < 0.5
    share = fit_map({k: v[half] for k, v in parent.items()})[parent["map_cell"]]
    layer = np.floor(parent["height_pc"] / LAYER_PC).astype(int)
    for k in np.unique(layer):
        chosen = ~half & (layer == k)
        found, patch = parent["kept"][chosen].astype(float), parent["patch"][chosen]
        add_ratio(1, f"{k * LAYER_PC:.0f} pc", found, share[chosen], patch)

    stars = {k: v[parent["kept"]] for k, v in parent.items()}
    patches, index = np.unique(stars["patch"], return_inverse=True)
    fold = rng.permutation(np.arange(patches.size) % FOLDS)[index]
    classes, number = dust_classes(stars, "main")
    for population in POPULATIONS:
        predicted = {name: np.zeros(fold.size) for name in ("main", "no_dust")}
        for i in range(FOLDS):
            seen = {k: v[fold != i] for k, v in stars.items()}
            hidden = {k: v[fold == i] for k, v in stars.items()}
            for name, values in predicted.items():
                values[fold == i] = chance(fit_dust(seen, population, name), hidden)
        found = stars[population].astype(float)
        likelihood = {
            name: found * np.log(p) + (1 - found) * np.log1p(-p)
            for name, p in predicted.items()
        }
        gain = np.bincount(index, likelihood["main"] - likelihood["no_dust"])
        error = np.sqrt(gain.size) * gain.std(ddof=1)
        rows.append(
            {
                "mark": 2 if population == "high_alpha" else "not a mark",
                "group": f"{population}, gain in log likelihood",
                "stars": found.size,
                "value": gain.sum(),
                "error": error,
                "passes": gain.sum() > MARK_GAIN_ERRORS * error,
            }
        )
        for k in range(number):
            chosen = classes == k
            add_ratio(
                3,
                f"{population}, dust class {k}",
                found[chosen],
                predicted["main"][chosen],
                stars["patch"][chosen],
            )
    return rows


def pulls(stars: Table, weights: dict[str, Array]) -> Array:
    """First-pass estimates of the pull towards the plane, in km/s/Myr.

    Returns:
        Estimates and their sampling errors, by (population, window, 2).
    """
    result = np.zeros((len(POPULATIONS), len(WINDOW_CENTRES_PC), 2))
    z = stars["height_pc"]
    for i, name in enumerate(POPULATIONS):
        for j, height in enumerate(WINDOW_CENTRES_PC):
            chosen = stars[name] & (np.abs(z - height) < WINDOW_HALF_WIDTH_PC)
            squares = window_squares(stars, chosen, height)
            value, error = weighted_pull(
                z[chosen], squares, height, WINDOW_HALF_WIDTH_PC, weights[name][chosen]
            )
            result[i, j] = -np.sign(height) * value, error
    return result / KMS_TO_PC_PER_MYR


def difference(values: Array) -> Array:
    """Low-α minus high-α pull as a percentage of the toy low-α pull, by window."""
    return 100 * (values[0, :, 0] - values[1, :, 0]) / true_pulls()[0]


def corrections(
    parent: Table,
    stars: Table,
    version: str,
    star_weights: Array | None = None,
    patch_weights: Array | None = None,
) -> tuple[Array, dict[str, Array]]:
    """Share kept in step 1 for each star, and in step 2 by population."""
    kept = {k: v[parent["kept"]] for k, v in parent.items()}
    weights = None if patch_weights is None else patch_weights[kept["patch"]]
    before = fit_map(parent, star_weights)[stars["map_cell"]]
    return before, {
        name: share_behind_dust(fit_dust(kept, name, version, weights), stars)
        for name in POPULATIONS
    }


def draw(
    parent: Table, stars: Table, version: str
) -> Callable[[np.random.SeedSequence], tuple[Array, Array]]:
    """Return a function that refits both steps to one random draw."""
    patches = np.unique(parent["patch"])

    def refit(seed: np.random.SeedSequence) -> tuple[Array, Array]:
        rng = np.random.default_rng(seed)
        chosen = rng.choice(patches, patches.size)
        patch_weights = np.bincount(chosen, minlength=12 * PATCH_NSIDE**2).astype(float)
        # Smooth weights stand in for counts of 0, 1, 2 and so on. A sparse cell can
        # then never lose all its kept stars, which would give an infinite weight.
        star_weights = rng.exponential(1.0, parent["kept"].size)
        before, dust = corrections(parent, stars, version, star_weights, patch_weights)
        weights = {name: 1 / (before * dust[name]) for name in POPULATIONS}
        values = pulls(stars, weights)
        return difference(values), values[0, :, 0]

    return refit


def limit_dust(stars: Table, max_dust: float) -> Table:
    """The stars with no more than this dust in front of them."""
    keep = stars["dust"] <= max_dust
    return {name: values[keep] for name, values in stars.items()}


def left_rows(
    parent: Table, stars: Table, draws: int, seed: int
) -> tuple[list[dict[str, object]], dict[str, dict[str, Array]], Array]:
    """Measure the error left after both corrections, for one set of stars.

    Returns:
        A row for each window, the weights under each version, and the low-α pull
        after the main correction in each random draw, by (draw, window).
    """
    fits = {name: corrections(parent, stars, name) for name in VERSIONS}
    before, dust = fits["main"]
    one = np.ones(before.size)
    weights = {
        "none": dict.fromkeys(POPULATIONS, one),
        "before_chemistry": dict.fromkeys(POPULATIONS, 1 / before),
        "dust": {name: 1 / dust[name] for name in POPULATIONS},
    } | {
        f"both_{version}": {name: 1 / (first * second[name]) for name in POPULATIONS}
        for version, (first, second) in fits.items()
    }
    seeds = np.random.SeedSequence(seed).spawn(draws)
    with ThreadPoolExecutor(os.cpu_count()) as pool:
        drawn = list(pool.map(draw(parent, stars, "main"), seeds))
    scatter = np.array([each[0] for each in drawn]).std(axis=0, ddof=1)
    found = {
        label: difference(pulls(stars, chosen)) for label, chosen in weights.items()
    }
    changes = {name: found[f"both_{name}"] - found["both_main"] for name in VERSIONS}
    largest = np.max([np.abs(change) for change in changes.values()], axis=0)
    rows: list[dict[str, object]] = [
        {
            "height_pc": height,
            "correction_percent": float(found["both_main"][j] - found["none"][j]),
            **{
                f"change_{name}_percent": float(changes[name][j])
                for name in VERSIONS[1:]
            },
            "correction_error_percent": float(scatter[j]),
            "error_left_percent": float(largest[j] + 2 * scatter[j]),
        }
        for j, height in enumerate(WINDOW_CENTRES_PC)
    ]
    return rows, weights, np.array([each[1] for each in drawn])


def limit_rows(
    stars: Table,
    limited: Table,
    weights: dict[str, Array],
    limited_weights: dict[str, Array],
    scatter: Array,
) -> list[dict[str, object]]:
    """What the dust limit removes, and what it does to the low-α pull."""
    whole, kept = pulls(stars, weights), pulls(limited, limited_weights)
    rows: list[dict[str, object]] = []
    for j, height in enumerate(WINDOW_CENTRES_PC):
        row: dict[str, object] = {"height_pc": height}
        for name in POPULATIONS:
            for label, table in (("stars", stars), ("kept", limited)):
                near = np.abs(table["height_pc"] - height) < WINDOW_HALF_WIDTH_PC
                row[f"{name}_{label}"] = int((table[name] & near).sum())
        change = float(kept[0, j, 0] - whole[0, j, 0])
        row |= {
            "low_alpha_change_kms_myr": change,
            "change_error_kms_myr": float(scatter[j]),
            "new_slope": abs(change) > MARK_ERRORS * float(scatter[j]),
        }
        rows.append(row)
    return rows


def write_table(path: Path, rows: list[dict[str, object]]) -> None:
    """Write rows as CSV, with four significant figures."""
    with path.open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow(
                {k: f"{v:.4g}" if isinstance(v, float) else v for k, v in row.items()}
            )
    print(f"Wrote {path}")


def main() -> None:
    """Fit the model, check it and write the tables."""
    parser = argparse.ArgumentParser(description="Model the stars that are lost.")
    parser.add_argument("--draws", type=int, default=200)
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--data-dir", type=Path, default=Path("data"))
    parser.add_argument("--output-dir", type=Path, default=Path("results"))
    args = parser.parse_args()
    if args.draws < 2:
        parser.error("--draws must be at least 2, to measure the scatter")
    args.output_dir.mkdir(parents=True, exist_ok=True)

    parent, stars, facts = load_tables(args.data_dir)
    marks = mark_rows(parent, np.random.default_rng(args.seed))
    write_table(args.output_dir / "selection_model_marks.csv", marks)

    left, weights, low_pulls = left_rows(parent, stars, args.draws, args.seed)
    estimates = {label: pulls(stars, chosen) for label, chosen in weights.items()}
    write_table(
        args.output_dir / "selection_model_pulls.csv",
        [
            {
                "weights": label,
                "population": name,
                "height_pc": height,
                "pull_kms_myr": float(values[i, j, 0]),
                "error_kms_myr": float(values[i, j, 1]),
            }
            for label, values in estimates.items()
            for i, name in enumerate(POPULATIONS)
            for j, height in enumerate(WINDOW_CENTRES_PC)
        ],
    )
    write_table(args.output_dir / "selection_model_left.csv", left)

    limited = limit_dust(stars, MAX_DUST)
    left, limited_weights, limited_pulls = left_rows(
        parent, limited, args.draws, args.seed
    )
    write_table(args.output_dir / "selection_model_limited_left.csv", left)
    # The same seed gives both sets of stars the same draws, so the draws are paired.
    scatter = (limited_pulls - low_pulls).std(axis=0, ddof=1)
    write_table(
        args.output_dir / "selection_model_limit.csv",
        limit_rows(
            stars,
            limited,
            weights["both_main"],
            limited_weights["both_main"],
            scatter,
        ),
    )
    passed = {
        str(mark): all(bool(row["passes"]) for row in marks if row["mark"] == mark)
        for mark in (1, 2, 3)
    }
    metadata = run_metadata(
        {
            "tier": TIER,
            "map_nside": MAP_NSIDE,
            "patch_nside": PATCH_NSIDE,
            "prior_stars": PRIOR_STARS,
            "dust_class_limits_e": CLASS_LIMITS,
            "catalogue_dust_class_limits_a_ks": CATALOGUE_LIMITS,
            "folds": FOLDS,
            "draws": args.draws,
            "max_dust_e": MAX_DUST,
            "estimator": "jeans_central",
            "facts": facts,
            "marks_passed": passed,
        },
        args.seed,
    )
    record = args.output_dir / "selection_model.json"
    record.write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {record}")


if __name__ == "__main__":
    main()
