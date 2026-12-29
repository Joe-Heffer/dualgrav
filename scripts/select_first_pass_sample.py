"""Apply the first-pass sample cuts, and count high-α and low-α stars.

Run scripts/fetch_development_slice.py first. With --fit-line, the script fits
the line between the populations and stops. Otherwise it uses the line fixed in
docs/methods/sample.md. No velocities are read.

Usage: uv run python scripts/select_first_pass_sample.py [--fit-line]
           [--data-dir data] [--output-dir results]
"""

import argparse
import csv
import json
from dataclasses import asdict
from pathlib import Path

import numpy as np

from dualgrav import sample
from dualgrav.kinematics import SUN_HEIGHT_PC, SUN_RADIUS_PC
from dualgrav.provenance import load_input, run_metadata
from dualgrav.sample import DividingLine

# Fixed before any velocity was fetched. See docs/methods/sample.md.
LINE = DividingLine(0.099, -0.182, (-0.55, 0.05))
METALLICITY_EDGES = np.linspace(-1.0, 0.4, 15)
SMOOTHINGS_DEX = (0.0075, 0.01, 0.015)
WINDOW_CENTRES_PC = (-800.0, -400.0, 400.0, 800.0)
WINDOW_HALF_WIDTH_PC = 200.0
MINIMUM_STARS = {"high_alpha": 10_000, "low_alpha": 2_000}


def match(
    left: np.ndarray | dict[str, np.ndarray],
    right: np.ndarray | dict[str, np.ndarray],
) -> tuple[np.ndarray, np.ndarray]:
    """Row numbers in each table of the stars that are in both."""
    _, rows_left, rows_right = np.intersect1d(
        left["source_id"], right["source_id"], return_indices=True
    )
    return rows_left, rows_right


def select(
    red_clump: np.ndarray, gaia: np.ndarray, aspgap: np.ndarray
) -> tuple[dict[str, np.ndarray], dict[str, int]]:
    """Apply the cuts in order. Return the stars, and the number left each time."""
    counts = {"red_clump_in_slice": int(red_clump.size)}
    rows, gaia_rows = match(red_clump, gaia)
    stars = gaia[gaia_rows]
    if not np.allclose(red_clump["parallax"][rows], stars["parallax"], atol=1e-5):
        raise ValueError("The catalogues disagree about the parallax of some stars")
    # The Gaia query is a loose version of the brightness, RUWE and distance cuts.
    counts["with_velocity_and_in_gaia_query"] = int(stars.size)

    parallax = stars["parallax"] - sample.parallax_zero_point(
        stars["phot_g_mean_mag"],
        stars["nu_eff_used_in_astrometry"],
        stars["pseudocolour"],
        stars["ecl_lat"],
        stars["astrometric_params_solved"],
    )
    counts["without_zero_point"] = int(np.isnan(parallax).sum())
    planar_distance, height = sample.galactic_position(parallax, stars["l"], stars["b"])
    keep = np.ones(stars.size, bool)
    for name, mask in sample.cut_masks(
        stars["l"],
        planar_distance,
        height,
        stars["grvs_mag"],
        parallax,
        stars["parallax_error"],
        stars["ruwe"],
    ).items():
        keep &= mask
        counts[f"after_{name}"] = int(keep.sum())
    stars, parallax, height = stars[keep], parallax[keep], height[keep]
    planar_distance = planar_distance[keep]

    rows, chemistry_rows = match(stars, aspgap)
    chemistry = aspgap[chemistry_rows]
    finite = np.isfinite(chemistry["aom_xp"]) & np.isfinite(chemistry["moh_xp"])
    rows, chemistry = rows[finite], chemistry[finite]
    counts["with_aspgap_chemistry"] = int(rows.size)
    return {
        "source_id": stars["source_id"][rows],
        "l_deg": stars["l"][rows],
        "b_deg": stars["b"][rows],
        "parallax_corrected_mas": parallax[rows],
        "parallax_error_mas": stars["parallax_error"][rows],
        "planar_distance_pc": planar_distance[rows],
        "height_pc": height[rows],
        "g_rvs": stars["grvs_mag"][rows],
        "m_h": chemistry["moh_xp"].astype(float),
        "alpha_m": chemistry["aom_xp"].astype(float),
        "alpha_m_error": chemistry["e_aom_xp"],
    }, counts


def fit_line(stars: dict[str, np.ndarray]) -> None:
    """Print the fitted line for each smoothing. The middle one is used."""
    for smoothing in SMOOTHINGS_DEX:
        line, points = sample.fit_dividing_line(
            stars["m_h"], stars["alpha_m"], METALLICITY_EDGES, smoothing=smoothing
        )
        print(f"Smoothing {smoothing} dex: {line}")
        for centre, n_stars, minimum in points:
            print(f"  [M/H] {centre:+.2f}: {n_stars} stars, minimum {minimum:.3f}")


def window_counts(
    stars: dict[str, np.ndarray], populations: dict[str, np.ndarray], tier: str
) -> list[dict[str, object]]:
    """Count each population in each height window."""
    rows = []
    for centre in WINDOW_CENTRES_PC:
        window = np.abs(stars["height_pc"] - centre) < WINDOW_HALF_WIDTH_PC
        for name, members in populations.items():
            count = int(np.count_nonzero(window & members))
            rows.append(
                {
                    "tier": tier,
                    "population": name,
                    "height_pc": centre,
                    "stars": count,
                    "minimum": MINIMUM_STARS[name],
                    "enough": count >= MINIMUM_STARS[name],
                }
            )
    return rows


def main() -> None:
    """Select the sample from both tiers, and write the counts."""
    parser = argparse.ArgumentParser(description="Select the first-pass sample.")
    parser.add_argument("--fit-line", action="store_true")
    parser.add_argument("--data-dir", type=Path, default=Path("data"))
    parser.add_argument("--output-dir", type=Path, default=Path("results"))
    args = parser.parse_args()
    tables = {
        name: load_input(args.data_dir / f"slice_{name}.npy")
        for name in ("tier1", "tier2", "gaia", "aspgap")
    }

    if args.fit_line:
        stars, counts = select(tables["tier2"], tables["gaia"], tables["aspgap"])
        print(json.dumps(counts, indent=2))
        fit_line(stars)
        return
    cut_counts, rows = {}, []
    for tier in ("tier2", "tier1"):
        stars, counts = select(tables[tier], tables["gaia"], tables["aspgap"])
        high, low = LINE.split(stars["m_h"], stars["alpha_m"])
        populations = {"high_alpha": high, "low_alpha": low}
        counts |= {name: int(mask.sum()) for name, mask in populations.items()}
        counts["in_gap"] = int((~high & ~low).sum())
        cut_counts[tier] = counts
        rows += window_counts(stars, populations, tier)
        np.savez(
            args.data_dir / f"first_pass_{tier}.npz",
            allow_pickle=False,
            **(stars | populations),
        )

    args.output_dir.mkdir(parents=True, exist_ok=True)
    table = args.output_dir / "first_pass_counts.csv"
    with table.open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    metadata = run_metadata(
        {
            "dividing_line": asdict(LINE),
            "alpha_gap_dex": sample.ALPHA_GAP_DEX,
            "longitude_range_deg": sample.LONGITUDE_RANGE,
            "planar_distance_range_pc": sample.PLANAR_DISTANCE_RANGE_PC,
            "height_range_pc": sample.HEIGHT_RANGE_PC,
            "sun_height_pc": SUN_HEIGHT_PC,
            "sun_radius_pc": SUN_RADIUS_PC,
            "max_g_rvs": sample.MAX_G_RVS,
            "max_parallax_error_fraction": sample.MAX_PARALLAX_ERROR_FRACTION,
            "max_ruwe": sample.MAX_RUWE,
            "window_centres_pc": WINDOW_CENTRES_PC,
            "window_half_width_pc": WINDOW_HALF_WIDTH_PC,
            "stars_after_each_cut": cut_counts,
        },
        seed=None,
    )
    record = table.with_suffix(".json")
    record.write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(cut_counts, indent=2))
    print(table.read_text())


if __name__ == "__main__":
    main()
