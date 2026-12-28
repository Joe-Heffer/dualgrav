"""Count stars in Gaia DR4 that could trace the pull, by type and distance.

Only counts inside the development slice are requested. The archive groups the stars,
so no star is downloaded. The choices are in docs/methods/flexible-fit.md.

Usage: uv run python scripts/tracer_counts.py [--data-dir data]
           [--output-dir results]
"""

import argparse
import csv
import io
import json
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from fetch_development_slice import GAIA_DR4_PIXEL, run_gaia_query, slice_pixels
from full_height_table import write

from dualgrav.kinematics import SUN_HEIGHT_PC
from dualgrav.provenance import load_input, run_metadata
from dualgrav.sample import (
    HEIGHT_RANGE_PC,
    LONGITUDE_RANGE,
    PLANAR_DISTANCE_RANGE_PC,
    galactic_position,
)

HEIGHT_BIN_PC = 100.0
DISTANCE_BIN_PC = 500.0
MAX_PLANAR_DISTANCE_PC = 4000.0
MAGNITUDE_LIMITS = (13, 14)
FAR_LIMITS_PC = (2000.0, 3000.0, 4000.0)
OUTSIDE_PER_STAR_INSIDE = 5.0
"""Longitudes outside the slice for each one inside, if stars are spread evenly."""

TYPES = {
    "red_clump": ("clump",),
    "giants": ("clump", "giant"),
    "giants_and_subgiants": ("clump", "giant", "subgiant"),
    "all": ("clump", "giant", "subgiant", "dwarf"),
}

QUERY = """\
SELECT gravity_bin, height_bin, distance_bin, magnitude, COUNT(*) AS stars FROM (
  SELECT
    FLOOR(10 * logg) AS gravity_bin,
    FLOOR((1000 / parallax * SIN(RADIANS(b)) + {sun_height}) / {height_bin})
      AS height_bin,
    FLOOR(1000 / parallax * COS(RADIANS(b)) / {distance_bin}) AS distance_bin,
    FLOOR(grvs_mag) AS magnitude
  FROM gaiadr4.gaia_source
  WHERE source_id >= {first} AND source_id < {last}
    AND l >= {low} AND l < {high} AND grvs_mag < 14 AND ruwe < 1.4
    AND radial_velocity IS NOT NULL AND teff BETWEEN 3500 AND 6500
    AND logg IS NOT NULL AND parallax > 0.2 AND parallax_over_error > 10{extra}
) AS chosen
WHERE height_bin >= {first_height} AND height_bin <= {last_height}
  AND distance_bin <= {last_distance}
GROUP BY gravity_bin, height_bin, distance_bin, magnitude"""
CLUMP = """
    AND bp_rp > 1 AND logg < 3.5
    AND phot_g_mean_mag - 1.9 * bp_rp + 5 * LOG10(ABS(parallax)) - 10
      BETWEEN -2.15 AND -1.42"""
"""Added to the query to count red clump candidates alone. The archive has no CASE."""

QUERY_VALUES = {
    "sun_height": SUN_HEIGHT_PC,
    "height_bin": HEIGHT_BIN_PC,
    "distance_bin": DISTANCE_BIN_PC,
    "first_height": round(-HEIGHT_RANGE_PC[1] / HEIGHT_BIN_PC),
    "last_height": round(HEIGHT_RANGE_PC[1] / HEIGHT_BIN_PC) - 1,
    "last_distance": round(MAX_PLANAR_DISTANCE_PC / DISTANCE_BIN_PC) - 1,
}
KINDS = ("clump", "giant", "subgiant", "dwarf")
Counts = Counter[tuple[int, int, int, int]]
"""Stars by tenth of log g, height bin, distance bin and whole magnitude."""


def count_pixel(pixel: int, extra: str) -> Counts:
    """Count the stars of the slice in one pixel of sky.

    The archive stores rows in this order, so this is much faster than longitude.
    """
    low, high = LONGITUDE_RANGE
    first = pixel * GAIA_DR4_PIXEL
    text = run_gaia_query(
        QUERY.format(
            first=first,
            last=first + GAIA_DR4_PIXEL,
            low=low,
            high=high,
            extra=extra,
            **QUERY_VALUES,
        )
    )
    counts: Counts = Counter()
    for *key, stars in list(csv.reader(io.StringIO(text)))[1:]:
        gravity, height, distance, magnitude = (round(float(k)) for k in key)
        counts[gravity, height, distance, magnitude] += int(stars)
    print(f"pixel {pixel}: {sum(counts.values())} stars", flush=True)
    return counts


def by_kind(everything: Counts, clump: Counts) -> Counts:
    """Sort stars into the kinds in ``KINDS``, and bright or faint."""
    result: Counts = Counter()
    for (gravity, height, distance, magnitude), stars in everything.items():
        kind = 1 if gravity < 35 else 2 if gravity < 41 else 3
        result[kind, height, distance, int(magnitude >= 13)] += stars
    for (_, height, distance, magnitude), stars in clump.items():
        faint = int(magnitude >= 13)
        result[0, height, distance, faint] += stars
        result[1, height, distance, faint] -= stars
    if min(result.values()) < 0:
        raise ValueError("more red clump candidates than giants")
    return result


def count_slice() -> list[dict[str, object]]:
    """Count stars in the whole slice, one row for each kind and place."""
    pixels = slice_pixels()
    jobs = [(pixel, extra) for extra in ("", CLUMP) for pixel in pixels]
    with ThreadPoolExecutor(3) as pool:
        parts = list(pool.map(lambda job: count_pixel(*job), jobs))
    everything, clump = (
        sum(half, Counter()) for half in (parts[: len(pixels)], parts[len(pixels) :])
    )
    return [
        {
            "kind": KINDS[kind],
            "height_from_pc": int(height * HEIGHT_BIN_PC),
            "planar_distance_from_pc": int(distance * DISTANCE_BIN_PC),
            "g_rvs_from": 13 if faint else 0,
            "stars": stars,
        }
        for (kind, height, distance, faint), stars in sorted(
            by_kind(everything, clump).items()
        )
    ]


def high_alpha_shares(data_dir: Path) -> dict[int, float]:
    """Return the high-α share of Tier 2 red clump stars, by distance from the plane.

    Stars in the gap between the populations count towards the total. The two sides
    are joined.
    """
    stars = load_input(data_dir / "first_pass_tier2.npz")
    _, z = galactic_position(
        stars["parallax_corrected_mas"], stars["l_deg"], stars["b_deg"]
    )
    edges = np.arange(HEIGHT_RANGE_PC[0], HEIGHT_RANGE_PC[1] + 1, HEIGHT_BIN_PC)
    everything = np.histogram(np.abs(z), edges)[0]
    high = np.histogram(np.abs(z)[stars["high_alpha"]], edges)[0]
    return {
        int(e): float(h / n) for e, h, n in zip(edges, high, everything, strict=False)
    }


def summary(rows: list[dict], shares: dict[int, float]) -> list[dict[str, object]]:
    """Add up the counts for each choice of stars, volume and magnitude limit."""
    result: list[dict[str, object]] = []
    for name, kinds in TYPES.items():
        for far in FAR_LIMITS_PC:
            for limit in MAGNITUDE_LIMITS:
                stars, high = 0, 0.0
                for row in rows:
                    height = int(row["height_from_pc"])
                    # Distance from the plane of the edge nearer to it.
                    near = height if height >= 0 else -height - int(HEIGHT_BIN_PC)
                    if (
                        row["kind"] in kinds
                        and near in shares
                        and PLANAR_DISTANCE_RANGE_PC[0]
                        <= int(row["planar_distance_from_pc"])
                        < far
                        and int(row["g_rvs_from"]) < limit
                    ):
                        stars += int(row["stars"])
                        high += int(row["stars"]) * shares[near]
                result.append(
                    {
                        "stars_used": name,
                        "planar_distance_to_pc": far,
                        "g_rvs_limit": limit,
                        "stars_in_slice": stars,
                        "high_alpha_in_slice": round(high),
                        "high_alpha_outside": round(OUTSIDE_PER_STAR_INSIDE * high),
                    }
                )
    return result


def main() -> None:
    """Count the stars, or reuse earlier counts, and write the tables."""
    parser = argparse.ArgumentParser(description="Count possible tracers in DR4.")
    parser.add_argument("--data-dir", type=Path, default=Path("data"))
    parser.add_argument("--output-dir", type=Path, default=Path("results"))
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    metadata = run_metadata(
        {
            "query": QUERY,
            "query_addition_for_clump": CLUMP,
            "query_values": QUERY_VALUES,
            "longitude_range_deg": LONGITUDE_RANGE,
            "types": TYPES,
            "outside_per_star_inside": OUTSIDE_PER_STAR_INSIDE,
        },
        seed=None,
    )
    saved = args.data_dir / "tracer_counts.json"
    if saved.exists():
        record = json.loads(saved.read_text(encoding="utf-8"))
        if record["query"] != QUERY + CLUMP:
            raise ValueError(f"{saved} is from another query. Delete it to run again")
        rows = record["rows"]
    else:
        rows = count_slice()
        text = json.dumps({"query": QUERY + CLUMP, "rows": rows})
        saved.write_text(text + "\n", encoding="utf-8")
    write(args.output_dir / "tracer_counts.csv", rows)
    shares = high_alpha_shares(args.data_dir)
    table = summary(rows, shares)
    write(args.output_dir / "tracer_summary.csv", table)
    for row in table:
        print(row)
    path = args.output_dir / "tracer_counts.json"
    metadata["high_alpha_share_by_height_pc"] = shares
    path.write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {path}")


if __name__ == "__main__":
    main()
