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
from fetch_development_slice import run_gaia_query
from full_height_table import write

from dualgrav.kinematics import SUN_HEIGHT_PC
from dualgrav.provenance import run_metadata
from dualgrav.sample import (
    HEIGHT_RANGE_PC,
    LONGITUDE_RANGE,
    PLANAR_DISTANCE_RANGE_PC,
    galactic_position,
)

HEIGHT_BIN_PC = 100.0
DISTANCE_BIN_PC = 500.0
LONGITUDE_STEP_DEG = 1.0
MIN_LONGITUDE_STEP_DEG = 0.05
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
SELECT kind, height_bin, distance_bin, faint, COUNT(*) AS stars FROM (
  SELECT
    CASE WHEN bp_rp > 1 AND logg < 3.5
        AND phot_g_mean_mag - 1.9 * bp_rp + 5 * LOG10(ABS(parallax)) - 10
          BETWEEN -2.15 AND -1.42 THEN 0
      WHEN logg < 3.5 THEN 1 WHEN logg < 4.1 THEN 2 ELSE 3 END AS kind,
    FLOOR((1000 / parallax * SIN(RADIANS(b)) + {sun_height}) / {height_bin})
      AS height_bin,
    FLOOR(1000 / parallax * COS(RADIANS(b)) / {distance_bin}) AS distance_bin,
    CASE WHEN grvs_mag < 13 THEN 0 ELSE 1 END AS faint
  FROM gaiadr4.gaia_source
  WHERE l >= {low} AND l < {high} AND grvs_mag < 14 AND ruwe < 1.4
    AND radial_velocity IS NOT NULL AND teff BETWEEN 3500 AND 6500
    AND logg IS NOT NULL AND parallax > 0.2 AND parallax_over_error > 10
) AS chosen
WHERE height_bin BETWEEN {first_height} AND {last_height}
  AND distance_bin BETWEEN 0 AND {last_distance}
GROUP BY kind, height_bin, distance_bin, faint"""
QUERY_VALUES = {
    "sun_height": SUN_HEIGHT_PC,
    "height_bin": HEIGHT_BIN_PC,
    "distance_bin": DISTANCE_BIN_PC,
    "first_height": round(-HEIGHT_RANGE_PC[1] / HEIGHT_BIN_PC),
    "last_height": round(HEIGHT_RANGE_PC[1] / HEIGHT_BIN_PC) - 1,
    "last_distance": round(MAX_PLANAR_DISTANCE_PC / DISTANCE_BIN_PC) - 1,
}
KINDS = ("clump", "giant", "subgiant", "dwarf")


def count_range(low: float, high: float) -> Counter[tuple[int, int, int, int]]:
    """Count stars in a range of longitude, in smaller parts if it is stopped."""
    try:
        text = run_gaia_query(QUERY.format(low=low, high=high, **QUERY_VALUES))
    except RuntimeError:
        if high - low < 2 * MIN_LONGITUDE_STEP_DEG:
            raise
        middle = round((low + high) / 2, 6)
        return count_range(low, middle) + count_range(middle, high)
    counts: Counter[tuple[int, int, int, int]] = Counter()
    for *key, stars in list(csv.reader(io.StringIO(text)))[1:]:
        kind, height, distance, faint = (round(float(k)) for k in key)
        counts[kind, height, distance, faint] += int(stars)
    print(f"l = {low}° to {high}°: {sum(counts.values())} stars", flush=True)
    return counts


def count_slice() -> list[dict[str, object]]:
    """Count stars in the whole slice, one row for each kind and place."""
    edges = np.arange(*LONGITUDE_RANGE, LONGITUDE_STEP_DEG).tolist()
    total: Counter[tuple[int, int, int, int]] = Counter()
    with ThreadPoolExecutor(3) as pool:
        for part in pool.map(
            lambda low: count_range(low, low + LONGITUDE_STEP_DEG), edges
        ):
            total += part
    return [
        {
            "kind": KINDS[kind],
            "height_from_pc": int(height * HEIGHT_BIN_PC),
            "planar_distance_from_pc": int(distance * DISTANCE_BIN_PC),
            "g_rvs_from": 13 if faint else 0,
            "stars": stars,
        }
        for (kind, height, distance, faint), stars in sorted(total.items())
    ]


def high_alpha_shares(data_dir: Path) -> dict[int, float]:
    """Return the high-α share of Tier 2 red clump stars, by distance from the plane.

    Stars in the gap between the populations count towards the total. The two sides
    are joined.
    """
    stars = np.load(data_dir / "first_pass_tier2.npz")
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
        if record["query"] != QUERY:
            raise ValueError(f"{saved} is from another query. Delete it to run again")
        rows = record["rows"]
    else:
        rows = count_slice()
        text = json.dumps({"query": QUERY, "rows": rows})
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
