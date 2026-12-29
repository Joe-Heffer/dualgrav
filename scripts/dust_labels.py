"""Test whether dust makes AspGap give high-α stars the wrong label.

It compares AspGap with APOGEE in the development slice, by the dust in front of each
star. The sample, the measure and the way of reading it were fixed before any label
was compared. See docs/methods/dust-labels.md.

First run fetch_development_slice.py four times (alone, with --parent, with --dust and
with --apogee).

Usage: uv run python scripts/dust_labels.py [--draws 1000] [--seed 1]
           [--data-dir data] [--output-dir results]
"""

import argparse
import csv
import json
from itertools import product
from pathlib import Path

import numpy as np
from numpy.typing import NDArray
from purity_table import STAR_BAD
from select_first_pass_sample import LINE, match
from selection_model import add_places

from dualgrav import sample
from dualgrav.provenance import load_input, run_metadata
from dualgrav.selection import cluster_ratio, fit_logistic, logistic

Array = NDArray[np.float64]
Table = dict[str, NDArray]

DUST_LIMITS = (0.14, 0.28)
"""Limits between clear, medium and thick dust, in the map's unit E."""
DUST_NAMES = ("clear", "medium", "thick")
THICK = 2
MAX_LOG_G = 3.5
TRAINING_SNR = 200.0
"""AspGap was trained only on stars with a higher APOGEE signal-to-noise ratio."""
HALF_WAY = 0.64
"""Between 0.27, if labels cause the whole loss, and 1, if they cause none."""
INTERVAL = (2.5, 97.5)


def good_apogee(data_dir: Path) -> NDArray:
    """APOGEE giants with good chemistry, one row for each star."""
    apogee = load_input(data_dir / "slice_apogee.npy")
    good = (apogee["aspcapflag"] & STAR_BAD == 0) & (apogee["logg"] < MAX_LOG_G)
    # Missing values are NaN or large and negative.
    good &= (apogee["alpha_m"] > -9) & (apogee["m_h"] > -9) & (apogee["logg"] > -9)
    apogee = apogee[good]
    _, first = np.unique(apogee["source_id"], return_index=True)
    return apogee[first]


def join(data_dir: Path, gaia_name: str, aspgap_name: str) -> Table:
    """Giants in one Gaia table with both sets of labels and their dust."""
    gaia = load_input(data_dir / f"slice_{gaia_name}.npy")
    apogee = good_apogee(data_dir)
    rows, others = match(gaia, apogee)
    gaia, apogee = gaia[rows], apogee[others]
    parallax = gaia["parallax"] - sample.parallax_zero_point(
        gaia["phot_g_mean_mag"],
        gaia["nu_eff_used_in_astrometry"],
        gaia["pseudocolour"],
        gaia["ecl_lat"],
        gaia["astrometric_params_solved"],
    )
    # The dust map was read up to 68° from latitude zero.
    keep = (parallax > 0) & (np.abs(gaia["b"]) < 67.9)
    gaia, apogee, parallax = gaia[keep], apogee[keep], parallax[keep]
    high, low = LINE.split(apogee["m_h"], apogee["alpha_m"])
    stars: Table = {
        "source_id": gaia["source_id"],
        "l_deg": gaia["l"],
        "b_deg": gaia["b"],
        "distance_pc": 1000 / parallax,
        "g_mag": gaia["phot_g_mean_mag"].astype(float),
        "m_h": apogee["m_h"].astype(float),
        "above_line": (apogee["alpha_m"] - LINE.alpha(apogee["m_h"])).astype(float),
        "trained": apogee["snr"] > TRAINING_SNR,
        "true_high": high,
        "true_low": low,
    }
    add_places(data_dir, stars)
    stars["dust_class"] = np.searchsorted(DUST_LIMITS, stars["dust"], side="right")
    aspgap = load_input(data_dir / f"slice_{aspgap_name}.npy")
    abundances = np.full((2, keep.sum()), np.nan)
    rows, others = match(stars, aspgap)
    abundances[:, rows] = aspgap["moh_xp"][others], aspgap["aom_xp"][others]
    stars["chemistry"] = np.isfinite(abundances).all(axis=0)
    stars["seen_high"], stars["seen_low"] = LINE.split(*abundances)
    return stars


def label_ratio(
    stars: Table,
    dust_class: int = THICK,
    weights: Array | None = None,
    with_brightness: bool = False,
) -> float:
    """R: how often high-α stars keep their label behind dust, compared with clear sky.

    Args:
        stars: True high-α stars that have AspGap chemistry.
        dust_class: Class of dust to compare with clear stars.
        weights: Number of times to count each star. The default is one.
        with_brightness: Whether to compare stars of the same brightness too.
    """
    place = [np.ones(stars["m_h"].size), stars["m_h"], stars["above_line"] / 0.1]
    if with_brightness:
        place.append(stars["g_mag"] - 12)
    dust = [(stars["dust_class"] == k).astype(float) for k in (1, 2)]
    design = np.column_stack(place + dust)
    beta = fit_logistic(design, stars["seen_high"], weights)
    chosen = stars["dust_class"] == dust_class
    w = np.ones(chosen.sum()) if weights is None else weights[chosen]
    clear = design[chosen].copy()
    clear[:, len(place) :] = 0
    return float(
        w @ logistic(design[chosen] @ beta) / (w @ logistic(clear @ beta))
        if w.sum() > 0
        else np.nan
    )


def interval(
    stars: Table,
    draws: int,
    seed: int,
    dust_class: int = THICK,
    with_brightness: bool = False,
) -> tuple[float, float, int]:
    """Middle 95% of R over random draws of sky cells, and the draws without dust."""
    patches, index = np.unique(stars["patch"], return_inverse=True)
    rng = np.random.default_rng(seed)
    values = np.empty(draws)
    for i in range(draws):
        chosen = rng.integers(patches.size, size=patches.size)
        weights = np.bincount(chosen, minlength=patches.size).astype(float)[index]
        values[i] = label_ratio(stars, dust_class, weights, with_brightness)
    low, high = np.nanpercentile(values, INTERVAL)
    return float(low), float(high), int(np.isnan(values).sum())


def reading(low: float, high: float) -> str:
    """Apply the rule fixed on the method page."""
    if high < HALF_WAY:
        return "wrong labels are the main cause"
    if low > HALF_WAY:
        return "wrong labels are not the main cause"
    return "undecided"


def ratio_rows(stars: Table, draws: int, seed: int) -> list[dict[str, object]]:
    """R for each group of stars. Only the first row decides the reading."""
    high = {k: v[stars["true_high"] & stars["chemistry"]] for k, v in stars.items()}
    rows: list[dict[str, object]] = []
    for trained, dust_class, brightness in product(
        (False, True), (THICK, 1), (False, True)
    ):
        group = {k: v[high["trained"] == trained] for k, v in high.items()}
        chosen = group["dust_class"] == dust_class
        clear = group["dust_class"] == 0
        low, top, empty = interval(group, draws, seed, dust_class, brightness)
        decides = not trained and dust_class == THICK and not brightness
        rows.append(
            {
                "decides": decides,
                "apogee_snr": "above 200" if trained else "up to 200",
                "dust": DUST_NAMES[dust_class],
                "same_brightness": brightness,
                "stars": int(chosen.sum()),
                "patches": int(np.unique(group["patch"][chosen]).size),
                "labelled_high": int(group["seen_high"][chosen].sum()),
                "clear_stars": int(clear.sum()),
                "clear_labelled_high": int(group["seen_high"][clear].sum()),
                "ratio": f"{label_ratio(group, dust_class, None, brightness):.3f}",
                "interval_low": f"{low:.3f}",
                "interval_high": f"{top:.3f}",
                "draws_without_dust": empty,
                "reading": reading(low, top) if decides else "",
            }
        )
    return rows


def share_row(
    name: str, stars: Table, members: NDArray[np.bool_], outcome: NDArray[np.bool_]
) -> list[dict[str, object]]:
    """Share of some stars with an outcome, by dust."""
    rows: list[dict[str, object]] = []
    for k, dust in enumerate(DUST_NAMES):
        chosen = members & (stars["dust_class"] == k)
        n, found = int(chosen.sum()), int((chosen & outcome).sum())
        # The ratio to one star for each star is the share itself.
        _, error = cluster_ratio(
            outcome[chosen].astype(float), np.ones(n), stars["patch"][chosen]
        )
        rows.append(
            {
                "share": name,
                "dust": dust,
                "stars": n,
                "found": found,
                "value": f"{found / n:.4f}",
                "error": f"{error:.4f}",
            }
        )
    return rows


def secondary_rows(stars: Table, parent: Table) -> list[dict[str, object]]:
    """Report the shares that do not decide the reading."""
    rows: list[dict[str, object]] = []
    known = stars["chemistry"]
    gap = known & ~stars["seen_high"] & ~stars["seen_low"]
    for trained in (False, True):
        group = stars["trained"] == trained
        text = "above 200" if trained else "up to 200"
        true_high = group & stars["true_high"]
        for name, members, outcome in (
            ("true high-α called low-α", true_high & known, stars["seen_low"]),
            ("true high-α put in the gap", true_high & known, gap),
            ("true high-α without chemistry", true_high, ~known),
            ("true low-α without chemistry", group & stars["true_low"], ~known),
            (
                "true low-α called high-α",
                group & stars["true_low"] & known,
                stars["seen_high"],
            ),
            (
                "AspGap low-α that are truly high-α",
                group & stars["seen_low"],
                stars["true_high"],
            ),
        ):
            rows += share_row(f"{name}, S/N {text}", stars, members, outcome)
    for name in ("true_high", "true_low"):
        text = f"parent {name.replace('true_', 'true ')}-α in Tier 2"
        rows += share_row(text, parent, parent[name], parent["tier2"])
    return rows


def write_table(path: Path, rows: list[dict[str, object]]) -> None:
    """Write rows as CSV."""
    with path.open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(f"Wrote {path}")


def main() -> None:
    """Compare the labels and write the tables."""
    parser = argparse.ArgumentParser(description="Test AspGap labels behind dust.")
    parser.add_argument("--draws", type=int, default=1000)
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--data-dir", type=Path, default=Path("data"))
    parser.add_argument("--output-dir", type=Path, default=Path("results"))
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    stars = join(args.data_dir, "gaia", "apogee_aspgap")
    parent = join(args.data_dir, "parent", "parent_aspgap")
    tier2 = load_input(args.data_dir / "slice_tier2.npy")["source_id"]
    parent["tier2"] = np.isin(parent["source_id"], tier2)
    ratios = ratio_rows(stars, args.draws, args.seed)
    write_table(args.output_dir / "dust_labels_ratio.csv", ratios)
    write_table(
        args.output_dir / "dust_labels_shares.csv", secondary_rows(stars, parent)
    )
    metadata = run_metadata(
        {
            "dust_limits_e": DUST_LIMITS,
            "max_log_g": MAX_LOG_G,
            "training_snr": TRAINING_SNR,
            "half_way": HALF_WAY,
            "interval_percentiles": INTERVAL,
            "draws": args.draws,
            "reading": ratios[0]["reading"],
        },
        args.seed,
    )
    record = args.output_dir / "dust_labels.json"
    record.write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {record}")


if __name__ == "__main__":
    main()
