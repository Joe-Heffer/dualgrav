"""Check how pure the first-pass populations are, with APOGEE stars.

The choices were fixed first, in docs/methods/errors-and-selection.md. No cut is
changed in response.

First run what errors_table.py --real needs, and fetch_development_slice.py
--apogee. It takes a few seconds.

Usage: uv run python scripts/purity_table.py [--data-dir data] [--output-dir results]
"""

import argparse
from collections.abc import Mapping
from itertools import pairwise
from pathlib import Path

import numpy as np
from audit_counts import dust_of_cells
from errors_table import dispersion, motions
from first_pass_jeans import (
    ERROR_ARGUMENTS,
    POPULATIONS,
    VELOCITY_ARGUMENTS,
    estimate_window,
    load_tier,
    write,
)
from numpy.typing import NDArray
from select_first_pass_sample import (
    LINE,
    WINDOW_CENTRES_PC,
    WINDOW_HALF_WIDTH_PC,
    match,
)

from dualgrav.kinematics import CORRELATIONS
from dualgrav.provenance import load_input

STAR_BAD = 1 << 23
YOUNG_YEARS = 1.3e9
DUST_EDGES = (0.0, 0.04, 0.08, np.inf)
ABUNDANCE_BINS = 8
HEIGHT_BINS = 6

Stars = dict[str, NDArray]


def load(data_dir: Path, tier: str) -> Stars:
    """Read one tier with its chemistry, colour, dust and APOGEE columns.

    Stars without good APOGEE values have NaN there.
    """
    stars = load_tier(data_dir, tier)
    selected = load_input(data_dir / f"first_pass_{tier}.npz")
    rows, others = match(stars, selected)
    if rows.size != stars["l"].size:
        raise ValueError("Some stars have no chemistry")
    stars |= {name: selected[name][others] for name in ("m_h", "alpha_m")}
    gaia = load_input(data_dir / "slice_gaia.npy")
    rows, others = match(stars, gaia)
    stars["bp_rp"] = gaia["bp_rp"][others]
    clump = load_input(data_dir / f"slice_{tier}.npy")
    rows, others = match(stars, clump)
    for name in ("A_Ks", "DeltaPi1_sigma", "DeltaNu_pred", "logg"):
        stars[name] = clump[name][others].astype(float)
    apogee = load_input(data_dir / "slice_apogee.npy")
    good = (apogee["aspcapflag"] & STAR_BAD == 0) & (apogee["alpha_m"] > -9)
    apogee = apogee[good & (apogee["m_h"] > -9)]
    rows, others = match(stars, apogee)
    for name in ("m_h", "alpha_m", "logg", "teff", "fe_h", "mass", "age"):
        column = np.full(stars["l"].size, np.nan)
        values = apogee[name][others].astype(float)
        column[rows] = np.where(values > -9, values, np.nan)
        stars[f"apogee_{name}"] = column
    return stars


def leak_row(stars: Stars, inside: NDArray[np.bool_]) -> dict[str, object]:
    """Share of each AspGap population that APOGEE puts elsewhere."""
    seen = inside & np.isfinite(stars["apogee_alpha_m"])
    high, low = LINE.split(stars["apogee_m_h"], stars["apogee_alpha_m"])
    truth = {"high_alpha": high, "low_alpha": low}
    row: dict[str, object] = {}
    for name, other in zip(POPULATIONS, reversed(POPULATIONS), strict=True):
        member = seen & stars[name]
        n = int(member.sum())
        wrong = int((member & truth[other]).sum())
        share = wrong / n if n else np.nan
        row |= {
            f"{name}_stars": n,
            f"{name}_in_other": wrong,
            f"{name}_in_other_share": f"{share:.4f}",
            # Adding one star of each kind keeps the error above zero.
            f"{name}_share_error": (
                f"{np.sqrt((wrong + 1) * (n - wrong + 1) / (n + 2) ** 3):.4f}"
            ),
            f"{name}_in_gap": int((member & ~high & ~low).sum()),
        }
    return row


def leak_rows(stars: Stars, tier: str) -> list[dict[str, object]]:
    """Leakage by height window, by distance from the plane and by dust."""
    z = motions(stars)["z"]
    # As in the count audit, a star's own dust is not used.
    dust = dust_of_cells(
        stars | {"a_ks": stars["A_Ks"], "l_deg": stars["l"], "height_pc": z}
    )
    groups = {"all": np.ones(z.size, bool)}
    for height in WINDOW_CENTRES_PC:
        groups[f"window {height:+.0f} pc"] = np.abs(z - height) < WINDOW_HALF_WIDTH_PC
    for low, high in ((200, 400), (400, 600), (600, 800), (800, 1200)):
        groups[f"|z| {low} to {high} pc"] = (np.abs(z) >= low) & (np.abs(z) < high)
    for low_dust, high_dust in pairwise(DUST_EDGES):
        dusty = (dust >= low_dust) & (dust < high_dust)
        groups[f"A_Ks {low_dust} to {high_dust}"] = dusty
    return [
        {"tier": tier, "group": name} | leak_row(stars, inside)
        for name, inside in groups.items()
    ]


def is_clump(stars: Stars) -> NDArray[np.bool_]:
    """Red clump by the APOGEE gravity limits of Bovy et al. (2014), eqs 2 and 3."""
    reference = -382.5 * stars["apogee_fe_h"] + 4607
    upper = 0.0018 * (stars["apogee_teff"] - reference) + 2.5
    return (stars["apogee_logg"] >= 1.8) & (stars["apogee_logg"] <= upper)


def summary(stars: Stars, member: NDArray[np.bool_]) -> dict[str, object]:
    """Typical properties of some stars."""
    row: dict[str, object] = {"stars": int(member.sum())}
    for name in ("m_h", "alpha_m", "bp_rp", "A_Ks", "DeltaNu_pred", "DeltaPi1_sigma"):
        row[f"median_{name}"] = f"{np.median(stars[name][member]):.3f}"
    logg = member & np.isfinite(stars["apogee_logg"] * stars["apogee_fe_h"])
    row["with_apogee"] = int(logg.sum())
    row["clump_share"] = f"{is_clump(stars)[logg].mean():.3f}"
    aged = member & (stars["apogee_age"] > 0)
    age = stars["apogee_age"][aged]
    young = (age < YOUNG_YEARS).mean()
    return row | {
        "with_age": age.size,
        "median_age_gyr": f"{np.median(age) / 1e9:.2f}",
        "young_share": f"{young:.4f}",
        "young_share_error": f"{np.sqrt(young * (1 - young) / age.size):.4f}",
        "median_mass": f"{np.nanmedian(stars['apogee_mass'][aged]):.2f}",
    }


def cells(
    stars: Stars, z: NDArray[np.float64], reference: NDArray[np.bool_]
) -> NDArray:
    """Number each star's cell in [M/H], [α/M] and height.

    The edges split the reference stars evenly.
    """
    index = np.zeros(z.size, dtype=int)
    for values, bins in (
        (stars["m_h"], ABUNDANCE_BINS),
        (stars["alpha_m"], ABUNDANCE_BINS),
        (z, HEIGHT_BINS),
    ):
        edges = np.quantile(values[reference], np.linspace(0, 1, bins + 1)[1:-1])
        index = index * bins + np.searchsorted(edges, values)
    return index


def weighted_sigma(
    v: NDArray[np.float64], noise: NDArray[np.float64], weight: NDArray[np.float64]
) -> tuple[float, float]:
    """Dispersion of weighted stars about their mean, and its error."""
    mean = np.average(v, weights=weight)
    squares = (v - mean) ** 2 - noise
    variance = np.average(squares, weights=weight)
    error = np.sqrt(((weight * (squares - variance)) ** 2).sum()) / weight.sum()
    return float(np.sqrt(variance)), float(error / (2 * np.sqrt(variance)))


def pull(stars: Mapping[str, NDArray], member: NDArray[np.bool_], height: float) -> str:
    """Pull towards the plane, with its error."""
    names = ("l", "b", *VELOCITY_ARGUMENTS, "radial_velocity")
    chosen = {
        name: stars[name][member] for name in (*names, *ERROR_ARGUMENTS, *CORRELATIONS)
    }
    value, error = estimate_window(chosen, height, True)
    return f"{-np.sign(height) * value:.3f} +/- {error:.3f}"


def tier_rows(stars: Stars, tier1_ids: NDArray[np.int64]) -> list[dict[str, object]]:
    """Compare low-α stars in Tier 1 with those only in Tier 2."""
    motion = motions(stars)
    z, v = motion["z"], motion["v"]
    in_tier1 = np.isin(stars["source_id"], tier1_ids)
    rows = []
    for height in WINDOW_CENTRES_PC:
        window = stars["low_alpha"] & (np.abs(z - height) < WINDOW_HALF_WIDTH_PC)
        first, second = window & in_tier1, window & ~in_tier1
        cell = cells(stars, z, first)
        size = ABUNDANCE_BINS**2 * HEIGHT_BINS
        wanted = np.bincount(cell[first], minlength=size) / first.sum()
        present = np.bincount(cell[second], minlength=size) / second.sum()
        ratio = np.divide(wanted, present, out=np.zeros(size), where=present > 0)
        # Tier 1 stars in cells that Tier 2-only stars do not reach are left out.
        shared = first & (present[cell] > 0)
        one = weighted_sigma(v[shared], motion["noise"][shared], np.ones(shared.sum()))
        weights = ratio[cell[second]]
        two = weighted_sigma(v[second], motion["noise"][second], weights)
        gap = (one[0] - two[0]) / np.hypot(one[1], two[1])
        for name, member in {"Tier 1": first, "Tier 2 only": second}.items():
            sigma = dispersion(motion, member, height)
            matched = one if name == "Tier 1" else two
            rows.append(
                {
                    "height_pc": height,
                    "group": name,
                    "sigma_kms": f"{sigma.value:.2f}",
                    "sigma_error": f"{sigma.error:.2f}",
                    "matched_sigma_kms": f"{matched[0]:.2f}",
                    "matched_sigma_error": f"{matched[1]:.2f}",
                    "matched_gap_in_errors": f"{gap:.2f}",
                    "tier1_share_matched": f"{shared.sum() / first.sum():.3f}",
                    "pull": pull(stars, member, height),
                }
                | summary(stars, member)
            )
    return rows


def height_rows(stars: Stars, tier: str) -> list[dict[str, object]]:
    """Age, mass and star type of each population by distance from the plane."""
    z = np.abs(motions(stars)["z"])
    return [
        {"tier": tier, "population": name, "height_from_pc": low, "height_to_pc": high}
        | summary(stars, stars[name] & (z >= low) & (z < high))
        for name in POPULATIONS
        for low, high in ((200, 600), (600, 1200))
    ]


def main() -> None:
    """Write every table."""
    parser = argparse.ArgumentParser(description="Check the purity of the sample.")
    parser.add_argument("--data-dir", type=Path, default=Path("data"))
    parser.add_argument("--output-dir", type=Path, default=Path("results"))
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    tiers = {tier: load(args.data_dir, tier) for tier in ("tier2", "tier1")}
    tables = {
        "leakage": [row for t, stars in tiers.items() for row in leak_rows(stars, t)],
        "heights": [row for t, stars in tiers.items() for row in height_rows(stars, t)],
        "tiers": tier_rows(tiers["tier2"], tiers["tier1"]["source_id"]),
    }
    parameters: dict[str, object] = {
        "young_years": YOUNG_YEARS,
        "dust_edges": [str(edge) for edge in DUST_EDGES],
        "abundance_bins": ABUNDANCE_BINS,
        "height_bins": HEIGHT_BINS,
        "window_centres_pc": WINDOW_CENTRES_PC,
        "window_half_width_pc": WINDOW_HALF_WIDTH_PC,
    }
    for name, rows in tables.items():
        write(args.output_dir / f"purity_{name}.csv", rows, parameters, None)


if __name__ == "__main__":
    main()
