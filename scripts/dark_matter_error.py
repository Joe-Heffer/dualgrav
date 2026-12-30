"""Turn the Stage 1 missed errors into errors in local dark matter density.

Reads the JSON that ``stage1_training_design.py --settings held_out`` writes, or that
of ``stage1_held_out.py`` once the held-out runs are released. Both are treated in
the same way. It runs no simulation. The output says which split it came from. The
method is in docs/methods/dark-matter-error.md.
"""

import argparse
import json
import math
from dataclasses import asdict
from pathlib import Path
from typing import Any

import numpy as np
from scipy.stats import norm
from stage1_training_design import (
    ENVELOPE_CAPS,
    ENVELOPE_STARS,
    HELD_OUT_SETTINGS,
    OUTPUT_DIR,
    Records,
    _column,
    _decision_cases,
    _pair_label,
    training_file,
)

from dualgrav.calibration import (
    DECISION_STARS,
    PRIMARY_PAIR_KMS,
    agreement_probability,
    combined_error_bound,
    noisy_upper_envelope,
)
from dualgrav.halodensity import halo_density_error, visible_matter_density_error
from dualgrav.potentials import DiscHaloPotential
from dualgrav.provenance import run_metadata
from dualgrav.units import KMS_TO_PC_PER_MYR

VISIBLE_ERRORS = {"mckee_2015": 3.4, "read_2014": 4.9}
"""Standard errors of the total visible surface density in M⊙/pc², from
arXiv:1509.05334 (47.1 ± 3.4) and arXiv:1404.1938 (54.2 ± 4.9)."""
MAIN_VISIBLE_ERROR = "mckee_2015"
LEVEL = 0.95


def density_rows(
    rows: Records, height: float, n_stars: int, visible_error: float
) -> list[dict[str, float | None]]:
    """Return the density error left at each cap, for cases at one height.

    Densities are in M⊙/pc³. Every term but ``disequilibrium_max`` is a bound that
    holds for 95% of cases, or for 95% of a Gaussian.
    """
    pull = _column(rows, "true_pull_kms_myr") * KMS_TO_PC_PER_MYR
    # A pull that is too strong by a fraction e is an acceleration error of -e·pull.
    per_unit = halo_density_error(-pull, height)
    disequilibrium = _column(rows, "window_err_model9") * per_unit
    scale = math.sqrt(DECISION_STARS / n_stars)
    sampling = scale * _column(rows, "window_model9_error") * per_unit
    visible = np.full(
        len(rows),
        visible_matter_density_error(
            visible_error, height, DiscHaloPotential().scale_height
        ),
    )
    difference = _column(rows, "window_difference")
    noise = scale * _column(rows, "window_difference_error")
    envelope = noisy_upper_envelope(
        difference, noise, np.abs(disequilibrium), ENVELOPE_CAPS
    )
    zero = np.zeros(len(rows))
    out: list[dict[str, float | None]] = []
    for row in envelope:
        weight = agreement_probability(difference, noise, row.cap)
        result: dict[str, float | None] = {
            "cap": row.cap,
            "agreeing_fraction": row.agreeing_fraction,
            "disequilibrium_max": row.max_error,
        }
        for name, error, gaussian in (
            ("disequilibrium", disequilibrium, zero),
            ("sampling", zero, sampling),
            ("visible_matter", zero, visible),
            ("disequilibrium_and_sampling", disequilibrium, sampling),
            ("all_terms", disequilibrium, np.hypot(sampling, visible)),
        ):
            result[name] = (
                combined_error_bound(error, gaussian, weight, LEVEL)
                if weight.sum() > 0.0
                else None
            )
        out.append(result)
    return out


def density_tables(records: Records) -> dict[str, Any]:
    """Return the density errors by pair, stars, height and kind of disturbance.

    The cases are those of the detection rule. Heights are never pooled, because
    the same error in the pull means a different density at each.
    """
    out: dict[str, Any] = {}
    for pair in sorted({str(r["pair"]) for r in records}):
        cases = _decision_cases(records, pair)
        out[pair] = {}
        for n_stars in ENVELOPE_STARS:
            by_height: dict[str, Any] = {}
            out[pair][str(n_stars)] = by_height
            for height in sorted({str(r["height_pc"]) for r in cases}, key=float):
                here = [r for r in cases if r["height_pc"] == height]
                by_height[height] = {}
                for kind in ("all", *sorted({str(r["kind"]) for r in here})):
                    rows = [r for r in here if kind in ("all", r["kind"])]
                    by_height[height][kind] = {"n_cases": len(rows)} | {
                        source: density_rows(rows, float(height), n_stars, error)
                        for source, error in VISIBLE_ERRORS.items()
                    }
    return out


def input_reasons(source: dict[str, Any]) -> list[str]:
    """Return why a Stage 1 output may not be used. An empty list means it may."""
    parameters = source["provenance"]["parameters"]
    reasons = []
    if parameters.get("split") not in ("train", "held_out"):
        reasons.append("The file does not say which split its runs are from.")
    settings = asdict(HELD_OUT_SETTINGS)
    if any(parameters.get(name) != value for name, value in settings.items()) and (
        parameters.get("settings") != settings
    ):
        reasons.append("The runs did not use the held-out settings.")
    records = source["records"]
    if not records:
        reasons.append("The file has no records.")
    elif not all(
        "true_pull_kms_myr" in r and "window_model9_error" in r for r in records
    ):
        reasons.append(
            "The records do not hold the true pull and model 9 error. "
            "Run Stage 1 again."
        )
    return reasons


def _print_tables(tables: dict[str, Any], split: str) -> None:
    """Print the main rows for the primary pair, in 10⁻³ M⊙/pc³."""
    names = (
        "disequilibrium",
        "disequilibrium_max",
        "sampling",
        "visible_matter",
        "disequilibrium_and_sampling",
        "all_terms",
    )
    print(f"Runs: {split}. Primary pair. Errors in 10⁻³ M⊙/pc³, 95% unless max.")
    print("stars height kind cap agree " + " ".join(names))
    for stars, by_height in tables[_pair_label(PRIMARY_PAIR_KMS)].items():
        for height, by_kind in by_height.items():
            for kind, group in by_kind.items():
                for row in group[MAIN_VISIBLE_ERROR]:
                    values = " ".join(
                        "-" if row[n] is None else f"{1e3 * row[n]:.2f}" for n in names
                    )
                    print(
                        f"{stars} {height} {kind} {row['cap']:.2f} "
                        f"{row['agreeing_fraction']:.3f} {values}"
                    )


def main() -> None:
    """Convert one Stage 1 output, print the main table and write JSON output."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--input", type=Path, default=OUTPUT_DIR / training_file("held_out")
    )
    parser.add_argument(
        "--output-dir", type=Path, default=Path("results/dark_matter_error")
    )
    args = parser.parse_args()
    source = json.loads(args.input.read_text(encoding="utf-8"))
    reasons = input_reasons(source)
    if reasons:
        parser.exit(1, "Wrong input file:\n" + "\n".join(reasons) + "\n")
    split = source["provenance"]["parameters"]["split"]
    tables = density_tables(source["records"])
    potential = DiscHaloPotential()
    parameters = {
        "split": split,
        "level": LEVEL,
        "caps": ENVELOPE_CAPS,
        "stars": ENVELOPE_STARS,
        "visible_surface_density_errors": VISIBLE_ERRORS,
        "visible_scale_height_pc": potential.scale_height,
    }
    payload = {
        "split": split,
        "model_halo_density": potential.halo_density,
        "gaussian_bound_in_standard_errors": float(norm.isf((1 - LEVEL) / 2)),
        "tables": tables,
        "provenance": run_metadata(parameters=parameters, seed=None)
        | {"records_from": source["provenance"]},
    }
    args.output_dir.mkdir(parents=True, exist_ok=True)
    out_path = args.output_dir / f"dark_matter_error_{split}.json"
    out_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    _print_tables(tables, split)
    print(f"Wrote {out_path}")


if __name__ == "__main__":
    main()
