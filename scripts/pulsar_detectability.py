"""Estimate the smallest shared acceleration error detectable by pulsar timing.

Uses published constraints from Donlon et al. (2024, arXiv:2401.15808),
Donlon et al. (2025, arXiv:2501.03409), and Donlon, Widrow and Chakrabarti
(2026, arXiv:2511.15865) to quantify what pulsar timing can and cannot rule out.
"""

import argparse
import json
import math
from dataclasses import asdict
from pathlib import Path

from dualgrav.potentials import DiscHaloPotential
from dualgrav.provenance import run_metadata
from dualgrav.pulsars import (
    DONLON_2024_BINARY_SIGMAS_KMS_MYR,
    DONLON_2025_LORENTZIAN_SCATTER_KMS_MYR,
    asymmetry_uncertainty,
    inverse_variance_precision,
    minimum_detectable_error,
    minimum_detectable_error_power,
    published_pulsar_constraints,
    required_pulsars_for_target,
)
from dualgrav.units import KMS_TO_PC_PER_MYR


def compute_detectability() -> dict[str, object]:
    """Compute detectability tables across published constraints and projections."""
    constraints = published_pulsar_constraints()
    constraint_rows: list[dict[str, object]] = []
    jeans_sigmas = (0.0, 0.02, 0.05)

    for item in constraints:
        rel_stat = item.relative_sigma(include_sys=False)
        rel_total = item.relative_sigma(include_sys=True)
        mde_3sig: dict[str, float] = {}
        mde_80pow: dict[str, float] = {}
        for sj in jeans_sigmas:
            key = f"jeans_{round(100 * sj)}pct"
            mde_3sig[f"{key}_stat"] = minimum_detectable_error(rel_stat, sj, 3.0)
            mde_3sig[f"{key}_total"] = minimum_detectable_error(rel_total, sj, 3.0)
            mde_80pow[f"{key}_total"] = minimum_detectable_error_power(
                rel_total, sj, alpha=0.05, power=0.80
            )
        constraint_rows.append(
            {
                **asdict(item),
                "rel_stat": rel_stat,
                "rel_total": rel_total,
                "mde_3sigma": mde_3sig,
                "mde_80power_alpha005": mde_80pow,
            }
        )

    pot = DiscHaloPotential()
    pull_400 = float(-pot.acceleration(400.0)) / KMS_TO_PC_PER_MYR
    pull_800 = float(-pot.acceleration(800.0)) / KMS_TO_PC_PER_MYR

    prec_raw = inverse_variance_precision(DONLON_2024_BINARY_SIGMAS_KMS_MYR, 0.0)
    prec_scatter = inverse_variance_precision(
        DONLON_2024_BINARY_SIGMAS_KMS_MYR,
        DONLON_2025_LORENTZIAN_SCATTER_KMS_MYR,
    )

    binary_summary = {
        "n_binary_pulsars": len(DONLON_2024_BINARY_SIGMAS_KMS_MYR),
        "precision_no_scatter_kms_myr": prec_raw,
        "precision_with_scatter_kms_myr": prec_scatter,
        "scatter_kms_myr": DONLON_2025_LORENTZIAN_SCATTER_KMS_MYR,
        "pull_400pc_kms_myr": pull_400,
        "pull_800pc_kms_myr": pull_800,
        "frac_no_scatter_400pc": prec_raw / pull_400,
        "frac_with_scatter_400pc": prec_scatter / pull_400,
        "frac_no_scatter_800pc": prec_raw / pull_800,
        "frac_with_scatter_800pc": prec_scatter / pull_800,
    }

    asymmetry_rows: list[dict[str, float]] = []
    for z_pc, pull in ((400.0, pull_400), (800.0, pull_800)):
        for rho in (-1.0, 0.0, 1.0):
            sig = float(asymmetry_uncertainty(z_pc, rho_13=rho))
            asymmetry_rows.append(
                {
                    "z_pc": z_pc,
                    "rho_13": rho,
                    "half_asymmetry_1sigma_kms_myr": sig,
                    "half_asymmetry_1sigma_frac": sig / pull,
                    "half_asymmetry_3sigma_frac": 3.0 * sig / pull,
                }
            )

    # Anchor sample-size scaling at Donlon et al. (2025) N=48, stat=0.008/0.108.
    d25_n = 48
    d25_stat_rel = 0.008 / 0.108
    d25_sys_rel = 0.011 / 0.108
    projection_rows: list[dict[str, object]] = []
    for target in (0.05, 0.10):
        for sys_floor in (0.0, 0.01, 0.03, d25_sys_rel):
            req = required_pulsars_for_target(
                current_n=d25_n,
                current_stat_rel=d25_stat_rel,
                target_mde=target,
                sys_rel=sys_floor,
                n_sigma=3.0,
            )
            projection_rows.append(
                {
                    "target_mde_3sigma": target,
                    "sys_rel_floor": sys_floor,
                    "required_n": None if math.isinf(req) else req,
                    "reachable": not math.isinf(req),
                }
            )

    return {
        "constraints": constraint_rows,
        "binary_sample": binary_summary,
        "vertical_asymmetry": asymmetry_rows,
        "sample_size_projections": projection_rows,
    }


def _print_summary(
    constraints: list[dict[str, object]],
    asymmetry: list[dict[str, float]],
    projections: list[dict[str, object]],
) -> None:
    """Print key detectability figures."""
    print("Minimum detectable fractional shared error (σ_Jeans = 0%):")
    print(
        f"{'constraint':<26} {'N':>4} {'stat':>7} {'total':>7} "
        f"{'3σ(stat)':>9} {'3σ(tot)':>9} {'80%pow':>8}"
    )
    for row in constraints:
        mde3 = row["mde_3sigma"]
        mde80 = row["mde_80power_alpha005"]
        if not isinstance(mde3, dict) or not isinstance(mde80, dict):
            raise TypeError("Expected MDE dictionaries.")
        rel_stat = float(str(row["rel_stat"]))
        rel_total = float(str(row["rel_total"]))
        n_pulsars = int(str(row["n_pulsars"]))
        print(
            f"{row['name']!s:<26} {n_pulsars:>4d} "
            f"{100 * rel_stat:6.1f}% {100 * rel_total:6.1f}% "
            f"{100 * float(mde3['jeans_0pct_stat']):8.1f}% "
            f"{100 * float(mde3['jeans_0pct_total']):8.1f}% "
            f"{100 * float(mde80['jeans_0pct_total']):7.1f}%"
        )

    print("\nOne-sided vertical asymmetry uncertainty (ρ₁₃ = 0):")
    for asym_row in asymmetry:
        if asym_row["rho_13"] == 0.0:
            print(
                f"  z={asym_row['z_pc']:.0f} pc: "
                f"1σ={asym_row['half_asymmetry_1sigma_kms_myr']:.3f} km/s/Myr "
                f"({100 * asym_row['half_asymmetry_1sigma_frac']:.1f}% of pull, "
                f"3σ={100 * asym_row['half_asymmetry_3sigma_frac']:.1f}%)"
            )

    print("\nPulsars needed for 3σ detection (anchored at D25 N=48, stat=7.4%):")
    for proj_row in projections:
        req = proj_row["required_n"]
        label = "unreachable (sys floor)" if req is None else f"{float(str(req)):,.0f}"
        target = float(str(proj_row["target_mde_3sigma"]))
        sys_floor = float(str(proj_row["sys_rel_floor"]))
        print(f"  target={100 * target:.0f}%, sys={100 * sys_floor:.1f}%: {label}")


def main() -> None:
    """Compute pulsar shared-error detectability and save JSON output."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path("results/pulsar_detectability"),
        help="Directory for output JSON.",
    )
    args = parser.parse_args()

    result = compute_detectability()
    payload = {
        **result,
        "provenance": run_metadata(
            parameters={"anchor": "Donlon et al. (2025) N=48"},
            seed=0,
        ),
    }

    args.output_dir.mkdir(parents=True, exist_ok=True)
    out_path = args.output_dir / "pulsar_detectability.json"
    out_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    constraints = result["constraints"]
    asymmetry = result["vertical_asymmetry"]
    projections = result["sample_size_projections"]
    if (
        not isinstance(constraints, list)
        or not isinstance(asymmetry, list)
        or not isinstance(projections, list)
    ):
        raise TypeError("Expected summary lists.")
    _print_summary(constraints, asymmetry, projections)
    print(f"Wrote {out_path}")


if __name__ == "__main__":
    main()
