"""Reproduce the published cold and hot force curves of Li and Widrow (2021).

Uses the Kuijken-Gilmore parameterisation from Tables 2 and 3 of Li and Widrow
(2021, arXiv:2101.07080) to evaluate F_z(z) and midplane density ρ₀, with both
uncorrelated uncertainty propagation and a worst-case correlation envelope
(parameter covariances are not published in the paper).
"""

import argparse
import json
import math
from dataclasses import asdict, dataclass
from pathlib import Path

import numpy as np

from dualgrav.potentials import KuijkenGilmorePotential
from dualgrav.provenance import run_metadata
from dualgrav.units import KMS_TO_PC_PER_MYR, G

DEFAULT_HEIGHTS_PC: tuple[float, ...] = (
    100.0,
    200.0,
    300.0,
    400.0,
    500.0,
    600.0,
    800.0,
    1000.0,
    1200.0,
    1500.0,
)

# Conversion from pc/Myr² to (km/s)²/kpc:
# 1 (km/s)²/kpc = KMS_TO_PC_PER_MYR² / 1000 pc/Myr².
KMS2_PER_KPC_TO_PC_PER_MYR2 = KMS_TO_PC_PER_MYR**2 / 1000.0
PC_PER_MYR2_TO_KMS_PER_MYR = 1.0 / KMS_TO_PC_PER_MYR

# Oort constants quoted in Li and Widrow (2021) for Eq. (15), in km/s/kpc.
OORT_A_KMS_KPC = 15.45
OORT_A_ERR = 0.34
OORT_B_KMS_KPC = -12.27
OORT_B_ERR = 0.40


@dataclass(frozen=True)
class FitParameters:
    """Published Kuijken-Gilmore fit parameters with asymmetric 1σ errors."""

    label: str
    omega1: float
    omega1_plus: float
    omega1_minus: float
    scale_height_kpc: float
    scale_height_plus: float
    scale_height_minus: float
    omega2: float
    omega2_plus: float
    omega2_minus: float
    sigma_z_kms: float
    ln_alpha: float

    def potential(self) -> KuijkenGilmorePotential:
        """Build the matching Kuijken-Gilmore potential at the central values."""
        return KuijkenGilmorePotential.from_frequencies(
            omega1_kms_kpc=self.omega1,
            scale_height_pc=self.scale_height_kpc * 1000.0,
            omega2_kms_kpc=self.omega2,
        )


TABLE2_FULL = FitParameters(
    label="full",
    omega1=52.8,
    omega1_plus=1.4,
    omega1_minus=1.3,
    scale_height_kpc=0.36,
    scale_height_plus=0.07,
    scale_height_minus=0.06,
    omega2=31.4,
    omega2_plus=2.5,
    omega2_minus=3.4,
    sigma_z_kms=12.8,
    ln_alpha=0.97,
)

TABLE3_COLD = FitParameters(
    label="cold",
    omega1=61.7,
    omega1_plus=4.3,
    omega1_minus=3.4,
    scale_height_kpc=0.17,
    scale_height_plus=0.04,
    scale_height_minus=0.04,
    omega2=35.8,
    omega2_plus=1.5,
    omega2_minus=1.8,
    sigma_z_kms=12.0,
    ln_alpha=1.23,
)

TABLE3_HOT = FitParameters(
    label="hot",
    omega1=53.3,
    omega1_plus=2.0,
    omega1_minus=3.0,
    scale_height_kpc=0.70,
    scale_height_plus=0.09,
    scale_height_minus=0.11,
    omega2=17.1,
    omega2_plus=8.5,
    omega2_minus=9.4,
    sigma_z_kms=15.1,
    ln_alpha=0.90,
)


def force_kms2_kpc(
    omega1: float,
    scale_height_kpc: float,
    omega2: float,
    z_kpc: float,
) -> float:
    """Evaluate Li and Widrow (2021) Eq. (14) F_z(z) in (km/s)²/kpc."""
    disc = omega1**2 / math.hypot(1.0, z_kpc / scale_height_kpc)
    return (disc + omega2**2) * z_kpc


def midplane_density_msun_pc3(
    omega1: float,
    omega2: float,
    oort_a: float = OORT_A_KMS_KPC,
    oort_b: float = OORT_B_KMS_KPC,
) -> float:
    """Evaluate Li and Widrow (2021) Eq. (15) midplane density in M⊙/pc³."""
    freq_to_myr = KMS_TO_PC_PER_MYR / 1000.0
    rhs = (omega1**2 + omega2**2 + 2.0 * (oort_b**2 - oort_a**2)) * freq_to_myr**2
    return rhs / (4.0 * math.pi * G)


def _force_jacobian(params: FitParameters, z_kpc: float) -> tuple[float, float, float]:
    """Return analytic partial derivatives (∂F/∂ω₁, ∂F/∂D, ∂F/∂ω₂)."""
    d = params.scale_height_kpc
    r = math.hypot(1.0, z_kpc / d)
    df_dw1 = 2.0 * params.omega1 * z_kpc / r
    df_dd = params.omega1**2 * z_kpc**3 / (d**3 * r**3)
    df_dw2 = 2.0 * params.omega2 * z_kpc
    return df_dw1, df_dd, df_dw2


def _force_uncertainties(
    params: FitParameters,
    z_kpc: float,
    rng: np.random.Generator,
    n_samples: int,
) -> tuple[float, float, float]:
    """Return (mc_sigma, uncorr_linear_sigma, worst_case_envelope_sigma)."""
    s_w1 = 0.5 * (params.omega1_plus + params.omega1_minus)
    s_d = 0.5 * (params.scale_height_plus + params.scale_height_minus)
    s_w2 = 0.5 * (params.omega2_plus + params.omega2_minus)
    df_dw1, df_dd, df_dw2 = _force_jacobian(params, z_kpc)

    uncorr = math.sqrt((df_dw1 * s_w1) ** 2 + (df_dd * s_d) ** 2 + (df_dw2 * s_w2) ** 2)
    envelope = abs(df_dw1) * s_w1 + abs(df_dd) * s_d + abs(df_dw2) * s_w2

    z1 = rng.standard_normal(n_samples)
    z2 = rng.standard_normal(n_samples)
    z3 = rng.standard_normal(n_samples)
    w1 = np.maximum(
        params.omega1
        + np.where(z1 >= 0.0, params.omega1_plus, params.omega1_minus) * z1,
        0.0,
    )
    dd = np.maximum(
        params.scale_height_kpc
        + np.where(z2 >= 0.0, params.scale_height_plus, params.scale_height_minus) * z2,
        1e-4,
    )
    w2 = np.maximum(
        params.omega2
        + np.where(z3 >= 0.0, params.omega2_plus, params.omega2_minus) * z3,
        0.0,
    )
    vals = (w1**2 / np.hypot(1.0, z_kpc / dd) + w2**2) * z_kpc
    return float(np.std(vals, ddof=1)), uncorr, envelope


def compute_force_table(
    heights_pc: tuple[float, ...] = DEFAULT_HEIGHTS_PC,
    seed: int = 2021,
    n_samples: int = 20000,
) -> dict[str, object]:
    """Compute Li and Widrow (2021) force curves and cold-hot differences."""
    rng = np.random.default_rng(seed)
    rows: list[dict[str, float]] = []

    full_pot = TABLE2_FULL.potential()
    cold_pot = TABLE3_COLD.potential()
    hot_pot = TABLE3_HOT.potential()

    for z_pc in heights_pc:
        z_kpc = z_pc / 1000.0
        f_full = float(-full_pot.acceleration(z_pc)) / KMS2_PER_KPC_TO_PC_PER_MYR2
        f_cold = float(-cold_pot.acceleration(z_pc)) / KMS2_PER_KPC_TO_PC_PER_MYR2
        f_hot = float(-hot_pot.acceleration(z_pc)) / KMS2_PER_KPC_TO_PC_PER_MYR2

        mc_full, lin_full, env_full = _force_uncertainties(
            TABLE2_FULL, z_kpc, rng, n_samples
        )
        mc_cold, lin_cold, env_cold = _force_uncertainties(
            TABLE3_COLD, z_kpc, rng, n_samples
        )
        mc_hot, lin_hot, env_hot = _force_uncertainties(
            TABLE3_HOT, z_kpc, rng, n_samples
        )

        diff = f_cold - f_hot
        mean_ch = 0.5 * (f_cold + f_hot)
        conv_kms_myr = KMS2_PER_KPC_TO_PC_PER_MYR2 * PC_PER_MYR2_TO_KMS_PER_MYR

        rows.append(
            {
                "z_pc": z_pc,
                "full_kms2_kpc": f_full,
                "full_sigma_mc": mc_full,
                "full_sigma_lin": lin_full,
                "full_sigma_env": env_full,
                "cold_kms2_kpc": f_cold,
                "cold_sigma_mc": mc_cold,
                "cold_sigma_lin": lin_cold,
                "cold_sigma_env": env_cold,
                "hot_kms2_kpc": f_hot,
                "hot_sigma_mc": mc_hot,
                "hot_sigma_lin": lin_hot,
                "hot_sigma_env": env_hot,
                "diff_kms2_kpc": diff,
                "diff_kms_myr": diff * conv_kms_myr,
                "diff_frac_over_hot": diff / f_hot,
                "diff_frac_over_mean": diff / mean_ch,
                "diff_sigma_uncorr": math.hypot(lin_cold, lin_hot),
                "diff_sigma_env": env_cold + env_hot,
                "cold_kms_myr": f_cold * conv_kms_myr,
                "hot_kms_myr": f_hot * conv_kms_myr,
            }
        )

    densities = {
        fit.label: midplane_density_msun_pc3(fit.omega1, fit.omega2)
        for fit in (TABLE2_FULL, TABLE3_COLD, TABLE3_HOT)
    }

    return {
        "parameters": {
            "table2_full": asdict(TABLE2_FULL),
            "table3_cold": asdict(TABLE3_COLD),
            "table3_hot": asdict(TABLE3_HOT),
            "oort_a_kms_kpc": OORT_A_KMS_KPC,
            "oort_b_kms_kpc": OORT_B_KMS_KPC,
            "n_samples": n_samples,
        },
        "midplane_density_msun_pc3": densities,
        "published_checks": {
            "table2_fz_500pc_published": 1294.0,
            "table2_fz_1000pc_published": 1914.0,
            "table2_fz_1500pc_published": 2438.0,
            "table2_rho0_published": 0.067,
        },
        "rows": rows,
    }


def _print_summary(
    densities: dict[str, float],
    rows: list[dict[str, float]],
) -> None:
    """Print a readable table of the reproduced force curves."""
    print(
        "Midplane densities (M_sun/pc^3): "
        f"full={densities['full']:.4f}, "
        f"cold={densities['cold']:.4f}, "
        f"hot={densities['hot']:.4f}"
    )
    print(
        f"{'z(pc)':>6} {'full':>8} {'cold':>8} {'hot':>8} "
        f"{'diff/hot':>9} {'diff(km/s/Myr)':>15} {'uncorr±':>8} {'env±':>8}"
    )
    for row in rows:
        print(
            f"{row['z_pc']:6.0f} {row['full_kms2_kpc']:8.1f} "
            f"{row['cold_kms2_kpc']:8.1f} {row['hot_kms2_kpc']:8.1f} "
            f"{100.0 * row['diff_frac_over_hot']:8.1f}% "
            f"{row['diff_kms_myr']:15.3f} "
            f"{row['diff_sigma_uncorr']:8.1f} {row['diff_sigma_env']:8.1f}"
        )


def main() -> None:
    """Run the Li and Widrow (2021) force check and save JSON output."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path("results/li_widrow_force_check"),
        help="Directory for output JSON.",
    )
    parser.add_argument(
        "--seed",
        type=int,
        default=2021,
        help="Random seed for uncorrelated Monte Carlo propagation.",
    )
    parser.add_argument(
        "--n-samples",
        type=int,
        default=20000,
        help="Number of Monte Carlo draws per height and fit.",
    )
    args = parser.parse_args()

    result = compute_force_table(seed=args.seed, n_samples=args.n_samples)
    payload = {
        **result,
        "provenance": run_metadata(
            parameters={
                "heights_pc": list(DEFAULT_HEIGHTS_PC),
                "n_samples": args.n_samples,
            },
            seed=args.seed,
        ),
    }

    args.output_dir.mkdir(parents=True, exist_ok=True)
    out_path = args.output_dir / "li_widrow_force_check.json"
    out_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    densities = result["midplane_density_msun_pc3"]
    rows = result["rows"]
    if not isinstance(densities, dict) or not isinstance(rows, list):
        raise TypeError("Expected density dict and rows list.")
    _print_summary(densities, rows)
    print(f"Wrote {out_path}")


if __name__ == "__main__":
    main()
