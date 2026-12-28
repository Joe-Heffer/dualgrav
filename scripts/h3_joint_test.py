"""Evaluate five candidate H3 disturbance classes with the joint uniqueness test.

Tests classes C1 (shared contour), C2 (parity), C3a (per-population Hermite),
C3b (shared-parameter linearised kick/SVD response subspace, the adopted H3 class),
and C4 (local tangent space of a nonlinear winding spiral) on 1D two-population
snapshots in a fixed DiscHaloPotential and a self-gravitating disc.
"""

import argparse
import json
from dataclasses import asdict
from pathlib import Path

import numpy as np
from numpy.typing import NDArray

from dualgrav.disturbances import (
    Kick,
    breathing_kick,
    mixed_kick,
    no_kick,
    uniform_kick,
)
from dualgrav.dynamics import leapfrog, trace_back_changing
from dualgrav.jointtest import (
    AbsorptionResult,
    false_acceleration_absorption,
    false_acceleration_vector,
    hermite_rate_basis,
    largest_combined_absorption,
    parity_split,
    svd_rate_basis,
)
from dualgrav.populations import COLD_SIGMA_KMS, HOT_SIGMA_KMS, isothermal
from dualgrav.potentials import DiscHaloPotential, Potential
from dualgrav.provenance import run_metadata
from dualgrav.selfgravity import (
    SelfGravitatingDisc,
    Table,
    evolve,
)
from dualgrav.units import KMS_TO_PC_PER_MYR


def _snapshot_2d(
    sigma_kms: float,
    kick: Kick,
    potential: Potential,
    z_grid: NDArray[np.float64],
    v_grid: NDArray[np.float64],
    t_myr: float,
    dt_myr: float = 0.5,
) -> NDArray[np.float64]:
    """Evaluate a 2D phase-space density f(z, v, t) in a fixed potential."""
    zz, vv = np.meshgrid(z_grid, v_grid, indexing="ij")
    if t_myr == 0.0:
        return isothermal(zz, vv - kick(zz), sigma_kms, potential)
    n_steps = max(1, round(t_myr / dt_myr))
    step_dt = t_myr / n_steps
    z0, v0 = leapfrog(zz, vv, potential, -step_dt, n_steps)
    return isothermal(z0, v0 - kick(z0), sigma_kms, potential)


def _response_rate(
    sigmas_kms: tuple[float, ...],
    kick: Kick,
    potential: Potential,
    z_grid: NDArray[np.float64],
    v_grid: NDArray[np.float64],
    t_myr: float,
    delta_t: float = 2.0,
) -> NDArray[np.float64]:
    """Estimate (∂_t f₁, …, ∂_t f_K) at time t using central differences."""
    t_lo = max(0.0, t_myr - delta_t / 2.0)
    t_hi = t_lo + delta_t
    rates = []
    for sig in sigmas_kms:
        f_hi = _snapshot_2d(sig, kick, potential, z_grid, v_grid, t_hi)
        f_lo = _snapshot_2d(sig, kick, potential, z_grid, v_grid, t_lo)
        rates.append((f_hi - f_lo) / (t_hi - t_lo))
    return np.stack(rates, axis=0)


def _evaluate_parity(
    steady_f: list[NDArray[np.float64]],
    v_grid: NDArray[np.float64],
    b_profiles: dict[str, NDArray[np.float64]],
) -> dict[str, dict[str, float]]:
    """Test C2 parity split against midplane-odd and constant false accelerations."""
    out: dict[str, dict[str, float]] = {}
    for label, b_z in b_profiles.items():
        target = false_acceleration_vector(steady_f, v_grid, b_z)
        even, odd = parity_split(target)
        res_even = false_acceleration_absorption(target, [even])
        res_odd = false_acceleration_absorption(target, [odd])
        out[label] = {
            "even_class_absorption": res_even.absorption_fraction,
            "odd_class_absorption": res_odd.absorption_fraction,
        }
    return out


def _evaluate_hermite(
    steady_f: list[NDArray[np.float64]],
    z_grid: NDArray[np.float64],
    v_grid: NDArray[np.float64],
    sigmas_kms: tuple[float, ...],
    b_z: NDArray[np.float64],
) -> dict[str, dict[str, float]]:
    """Test C3a Hermite bases with and without order n = 1."""
    sigmas_pc_myr = [s * KMS_TO_PC_PER_MYR for s in sigmas_kms]
    target = false_acceleration_vector(steady_f, v_grid, b_z)
    configs = {
        "n1_included_free": ([1, 2, 3], [0, 1], False),
        "n1_included_shared": ([1, 2, 3], [0, 1], True),
        "n_ge_2_free": ([2, 3, 4], [0, 1], False),
    }
    results: dict[str, dict[str, float]] = {}
    for name, (orders, z_powers, shared) in configs.items():
        basis = hermite_rate_basis(
            steady_f, v_grid, sigmas_pc_myr, orders, z_powers, z_grid, shared=shared
        )
        res = false_acceleration_absorption(target, basis)
        results[name] = {
            "absorption_fraction": res.absorption_fraction,
            "subspace_dim": float(res.subspace_dim),
            "effective_rank": float(res.effective_rank),
            "angle_deg": res.minimum_principal_angle_deg,
        }
    return results


def _evaluate_c3b_svd(
    steady_f: list[NDArray[np.float64]],
    v_grid: NDArray[np.float64],
    rate_samples: list[NDArray[np.float64]],
    b_profiles: dict[str, NDArray[np.float64]],
    mode_counts: tuple[int, ...],
) -> list[dict[str, object]]:
    """Evaluate shared-parameter SVD response subspace for 1 vs 2 populations."""
    rows: list[dict[str, object]] = []
    for pop_label, pop_slice in (
        ("cold_only", slice(0, 1)),
        ("cold_plus_hot", slice(0, 2)),
    ):
        sliced_samples = [s[pop_slice] for s in rate_samples]
        modes, svals = svd_rate_basis(sliced_samples)
        for b_label, b_z in b_profiles.items():
            target = false_acceleration_vector(steady_f[pop_slice], v_grid, b_z)
            for m in mode_counts:
                if m > len(modes):
                    continue
                res: AbsorptionResult = false_acceleration_absorption(target, modes[:m])
                rows.append(
                    {
                        "populations": pop_label,
                        "false_accel": b_label,
                        "modes": m,
                        "top_sv_ratio": float(svals[m - 1] / svals[0]),
                        **asdict(res),
                    }
                )
    return rows


def _evaluate_c3b_combined(
    steady_f: list[NDArray[np.float64]],
    v_grid: NDArray[np.float64],
    rate_samples: list[NDArray[np.float64]],
    b_profiles: dict[str, NDArray[np.float64]],
    mode_counts: tuple[int, ...],
) -> list[dict[str, object]]:
    """Find the largest C3b absorption over any combination of the profiles.

    Reports unweighted L² and Poisson 1/f weighting. The modes are recomputed
    for each weighting. Cells below 1e-12 of the peak density get zero weight.
    """
    rows: list[dict[str, object]] = []
    f_stack = np.stack(steady_f, axis=0)
    occupied = f_stack > 1e-12 * f_stack.max()
    poisson = np.zeros_like(f_stack)
    poisson[occupied] = 1.0 / f_stack[occupied]
    for weight_label, weights in (
        ("unweighted", np.ones_like(f_stack)),
        ("poisson", poisson),
    ):
        for pop_label, pops in (
            ("cold_only", slice(0, 1)),
            ("cold_plus_hot", slice(0, 2)),
        ):
            w = weights[pops]
            modes, _ = svd_rate_basis([s[pops] for s in rate_samples], weights=w)
            targets = {
                label: false_acceleration_vector(steady_f[pops], v_grid, b_z)
                for label, b_z in b_profiles.items()
            }
            for m in mode_counts:
                if m > len(modes):
                    continue
                alone = {
                    label: false_acceleration_absorption(
                        target, modes[:m], weights=w
                    ).absorption_fraction
                    for label, target in targets.items()
                }
                rows.append(
                    {
                        "weighting": weight_label,
                        "populations": pop_label,
                        "modes": m,
                        "absorption_alone": alone,
                        "largest_combined_absorption": largest_combined_absorption(
                            list(targets.values()), modes[:m], weights=w
                        ),
                    }
                )
    return rows


def _evaluate_self_gravity_c3b(
    z_grid: NDArray[np.float64],
    v_grid: NDArray[np.float64],
    sigmas_kms: tuple[float, float],
    b_z: NDArray[np.float64],
) -> list[dict[str, object]]:
    """Check C3b absorption on self-gravitating breathing and mixed snapshots."""
    disc = SelfGravitatingDisc(sigmas_kms=sigmas_kms, surface_densities=(35.0, 18.0))
    table = Table(z_max=4000.0, n_z=801)
    eq = disc.equilibrium(table)
    steady_f = [
        isothermal(*np.meshgrid(z_grid, v_grid, indexing="ij"), s, eq)
        for s in sigmas_kms
    ]

    sample_times = (100.0, 200.0, 300.0)
    kicks = (breathing_kick(2.0), mixed_kick(2.0))
    dt = 1.0
    delta_t = 4.0
    rates: list[NDArray[np.float64]] = []
    zz, vv = np.meshgrid(z_grid, v_grid, indexing="ij")

    for kick in kicks:
        hist = evolve(disc, kick, dt=dt, n_steps=304, table=table, n_particles=40_000)
        for t_myr in sample_times:
            step_lo = round((t_myr - delta_t / 2.0) / dt)
            step_hi = round((t_myr + delta_t / 2.0) / dt)
            z_lo, v_lo = trace_back_changing(zz, vv, hist.acceleration, dt, step_lo)
            z_hi, v_hi = trace_back_changing(zz, vv, hist.acceleration, dt, step_hi)
            pair = []
            for s in sigmas_kms:
                f_lo = isothermal(z_lo, v_lo - kick(z_lo), s, eq)
                f_hi = isothermal(z_hi, v_hi - kick(z_hi), s, eq)
                pair.append((f_hi - f_lo) / delta_t)
            rates.append(np.stack(pair, axis=0))

    return _evaluate_c3b_svd(
        steady_f, v_grid, rates, {"linear_halo": b_z}, mode_counts=(1, 2, 4, 6)
    )


def run_analysis(quick: bool = False) -> dict[str, object]:
    """Run all five H3 disturbance class evaluations."""
    pot = DiscHaloPotential()
    sigmas = (COLD_SIGMA_KMS, HOT_SIGMA_KMS)
    n_z = 21 if quick else 33
    n_v = 81 if quick else 121
    z_grid = np.linspace(-800.0, 800.0, n_z)
    v_grid = np.linspace(-130.0, 130.0, n_v)
    steady_f = [_snapshot_2d(s, no_kick, pot, z_grid, v_grid, 0.0) for s in sigmas]

    b_linear = z_grid / 800.0
    b_disc = np.tanh(z_grid / pot.scale_height)
    b_const = np.ones_like(z_grid)
    b_profiles = {
        "linear_halo": b_linear,
        "tanh_disc": b_disc,
        "constant_bend": b_const,
    }

    # C1: shared-contour check (Theorem 2).
    target_lin = false_acceleration_vector(steady_f, v_grid, b_linear)
    c1_basis = [false_acceleration_vector(steady_f, v_grid, b_linear)]
    c1_res = false_acceleration_absorption(target_lin, c1_basis)

    # C2: parity split.
    c2_parity = _evaluate_parity(steady_f, v_grid, b_profiles)

    # C3a: per-population and shared Hermite bases.
    c3a_hermite = _evaluate_hermite(steady_f, z_grid, v_grid, sigmas, b_linear)

    # C3b: shared-parameter linearised kick responses across ages.
    times = (
        (100.0, 200.0, 400.0) if quick else (100.0, 150.0, 200.0, 300.0, 400.0, 600.0)
    )
    kicks = (
        (breathing_kick(1.0), mixed_kick(1.0))
        if quick
        else (
            breathing_kick(1.0),
            mixed_kick(1.0),
            uniform_kick(1.0),
        )
    )
    rate_samples = [
        _response_rate(sigmas, kick, pot, z_grid, v_grid, t_myr)
        for kick in kicks
        for t_myr in times
    ]
    c3b_fixed = _evaluate_c3b_svd(
        steady_f,
        v_grid,
        rate_samples,
        {"linear_halo": b_linear, "tanh_disc": b_disc},
        mode_counts=(1, 2, 4, 8, 12),
    )
    # Change in tanh(z/h) for a small change in h, up to a constant factor.
    x = z_grid / pot.scale_height
    c3b_combined = _evaluate_c3b_combined(
        steady_f,
        v_grid,
        rate_samples,
        {
            "linear_halo": b_linear,
            "tanh_disc": b_disc,
            "scale_height": x / np.cosh(x) ** 2,
        },
        mode_counts=(1, 2, 4, 8, 12),
    )
    c3b_sg = (
        [] if quick else _evaluate_self_gravity_c3b(z_grid, v_grid, sigmas, b_linear)
    )

    # C4: illustrative local tangent space for nonlinear age variation at t=200 Myr.
    t0 = 200.0
    dt_age = 5.0
    kick_b = breathing_kick(2.0)
    r_lo = _response_rate(sigmas, kick_b, pot, z_grid, v_grid, t0 - dt_age)
    r_mid = _response_rate(sigmas, kick_b, pot, z_grid, v_grid, t0)
    r_hi = _response_rate(sigmas, kick_b, pot, z_grid, v_grid, t0 + dt_age)
    c4_tangent = [r_mid, (r_hi - r_lo) / (2.0 * dt_age)]
    c4_res = false_acceleration_absorption(target_lin, c4_tangent)

    return {
        "grid": {"n_z": n_z, "n_v": n_v, "z_max_pc": 800.0, "v_max_pc_myr": 130.0},
        "sigmas_kms": list(sigmas),
        "c1_shared_contour": asdict(c1_res),
        "c2_parity": c2_parity,
        "c3a_hermite": c3a_hermite,
        "c3b_fixed_potential": c3b_fixed,
        "c3b_combined": c3b_combined,
        "c3b_self_gravity": c3b_sg,
        "c4_nonlinear_local_tangent": asdict(c4_res),
    }


def _print_summary(result: dict[str, object]) -> None:
    """Print concise summary tables for each candidate H3 class."""
    c1 = result["c1_shared_contour"]
    c4 = result["c4_nonlinear_local_tangent"]
    c2 = result["c2_parity"]
    c3a = result["c3a_hermite"]
    c3b = result["c3b_fixed_potential"]
    if (
        not isinstance(c1, dict)
        or not isinstance(c4, dict)
        or not isinstance(c2, dict)
        or not isinstance(c3a, dict)
        or not isinstance(c3b, list)
    ):
        raise TypeError("Unexpected result structure.")

    print(
        f"C1 shared-contour absorption: {100 * float(c1['absorption_fraction']):.2f}%"
    )
    print("\nC2 parity split absorption:")
    for label, vals in c2.items():
        print(
            f"  {label:<14} even_class={100 * vals['even_class_absorption']:6.2f}% "
            f"odd_class={100 * vals['odd_class_absorption']:6.2f}%"
        )

    print("\nC3a Hermite basis absorption (b(z) ∝ z):")
    for label, vals in c3a.items():
        print(
            f"  {label:<20} dim={int(vals['subspace_dim']):2d} "
            f"abs={100 * vals['absorption_fraction']:6.2f}% "
            f"angle={vals['angle_deg']:5.2f}°"
        )

    print("\nC3b fixed-potential SVD absorption (b(z) ∝ z):")
    print(f"{'populations':<14} {'M':>3} {'absorption':>11} {'angle':>8}")
    for row in c3b:
        if row["false_accel"] == "linear_halo":
            print(
                f"{row['populations']:<14} {row['modes']:>3d} "
                f"{100 * row['absorption_fraction']:10.2f}% "
                f"{row['minimum_principal_angle_deg']:7.2f}°"
            )

    combined = result["c3b_combined"]
    if not isinstance(combined, list):
        raise TypeError("Unexpected result structure.")
    print("\nC3b largest absorption, each profile alone and any combination:")
    print(
        f"{'weighting':<11} {'populations':<14} {'M':>3} {'alone':>8} {'combined':>9}"
    )
    for row in combined:
        print(
            f"{row['weighting']:<11} {row['populations']:<14} {row['modes']:>3d} "
            f"{100 * max(row['absorption_alone'].values()):7.2f}% "
            f"{100 * row['largest_combined_absorption']:8.2f}%"
        )

    print(
        f"\nC4 local tangent (t=200 Myr, nonlinear age): "
        f"abs={100 * float(c4['absorption_fraction']):.2f}%"
    )


def main() -> None:
    """Run the H3 joint uniqueness test analysis and save JSON output."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path("results/h3_joint_test"),
        help="Directory for output JSON.",
    )
    parser.add_argument(
        "--quick",
        action="store_true",
        help="Run a coarser, fixed-potential-only subset.",
    )
    args = parser.parse_args()

    result = run_analysis(quick=args.quick)
    payload = {
        **result,
        "provenance": run_metadata(
            parameters={"quick": args.quick, "grid": result["grid"]},
            seed=0,
        ),
    }

    args.output_dir.mkdir(parents=True, exist_ok=True)
    out_path = args.output_dir / "h3_joint_test.json"
    out_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    _print_summary(result)
    print(f"Wrote {out_path}")


if __name__ == "__main__":
    main()
