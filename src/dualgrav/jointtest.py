"""Joint uniqueness test and false-acceleration absorption diagnostics.

Under Theorem 1 of ``docs/methods/uniqueness.md``, a linear disturbance class
G admits a false acceleration b(z) on steady-state or reference phase-space
densities (f₁, …, f_K) if and only if the tuple (b ∂_v f₁, …, b ∂_v f_K) lies
in G. This module tests that condition numerically by projecting b ∂_v f onto
candidate subspaces G in weighted L² phase space.
"""

import math
from collections.abc import Sequence
from dataclasses import dataclass

import numpy as np
from numpy.typing import NDArray
from scipy.special import eval_hermitenorm


@dataclass(frozen=True)
class AbsorptionResult:
    """Result of projecting a false-acceleration target onto a subspace G.

    Attributes:
        absorption_fraction: Fraction of weighted squared norm of the target
            absorbed by ``span(basis)``, in [0, 1].
        residual_fraction: Remaining fraction ``1 - absorption_fraction``.
        subspace_dim: Number of basis vectors supplied.
        effective_rank: Numerical rank of the weighted basis above ``rtol``.
        minimum_principal_angle_deg: Angle between the target and ``span(basis)``
            in degrees. Zero means the target lies in G (uniqueness fails).
    """

    absorption_fraction: float
    residual_fraction: float
    subspace_dim: int
    effective_rank: int
    minimum_principal_angle_deg: float


def _prepare_weights(
    shape: tuple[int, ...],
    weights: NDArray[np.float64] | None,
) -> NDArray[np.float64]:
    """Return validated non-negative square-root weights matching ``shape``."""
    if weights is None:
        return np.ones(shape, dtype=float).ravel()
    arr = np.asarray(weights, dtype=float)
    if arr.shape != shape:
        raise ValueError(f"weights shape {arr.shape} does not match target {shape}.")
    if np.any(arr < 0.0):
        raise ValueError("weights must be non-negative.")
    return np.sqrt(arr).ravel()


def false_acceleration_vector(
    f_list: Sequence[NDArray[np.float64]],
    v_grid: NDArray[np.float64],
    b_z: NDArray[np.float64],
) -> NDArray[np.float64]:
    """Build the concatenated false-acceleration vector (b ∂_v f₁, …, b ∂_v f_K).

    Args:
        f_list: Sequence of K phase-space density arrays, each of shape (n_z, n_v).
        v_grid: Velocity grid of length n_v.
        b_z: False acceleration profile b(z) of length n_z.

    Returns:
        Array of shape (K, n_z, n_v) holding ``b(z) * ∂f_k/∂v``.
    """
    if not f_list:
        raise ValueError("f_list must be non-empty.")
    v_arr = np.asarray(v_grid, dtype=float)
    b_arr = np.asarray(b_z, dtype=float)
    first_shape = np.asarray(f_list[0], dtype=float).shape
    if len(first_shape) != 2:
        raise ValueError("Each population array must be 2D with shape (n_z, n_v).")
    n_z, n_v = first_shape
    if b_arr.shape != (n_z,) or v_arr.shape != (n_v,):
        raise ValueError("b_z and v_grid shapes must match f_list (n_z, n_v).")

    parts = []
    for f_k in f_list:
        arr = np.asarray(f_k, dtype=float)
        if arr.shape != first_shape:
            raise ValueError("All population arrays must share the same shape.")
        df_dv = np.gradient(arr, v_arr, axis=-1)
        parts.append(b_arr[:, None] * df_dv)
    return np.stack(parts, axis=0)


def false_acceleration_absorption(
    target: NDArray[np.float64],
    basis: Sequence[NDArray[np.float64]],
    weights: NDArray[np.float64] | None = None,
    rtol: float = 1e-10,
) -> AbsorptionResult:
    """Measure how much of ``target`` is absorbed by ``span(basis)``.

    Uses a weighted SVD of the basis matrix so near-collinear basis elements do
    not cause numerical instability.

    Args:
        target: Target array (for example shape (K, n_z, n_v)).
        basis: Sequence of arrays with the same shape as ``target`` spanning G.
        weights: Optional non-negative quadrature/population weights.
        rtol: Relative singular-value cutoff for effective rank.
    """
    target_arr = np.asarray(target, dtype=float)
    sqrt_w = _prepare_weights(target_arr.shape, weights)
    y = target_arr.ravel() * sqrt_w
    norm_y = float(np.linalg.norm(y))
    if norm_y == 0.0:
        raise ValueError("target has zero weighted norm.")

    if not basis:
        return AbsorptionResult(
            absorption_fraction=0.0,
            residual_fraction=1.0,
            subspace_dim=0,
            effective_rank=0,
            minimum_principal_angle_deg=90.0,
        )

    columns = []
    for elem in basis:
        arr = np.asarray(elem, dtype=float)
        if arr.shape != target_arr.shape:
            raise ValueError(
                f"basis element shape {arr.shape} does not match {target_arr.shape}."
            )
        columns.append(arr.ravel() * sqrt_w)

    matrix = np.column_stack(columns)
    u, s, _ = np.linalg.svd(matrix, full_matrices=False)
    cutoff = rtol * s[0] if s.size > 0 else 0.0
    keep = s > cutoff
    rank = int(np.count_nonzero(keep))
    if rank == 0:
        return AbsorptionResult(
            absorption_fraction=0.0,
            residual_fraction=1.0,
            subspace_dim=len(basis),
            effective_rank=0,
            minimum_principal_angle_deg=90.0,
        )

    coeffs = u[:, keep].T @ y
    proj_norm_sq = float(np.dot(coeffs, coeffs))
    absorption = min(max(proj_norm_sq / (norm_y**2), 0.0), 1.0)
    residual = 1.0 - absorption
    angle_deg = math.degrees(math.acos(math.sqrt(absorption)))
    return AbsorptionResult(
        absorption_fraction=absorption,
        residual_fraction=residual,
        subspace_dim=len(basis),
        effective_rank=rank,
        minimum_principal_angle_deg=angle_deg,
    )


def largest_combined_absorption(
    targets: Sequence[NDArray[np.float64]],
    basis: Sequence[NDArray[np.float64]],
    weights: NDArray[np.float64] | None = None,
    rtol: float = 1e-10,
) -> float:
    """Return the largest absorption over all linear combinations of ``targets``.

    Absorption is not additive. Two false accelerations can each be mostly
    outside ``span(basis)`` while their sum lies inside it. The largest value is
    the squared cosine of the smallest principal angle between the two spans.

    Args:
        targets: Sequence of target arrays with the same shape.
        basis: Sequence of arrays with that shape spanning G.
        weights: Optional non-negative quadrature/population weights.
        rtol: Relative singular-value cutoff for the rank of each span.
    """
    if not targets:
        raise ValueError("targets must be non-empty.")
    shape = np.asarray(targets[0], dtype=float).shape
    sqrt_w = _prepare_weights(shape, weights)

    def orthonormal(fields: Sequence[NDArray[np.float64]]) -> NDArray[np.float64]:
        columns = []
        for field in fields:
            arr = np.asarray(field, dtype=float)
            if arr.shape != shape:
                raise ValueError("targets and basis must share the same shape.")
            columns.append(arr.ravel() * sqrt_w)
        u, s, _ = np.linalg.svd(np.column_stack(columns), full_matrices=False)
        return np.asarray(u[:, s > rtol * s[0]], dtype=float)

    target_span = orthonormal(targets)
    if target_span.shape[1] == 0:
        raise ValueError("targets have zero weighted norm.")
    if not basis:
        return 0.0
    basis_span = orthonormal(basis)
    if basis_span.shape[1] == 0:
        return 0.0
    cosines = np.linalg.svd(basis_span.T @ target_span, compute_uv=False)
    return min(float(cosines[0]) ** 2, 1.0)


def hermite_rate_basis(
    f_list: Sequence[NDArray[np.float64]],
    v_grid: NDArray[np.float64],
    sigmas: Sequence[float],
    orders: Sequence[int],
    z_powers: Sequence[int],
    z_grid: NDArray[np.float64],
    shared: bool = False,
) -> list[NDArray[np.float64]]:
    """Build a polynomial-Hermite basis z^p He_n(v/σ_k) f_k(z, v).

    Uses probabilists' Hermite polynomials ``He_n``. For a Gaussian in v with
    dispersion σ_k, ``∂f_k/∂v = -(1/σ_k) He_1(v/σ_k) f_k``, so order n = 1
    directly reproduces the false-acceleration velocity profile.

    Args:
        f_list: Sequence of K density arrays, each of shape (n_z, n_v).
        v_grid: Velocity grid of length n_v.
        sigmas: Velocity dispersion σ_k of each population (same units as ``v_grid``).
        orders: Hermite polynomial orders n (non-negative integers).
        z_powers: Polynomial powers p in z (non-negative integers).
        z_grid: Height grid of length n_z.
        shared: If True, link populations with one shared coefficient per (p, n).
            If False, give each population an independent coefficient per (k, p, n).
    """
    if len(f_list) != len(sigmas):
        raise ValueError("f_list and sigmas must have the same length.")
    if any(s <= 0.0 for s in sigmas):
        raise ValueError("sigmas must be positive.")
    if any(n < 0 for n in orders) or any(p < 0 for p in z_powers):
        raise ValueError("orders and z_powers must be non-negative.")

    k_count = len(f_list)
    f_arrs = [np.asarray(f_k, dtype=float) for f_k in f_list]
    shape = (k_count, *f_arrs[0].shape)
    z_arr = np.asarray(z_grid, dtype=float)
    z_scale = max(float(np.max(np.abs(z_arr))), 1.0)
    z_norm = z_arr / z_scale
    v_arr = np.asarray(v_grid, dtype=float)

    basis: list[NDArray[np.float64]] = []
    for p in z_powers:
        z_factor = z_norm**p
        for n in orders:
            if shared:
                elem = np.zeros(shape, dtype=float)
                for k, (f_k, sig) in enumerate(zip(f_arrs, sigmas, strict=True)):
                    elem[k] = z_factor[:, None] * eval_hermitenorm(n, v_arr / sig) * f_k
                basis.append(elem)
            else:
                for k, (f_k, sig) in enumerate(zip(f_arrs, sigmas, strict=True)):
                    elem = np.zeros(shape, dtype=float)
                    elem[k] = z_factor[:, None] * eval_hermitenorm(n, v_arr / sig) * f_k
                    basis.append(elem)
    return basis


def parity_split(
    field: NDArray[np.float64],
) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    """Split a phase-space field into inversion-even and inversion-odd parts.

    Inversion is ``(z, v) -> (-z, -v)``, which reverses both the last two axes
    on symmetric grids. Works for shapes ``(n_z, n_v)`` or ``(K, n_z, n_v)``.
    """
    arr = np.asarray(field, dtype=float)
    if arr.ndim not in (2, 3):
        raise ValueError("field must have shape (n_z, n_v) or (K, n_z, n_v).")
    inverted = np.flip(arr, axis=(-2, -1))
    even = 0.5 * (arr + inverted)
    odd = 0.5 * (arr - inverted)
    return even, odd


def rate_from_snapshots(
    snapshots: Sequence[NDArray[np.float64]],
    times: NDArray[np.float64],
    index: int,
) -> NDArray[np.float64]:
    """Estimate ∂f/∂t at snapshot ``index`` by finite differences.

    Uses a second-order central difference in the interior and first-order
    one-sided differences at the boundaries.
    """
    n_t = len(snapshots)
    t_arr = np.asarray(times, dtype=float)
    if n_t < 2 or t_arr.shape != (n_t,):
        raise ValueError("Need at least two snapshots matching times.")
    if not 0 <= index < n_t:
        raise IndexError(f"index {index} out of range for {n_t} snapshots.")
    if index == 0:
        return (
            np.asarray(snapshots[1], dtype=float)
            - np.asarray(snapshots[0], dtype=float)
        ) / (t_arr[1] - t_arr[0])
    if index == n_t - 1:
        return (
            np.asarray(snapshots[-1], dtype=float)
            - np.asarray(snapshots[-2], dtype=float)
        ) / (t_arr[-1] - t_arr[-2])
    return (
        np.asarray(snapshots[index + 1], dtype=float)
        - np.asarray(snapshots[index - 1], dtype=float)
    ) / (t_arr[index + 1] - t_arr[index - 1])


def svd_rate_basis(
    rate_samples: Sequence[NDArray[np.float64]],
    weights: NDArray[np.float64] | None = None,
    max_modes: int | None = None,
) -> tuple[list[NDArray[np.float64]], NDArray[np.float64]]:
    """Compute weighted-SVD modes of multi-population rate fields ∂f/∂t.

    Args:
        rate_samples: Sequence of rate arrays sharing the same shape.
        weights: Optional non-negative phase-space/population weights.
        max_modes: Optional maximum number of leading modes to return.

    Returns:
        Tuple ``(modes, singular_values)``, where each mode has the same shape
        as a sample array and is orthonormal under ``weights``.
    """
    if not rate_samples:
        raise ValueError("rate_samples must be non-empty.")
    sample_shape = np.asarray(rate_samples[0], dtype=float).shape
    sqrt_w = _prepare_weights(sample_shape, weights)
    inv_sqrt_w = np.where(sqrt_w > 0.0, 1.0 / np.where(sqrt_w > 0.0, sqrt_w, 1.0), 0.0)

    columns = []
    for sample in rate_samples:
        arr = np.asarray(sample, dtype=float)
        if arr.shape != sample_shape:
            raise ValueError("All rate_samples must have the same shape.")
        columns.append(arr.ravel() * sqrt_w)

    matrix = np.column_stack(columns)
    u, s, _ = np.linalg.svd(matrix, full_matrices=False)
    n_modes = s.size if max_modes is None else min(max_modes, s.size)
    if n_modes < 0:
        raise ValueError("max_modes must be non-negative.")

    modes = [(u[:, i] * inv_sqrt_w).reshape(sample_shape) for i in range(n_modes)]
    return modes, s[:n_modes]
