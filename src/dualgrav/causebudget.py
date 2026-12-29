"""Stage 2 cause-budget decomposition and synthetic-mock test harness.

Published disagreements between stellar populations can come from several
overlapping effects: disequilibrium, velocity-ellipsoid tilt, unmodelled
selection, assumed density laws, rotation-curve slope errors, omitted 3D
terms, population mixing and radial scale-length or mean-radius offsets.

This module provides:

* Unit conversions from vertical acceleration (km/s/Myr) to effective surface
  density (M⊙/pc²) and mean slab density (M⊙/pc³), and from rotation-curve
  slope errors to density and equivalent acceleration shifts.
* Exact Shapley attribution over all subsets of causes, with solo effects,
  ablation effects, min/max marginal overlap ranges and pairwise interaction
  indices.
* Monte Carlo uncertainty propagation combining parameter uncertainties with
  overlap-aware ranges and disequilibrium residual recovery.
* Conjugate Gaussian multi-height template fitting to diagnose collinearity
  between causes whose height signatures overlap.
* A synthetic two-population mock forward model (both smooth noise-free and
  finite-star) where the true size of each injected cause is known.

External functions accept and report accelerations in km/s/Myr, velocities
ending in ``_kms`` in km/s, heights and radii in pc, times in Myr, and
densities in M⊙/pc² or M⊙/pc³.
"""

import math
from collections.abc import Callable, Sequence
from dataclasses import dataclass
from itertools import combinations

import numpy as np
from numpy.typing import ArrayLike, NDArray

from dualgrav.disturbances import Kick, breathing_kick, no_kick
from dualgrav.estimators import (
    _window,
    jeans_central,
    jeans_from_stars,
    window_average,
)
from dualgrav.mock import Stars, draw_isothermal, make_mock
from dualgrav.potentials import DiscHaloPotential
from dualgrav.simulation import Grid, Snapshots, simulate
from dualgrav.tilt import (
    Measured,
    ScaleLengths,
    aligned_cross_term,
    radius_effect,
    remove_flow,
    tilt_term,
    window_mean,
)
from dualgrav.units import KMS_TO_PC_PER_MYR, G

CAUSE_NAMES: tuple[str, ...] = (
    "disequilibrium",
    "tilt",
    "selection",
    "density_law",
    "rotation_curve",
    "one_d_approximation",
    "mixed_populations",
    "scale_lengths",
)
"""Canonical names of the eight Stage 2 candidate causes."""

DEFAULT_HEIGHTS_PC: tuple[float, ...] = (200.0, 400.0, 800.0, 1200.0)
"""Standard reporting heights in pc, matching Stage 2 (Li and Widrow 2021)."""

_MAX_SHAPLEY_CAUSES = 12
# Totals at or below this are rounding noise, so shares of them mean nothing.
_MIN_SHARE_TOTAL = 1e-12


def effective_surface_density(
    acceleration_kms_per_myr: ArrayLike,
) -> NDArray[np.float64]:
    """Convert vertical acceleration to effective surface density Σ(z).

    In a plane-parallel slab symmetric about z = 0, Gauss's law gives
    Σ_eff(z) = -a_z(z) / (2π G). For z > 0, downward pull (a_z < 0) gives a
    positive surface density.

    Args:
        acceleration_kms_per_myr: Vertical acceleration in km/s/Myr.

    Returns:
        Effective surface density in M⊙/pc².
    """
    a_internal = np.asarray(acceleration_kms_per_myr, dtype=float) * KMS_TO_PC_PER_MYR
    return np.asarray(-a_internal / (2.0 * math.pi * G), dtype=float)


def mean_slab_density(
    acceleration_kms_per_myr: ArrayLike,
    heights_pc: ArrayLike,
) -> NDArray[np.float64]:
    """Convert vertical acceleration at z > 0 to mean slab density ρ̄(z).

    The slab between -z and +z has total thickness 2z, so ρ̄(z) = Σ_eff(z)/(2z).
    A small acceleration disagreement near the plane can therefore produce a
    large density disagreement.

    Args:
        acceleration_kms_per_myr: Vertical acceleration in km/s/Myr.
        heights_pc: Positive heights above the plane in pc.

    Returns:
        Mean mass density within |z'| <= z, in M⊙/pc³.

    Raises:
        ValueError: If any height is not strictly positive.
    """
    heights = np.asarray(heights_pc, dtype=float)
    if np.any(heights <= 0.0):
        raise ValueError("heights_pc must be strictly positive")
    sigma = effective_surface_density(acceleration_kms_per_myr)
    return np.asarray(sigma / (2.0 * heights), dtype=float)


def rotation_curve_density_shift(
    v_c_kms: float,
    radius_pc: float,
    slope_error_kms_per_kpc: ArrayLike,
) -> NDArray[np.float64]:
    """Inferred local density shift from an error in the rotation-curve slope.

    In cylindrical coordinates, Poisson's equation gives
    4π G ρ = -∂a_z/∂z + (2 v_c / R) (dv_c/dR) = -∂a_z/∂z + 2(B² - A²).
    Here ``slope_error_kms_per_kpc`` is ``(dv_c/dR)_true - (dv_c/dR)_assumed``.
    When the true rotation curve falls faster than assumed (negative slope
    error, e.g. a falling curve modelled as flat), the model overestimates the
    local density by δρ = -(2 v_c / R) Δs / (4π G) > 0.

    Args:
        v_c_kms: Circular speed at radius R in km/s.
        radius_pc: Galactocentric radius R in pc. Must be positive.
        slope_error_kms_per_kpc: True minus assumed dv_c/dR, in km/s/kpc.

    Returns:
        Density shift (estimate minus truth) in M⊙/pc³.

    Raises:
        ValueError: If ``radius_pc`` is not strictly positive.
    """
    if radius_pc <= 0.0:
        raise ValueError("radius_pc must be strictly positive")
    v_c_int = v_c_kms * KMS_TO_PC_PER_MYR
    s_int = (
        np.asarray(slope_error_kms_per_kpc, dtype=float) * KMS_TO_PC_PER_MYR / 1000.0
    )
    return np.asarray(
        -(2.0 * v_c_int * s_int / radius_pc) / (4.0 * math.pi * G),
        dtype=float,
    )


def rotation_curve_acceleration_shift(
    v_c_kms: float,
    radius_pc: float,
    heights_pc: ArrayLike,
    slope_error_kms_per_kpc: float,
    slope_z_grad_kms_per_kpc2: float = 0.0,
) -> NDArray[np.float64]:
    """Equivalent vertical acceleration shift from a rotation-curve slope error.

    Integrates ``rotation_curve_density_shift`` from 0 to z assuming
    ``(dv_c/dR)_true - (dv_c/dR)_assumed = s₀ + s₁ (z / 1 kpc)``, then converts
    the resulting slab surface-density shift to an acceleration shift in
    km/s/Myr. For negative s₀ at z > 0, the model overestimates ρ and predicts
    a more negative (stronger downward) acceleration.

    Args:
        v_c_kms: Circular speed at radius R in km/s.
        radius_pc: Galactocentric radius R in pc. Must be positive.
        heights_pc: Heights in pc.
        slope_error_kms_per_kpc: Midplane true minus assumed dv_c/dR in km/s/kpc.
        slope_z_grad_kms_per_kpc2: Linear vertical gradient of slope error in
            km/s/kpc².

    Returns:
        Equivalent acceleration shift (estimate minus truth) in km/s/Myr.

    Raises:
        ValueError: If ``radius_pc`` is not strictly positive.
    """
    if radius_pc <= 0.0:
        raise ValueError("radius_pc must be strictly positive")
    z = np.asarray(heights_pc, dtype=float)
    v_c_int = v_c_kms * KMS_TO_PC_PER_MYR
    s0_int = slope_error_kms_per_kpc * KMS_TO_PC_PER_MYR / 1000.0
    s1_int = slope_z_grad_kms_per_kpc2 * KMS_TO_PC_PER_MYR / 1000.0
    integrated = s0_int * z + 0.5 * s1_int * z**2 / 1000.0
    return np.asarray(
        (2.0 * v_c_int / radius_pc) * integrated / KMS_TO_PC_PER_MYR,
        dtype=float,
    )


@dataclass(frozen=True)
class ShapleyBudget:
    r"""Exact subset decomposition of an observable across candidate causes.

    Arrays put the cause index on the last axis (and pairwise interactions on
    the last two axes), after any observable shape such as height.

    Attributes:
        causes: Ordered names of the candidate causes.
        baseline: Observable with no causes active, v(∅).
        total: Observable with all causes active, v(C).
        explained_total: Total change from baseline, v(C) - v(∅).
        shapley: Exact Shapley value φ_i for each cause.
        solo: Effect of enabling each cause alone, v({i}) - v(∅).
        ablation: Effect of removing each cause from the full set,
            v(C) - v(C \\ {i}).
        min_marginal: Minimum marginal effect v(S ∪ {i}) - v(S) across all S.
        max_marginal: Maximum marginal effect v(S ∪ {i}) - v(S) across all S.
        interactions: Symmetric pairwise Shapley interaction index I_ij with
            zeros on the diagonal.
        signed_shares: φ_i / explained_total, or NaN where |explained_total| <= 1e-12.
        magnitude_shares: |φ_i| / Σ_j |φ_j|, or NaN where the sum is <= 1e-12, so
            that rounding noise is never reported as a share.
        closure_error: Largest |Σ_i φ_i - explained_total| across observables.
    """

    causes: tuple[str, ...]
    baseline: NDArray[np.float64]
    total: NDArray[np.float64]
    explained_total: NDArray[np.float64]
    shapley: NDArray[np.float64]
    solo: NDArray[np.float64]
    ablation: NDArray[np.float64]
    min_marginal: NDArray[np.float64]
    max_marginal: NDArray[np.float64]
    interactions: NDArray[np.float64]
    signed_shares: NDArray[np.float64]
    magnitude_shares: NDArray[np.float64]
    closure_error: float


def _validate_causes(causes: Sequence[str]) -> tuple[str, ...]:
    names = tuple(causes)
    if not names:
        raise ValueError("causes must be non-empty")
    if len(set(names)) != len(names):
        raise ValueError("causes must be unique")
    if len(names) > _MAX_SHAPLEY_CAUSES:
        raise ValueError(
            f"at most {_MAX_SHAPLEY_CAUSES} causes supported, got {len(names)}"
        )
    return names


def _pairwise_interactions(
    values: NDArray[np.float64], n_causes: int, obs_shape: tuple[int, ...]
) -> NDArray[np.float64]:
    r"""Compute Grabisch and Roubens (1999) pairwise Shapley interaction indices.

    Implements Eq. (15) of Grabisch and Roubens (1999)
    (https://doi.org/10.1007/s001820050125) for pairs {i, j} (s = 2):

        I_ij = sum_{T subset C \ {i, j}} w(|T|) *
               [v(T u {i, j}) - v(T u {i}) - v(T u {j}) + v(T)]

    with weights w(t) = t! * (n - t - 2)! / (n - 1)! for t = 0, ..., n - 2.
    Any non-zero baseline v(empty) cancels identically in the second-order
    difference.
    """
    interactions = np.zeros((*obs_shape, n_causes, n_causes), dtype=float)
    if n_causes < 2:
        return interactions
    denom = float(math.factorial(n_causes - 1))
    all_mask = (1 << n_causes) - 1
    weights = [
        math.factorial(s) * math.factorial(n_causes - s - 2) / denom
        for s in range(n_causes - 1)
    ]
    for i, j in combinations(range(n_causes), 2):
        bit_i = 1 << i
        bit_j = 1 << j
        rest = all_mask ^ bit_i ^ bit_j
        acc = np.zeros(obs_shape, dtype=float)
        # Iterate over all submasks of `rest`.
        sub = rest
        while True:
            weight = weights[sub.bit_count()]
            acc += weight * (
                values[sub | bit_i | bit_j]
                - values[sub | bit_i]
                - values[sub | bit_j]
                + values[sub]
            )
            if sub == 0:
                break
            sub = (sub - 1) & rest
        interactions[..., i, j] = acc
        interactions[..., j, i] = acc
    return interactions


def shapley_budget(
    causes: Sequence[str],
    evaluator: Callable[[frozenset[str]], ArrayLike],
) -> ShapleyBudget:
    """Compute the exact Shapley cause budget over all 2^M cause subsets.

    Unlike one-at-a-time ablations, Shapley values sum exactly to v(C) - v(∅)
    even when causes interact nonlinearly (for example selection multiplying
    a mixed population's dispersion, or tilt multiplying scale-length errors).

    Args:
        causes: Unique names of the causes (1 to 12 entries).
        evaluator: Callable mapping a subset of active cause names to a scalar
            or array observable.

    Returns:
        Exact Shapley attribution and interaction diagnostics.
    """
    names = _validate_causes(causes)
    n_causes = len(names)
    n_masks = 1 << n_causes
    all_mask = n_masks - 1

    raw = [
        np.asarray(
            evaluator(frozenset(names[i] for i in range(n_causes) if mask & (1 << i))),
            dtype=float,
        )
        for mask in range(n_masks)
    ]
    obs_shape = raw[0].shape
    values = np.stack(raw, axis=0)

    denom = float(math.factorial(n_causes))
    shapley_weights = [
        math.factorial(s) * math.factorial(n_causes - s - 1) / denom
        for s in range(n_causes)
    ]
    shapley = np.zeros((*obs_shape, n_causes), dtype=float)
    solo = np.zeros_like(shapley)
    ablation = np.zeros_like(shapley)
    min_marginal = np.full_like(shapley, np.inf)
    max_marginal = np.full_like(shapley, -np.inf)

    for i in range(n_causes):
        bit = 1 << i
        solo[..., i] = values[bit] - values[0]
        ablation[..., i] = values[all_mask] - values[all_mask ^ bit]
        for mask in range(n_masks):
            if mask & bit:
                continue
            marginal = values[mask | bit] - values[mask]
            shapley[..., i] += shapley_weights[mask.bit_count()] * marginal
            min_marginal[..., i] = np.minimum(min_marginal[..., i], marginal)
            max_marginal[..., i] = np.maximum(max_marginal[..., i], marginal)

    baseline = values[0].copy()
    total = values[all_mask].copy()
    explained = total - baseline
    interactions = _pairwise_interactions(values, n_causes, obs_shape)

    denom_signed = explained[..., None]
    signed_shares = np.divide(
        shapley,
        denom_signed,
        out=np.full_like(shapley, np.nan),
        where=np.abs(denom_signed) > _MIN_SHARE_TOTAL,
    )
    mag_sum = np.sum(np.abs(shapley), axis=-1, keepdims=True)
    magnitude_shares = np.divide(
        np.abs(shapley),
        mag_sum,
        out=np.full_like(shapley, np.nan),
        where=mag_sum > _MIN_SHARE_TOTAL,
    )
    closure_error = float(np.max(np.abs(np.sum(shapley, axis=-1) - explained)))

    return ShapleyBudget(
        causes=names,
        baseline=baseline,
        total=total,
        explained_total=explained,
        shapley=shapley,
        solo=solo,
        ablation=ablation,
        min_marginal=min_marginal,
        max_marginal=max_marginal,
        interactions=interactions,
        signed_shares=signed_shares,
        magnitude_shares=magnitude_shares,
        closure_error=closure_error,
    )


@dataclass(frozen=True)
class MonteCarloBudget:
    r"""Monte Carlo uncertainty summary for a Shapley cause budget.

    Distinguishes parameter-only uncertainty (spread of φ_i across draws) from
    overlap-aware intervals (percentiles of each cause's minimum and maximum
    marginal effect across all subsets).

    Attributes:
        causes: Ordered names of the candidate causes.
        n_draws: Number of Monte Carlo draws.
        baseline_mean: Mean baseline observable v(∅).
        baseline_std: Sample standard deviation of v(∅).
        total_mean: Mean full-model observable v(C).
        total_std: Sample standard deviation of v(C).
        shapley_mean: Mean Shapley value per cause.
        shapley_std: Sample standard deviation of φ_i across draws.
        shapley_p16: 16th percentile of φ_i.
        shapley_p84: 84th percentile of φ_i.
        shapley_p025: 2.5th percentile of φ_i.
        shapley_p975: 97.5th percentile of φ_i.
        overlap_low_68: 16th percentile of min marginal effect.
        overlap_high_68: 84th percentile of max marginal effect.
        overlap_low_95: 2.5th percentile of min marginal effect.
        overlap_high_95: 97.5th percentile of max marginal effect.
        interactions_mean: Mean pairwise Shapley interaction index.
        shapley_covariance: Covariance matrix of φ across draws, with shape
            ``(*obs_shape, M, M)``.
        residual_cause: Optional cause withheld to measure the residual.
        residual_mean: Mean of v(C) - v(C \\ {residual_cause}), or None.
        residual_std: Sample standard deviation of the residual, or None.
        residual_p16: 16th percentile of the residual, or None.
        residual_p84: 84th percentile of the residual, or None.
        residual_p025: 2.5th percentile of the residual, or None.
        residual_p975: 97.5th percentile of the residual, or None.
    """

    causes: tuple[str, ...]
    n_draws: int
    baseline_mean: NDArray[np.float64]
    baseline_std: NDArray[np.float64]
    total_mean: NDArray[np.float64]
    total_std: NDArray[np.float64]
    shapley_mean: NDArray[np.float64]
    shapley_std: NDArray[np.float64]
    shapley_p16: NDArray[np.float64]
    shapley_p84: NDArray[np.float64]
    shapley_p025: NDArray[np.float64]
    shapley_p975: NDArray[np.float64]
    overlap_low_68: NDArray[np.float64]
    overlap_high_68: NDArray[np.float64]
    overlap_low_95: NDArray[np.float64]
    overlap_high_95: NDArray[np.float64]
    interactions_mean: NDArray[np.float64]
    shapley_covariance: NDArray[np.float64]
    residual_cause: str | None = None
    residual_mean: NDArray[np.float64] | None = None
    residual_std: NDArray[np.float64] | None = None
    residual_p16: NDArray[np.float64] | None = None
    residual_p84: NDArray[np.float64] | None = None
    residual_p025: NDArray[np.float64] | None = None
    residual_p975: NDArray[np.float64] | None = None


def _sample_covariance(samples: NDArray[np.float64]) -> NDArray[np.float64]:
    """Return covariance along the last axis over draws on axis 0."""
    centred = samples - np.mean(samples, axis=0, keepdims=True)
    denom = float(samples.shape[0] - 1)
    return np.asarray(
        np.einsum("d...i,d...j->...ij", centred, centred) / denom, dtype=float
    )


def monte_carlo_cause_budget(
    causes: Sequence[str],
    sample_evaluator: Callable[
        [np.random.Generator], Callable[[frozenset[str]], ArrayLike]
    ],
    n_draws: int,
    rng: np.random.Generator,
    residual_cause: str | None = None,
) -> MonteCarloBudget:
    r"""Propagate parameter uncertainties through ``shapley_budget``.

    Each draw calls ``sample_evaluator(rng)`` to obtain a subset evaluator with
    one realisation of the uncertain parameters (scale lengths, selection
    gradient, rotation-curve slope, etc.), then computes the exact Shapley
    decomposition for that draw.

    Args:
        causes: Unique cause names (1 to 12 entries).
        sample_evaluator: Factory returning a subset evaluator for one draw.
        n_draws: Number of Monte Carlo draws (at least 2).
        rng: Random number generator.
        residual_cause: If given, report the distribution of the ablation
            residual ``v(C) - v(C \\ {residual_cause})`` (for example to test
            recovery of disequilibrium after subtracting modelled systematics).

    Returns:
        Aggregated uncertainty summary including covariance and overlap ranges.
    """
    names = _validate_causes(causes)
    if n_draws < 2:
        raise ValueError("n_draws must be at least 2")
    res_idx: int | None = None
    if residual_cause is not None:
        if residual_cause not in names:
            raise ValueError(f"residual_cause {residual_cause!r} not in causes")
        res_idx = names.index(residual_cause)

    budgets = [shapley_budget(names, sample_evaluator(rng)) for _ in range(n_draws)]
    baselines = np.stack([b.baseline for b in budgets], axis=0)
    totals = np.stack([b.total for b in budgets], axis=0)
    shapleys = np.stack([b.shapley for b in budgets], axis=0)
    min_m = np.stack([b.min_marginal for b in budgets], axis=0)
    max_m = np.stack([b.max_marginal for b in budgets], axis=0)
    inters = np.stack([b.interactions for b in budgets], axis=0)

    res_mean = res_std = res_p16 = res_p84 = res_p025 = res_p975 = None
    if res_idx is not None:
        residuals = np.stack([b.ablation[..., res_idx] for b in budgets], axis=0)
        res_mean = np.mean(residuals, axis=0)
        res_std = np.std(residuals, axis=0, ddof=1)
        res_p16, res_p84 = np.percentile(residuals, [16.0, 84.0], axis=0)
        res_p025, res_p975 = np.percentile(residuals, [2.5, 97.5], axis=0)

    return MonteCarloBudget(
        causes=names,
        n_draws=n_draws,
        baseline_mean=np.mean(baselines, axis=0),
        baseline_std=np.std(baselines, axis=0, ddof=1),
        total_mean=np.mean(totals, axis=0),
        total_std=np.std(totals, axis=0, ddof=1),
        shapley_mean=np.mean(shapleys, axis=0),
        shapley_std=np.std(shapleys, axis=0, ddof=1),
        shapley_p16=np.percentile(shapleys, 16.0, axis=0),
        shapley_p84=np.percentile(shapleys, 84.0, axis=0),
        shapley_p025=np.percentile(shapleys, 2.5, axis=0),
        shapley_p975=np.percentile(shapleys, 97.5, axis=0),
        overlap_low_68=np.percentile(min_m, 16.0, axis=0),
        overlap_high_68=np.percentile(max_m, 84.0, axis=0),
        overlap_low_95=np.percentile(min_m, 2.5, axis=0),
        overlap_high_95=np.percentile(max_m, 97.5, axis=0),
        interactions_mean=np.mean(inters, axis=0),
        shapley_covariance=_sample_covariance(shapleys),
        residual_cause=residual_cause,
        residual_mean=res_mean,
        residual_std=res_std,
        residual_p16=res_p16,
        residual_p84=res_p84,
        residual_p025=res_p025,
        residual_p975=res_p975,
    )


@dataclass(frozen=True)
class IntervalCoverage:
    """How often a Monte Carlo 95% interval contains a known true value.

    Attributes:
        coverage: Fraction of repeats whose interval contains the truth.
        truth_below: Fraction of repeats where the truth lies below the interval.
        truth_above: Fraction of repeats where the truth lies above the interval.
        mean_width: Mean width of the interval across repeats.
    """

    coverage: NDArray[np.float64]
    truth_below: NDArray[np.float64]
    truth_above: NDArray[np.float64]
    mean_width: NDArray[np.float64]


def offset_centre_coverage(
    predict: Callable[[NDArray[np.float64]], ArrayLike],
    truth: ArrayLike,
    true_parameters: ArrayLike,
    parameter_std: ArrayLike,
    offset_scale: float,
    n_repeats: int,
    n_draws: int,
    rng: np.random.Generator,
    limits: tuple[ArrayLike, ArrayLike] = (-np.inf, np.inf),
) -> IntervalCoverage:
    """Measure 95% interval coverage when the assumed central values are wrong.

    Each repeat draws one set of assumed central values around the true
    parameters, with standard deviation ``offset_scale * parameter_std``. It
    then draws parameters around those central values with standard deviation
    ``parameter_std``, and takes the 2.5th to 97.5th percentiles of the
    predictions. An ``offset_scale`` of 1 means that the stated uncertainties
    are the right size. A larger value means that they are too small.

    Args:
        predict: Maps one parameter vector to the predicted quantity.
        truth: True value of the predicted quantity.
        true_parameters: True parameter vector.
        parameter_std: Assumed standard deviation of each parameter.
        offset_scale: Size of the central-value offsets in units of
            ``parameter_std``.
        n_repeats: Number of sets of assumed central values.
        n_draws: Number of parameter draws in each repeat (at least 2).
        rng: Random number generator.
        limits: Lowest and highest allowed parameter values. Central values and
            draws outside them are moved to the limit.
    """
    if n_repeats < 1 or n_draws < 2:
        raise ValueError("need at least 1 repeat and 2 draws")
    if offset_scale < 0.0:
        raise ValueError("offset_scale must be non-negative")
    target = np.asarray(truth, dtype=float)
    true_values = np.asarray(true_parameters, dtype=float)
    std = np.asarray(parameter_std, dtype=float)
    low, high = limits
    below = np.zeros(target.shape)
    above = np.zeros(target.shape)
    width = np.zeros(target.shape)
    for _ in range(n_repeats):
        centre = np.clip(rng.normal(true_values, offset_scale * std), low, high)
        draws = np.clip(
            rng.normal(centre, std, size=(n_draws, true_values.size)), low, high
        )
        predictions = np.stack([np.asarray(predict(d), dtype=float) for d in draws])
        p025, p975 = np.percentile(predictions, [2.5, 97.5], axis=0)
        below += target < p025
        above += target > p975
        width += p975 - p025
    return IntervalCoverage(
        coverage=1.0 - (below + above) / n_repeats,
        truth_below=below / n_repeats,
        truth_above=above / n_repeats,
        mean_width=width / n_repeats,
    )


@dataclass(frozen=True)
class TemplateFitResult:
    """Posterior summary of a Gaussian multi-height template cause fit.

    Models ``y = X β + ε`` with ``ε ~ N(0, Σ_obs)`` and prior
    ``β ~ N(μ_0, Σ_0)``. Diagnoses whether height profiles separate causes or
    leave strong posterior anti-correlation (collinearity).

    Attributes:
        causes: Ordered names of the template causes.
        posterior_mean: Posterior mean of β.
        posterior_cov: Posterior covariance of β.
        posterior_std: Marginal posterior standard deviations √diag(Σ_post).
        posterior_corr: Posterior correlation matrix of β.
        prior_shrinkage: 1 - Var_post / Var_prior for each cause.
        fitted_profile: Model prediction X β_post.
        residual_profile: Data minus prediction, y - X β_post.
        chi2: Mahalanobis fit statistic rᵀ Σ_obs⁻¹ r.
        contributions: Per-cause height profiles β_post,k X[:, k], shape
            ``(n_obs, n_causes)``.
    """

    causes: tuple[str, ...]
    posterior_mean: NDArray[np.float64]
    posterior_cov: NDArray[np.float64]
    posterior_std: NDArray[np.float64]
    posterior_corr: NDArray[np.float64]
    prior_shrinkage: NDArray[np.float64]
    fitted_profile: NDArray[np.float64]
    residual_profile: NDArray[np.float64]
    chi2: float
    contributions: NDArray[np.float64]


def _check_spd(matrix: NDArray[np.float64], label: str) -> NDArray[np.float64]:
    """Validate that a 2D matrix is square, symmetric and positive definite."""
    if matrix.ndim != 2 or matrix.shape[0] != matrix.shape[1]:
        raise ValueError(f"{label} must be a square 2D array")
    if not np.allclose(matrix, matrix.T, rtol=1e-10, atol=1e-12):
        raise ValueError(f"{label} must be symmetric")
    try:
        return np.asarray(np.linalg.cholesky(matrix), dtype=float)
    except np.linalg.LinAlgError as exc:
        raise ValueError(f"{label} must be positive definite") from exc


def _chol_solve(
    chol: NDArray[np.float64], rhs: NDArray[np.float64]
) -> NDArray[np.float64]:
    """Solve (L Lᵀ) X = rhs using a lower-triangular Cholesky factor L."""
    tmp = np.linalg.solve(chol, rhs)
    return np.asarray(np.linalg.solve(chol.T, tmp), dtype=float)


def fit_template_cause_budget(
    causes: Sequence[str],
    observed: ArrayLike,
    obs_cov: ArrayLike,
    templates: ArrayLike,
    prior_mean: ArrayLike,
    prior_cov: ArrayLike,
) -> TemplateFitResult:
    """Fit cause amplitudes jointly to a multi-height disagreement profile.

    Args:
        causes: Ordered names of the template causes.
        observed: Observed disagreement vector y of length n_obs.
        obs_cov: Positive-definite observation covariance of shape (n_obs, n_obs).
        templates: Design matrix X of shape (n_obs, n_causes).
        prior_mean: Gaussian prior mean μ_0 of length n_causes.
        prior_cov: Positive-definite prior covariance Σ_0 of shape
            (n_causes, n_causes).

    Returns:
        Exact conjugate Gaussian posterior summary and collinearity diagnostics.
    """
    names = _validate_causes(causes)
    n_causes = len(names)
    y = np.asarray(observed, dtype=float)
    x = np.asarray(templates, dtype=float)
    mu0 = np.asarray(prior_mean, dtype=float)
    sigma_obs = np.asarray(obs_cov, dtype=float)
    sigma_prior = np.asarray(prior_cov, dtype=float)

    if y.ndim != 1:
        raise ValueError("observed must be 1D")
    n_obs = y.size
    if x.shape != (n_obs, n_causes):
        raise ValueError(
            f"templates must have shape ({n_obs}, {n_causes}), got {x.shape}"
        )
    if mu0.shape != (n_causes,):
        raise ValueError(f"prior_mean must have shape ({n_causes},), got {mu0.shape}")
    if sigma_obs.shape != (n_obs, n_obs):
        raise ValueError(f"obs_cov must have shape ({n_obs}, {n_obs})")
    if sigma_prior.shape != (n_causes, n_causes):
        raise ValueError(f"prior_cov must have shape ({n_causes}, {n_causes})")

    chol_obs = _check_spd(sigma_obs, "obs_cov")
    chol_prior = _check_spd(sigma_prior, "prior_cov")

    obs_prec_x = _chol_solve(chol_obs, x)
    obs_prec_y = _chol_solve(chol_obs, y)
    prior_prec = _chol_solve(chol_prior, np.eye(n_causes))
    post_prec = prior_prec + x.T @ obs_prec_x
    post_prec = 0.5 * (post_prec + post_prec.T)
    chol_post_prec = _check_spd(post_prec, "posterior precision")

    rhs = prior_prec @ mu0 + x.T @ obs_prec_y
    post_mean = _chol_solve(chol_post_prec, rhs)
    post_cov = _chol_solve(chol_post_prec, np.eye(n_causes))
    post_cov = 0.5 * (post_cov + post_cov.T)
    post_std = np.sqrt(np.maximum(np.diag(post_cov), 0.0))
    post_corr = post_cov / np.outer(post_std, post_std)
    prior_var = np.diag(sigma_prior)
    prior_shrinkage = 1.0 - np.diag(post_cov) / prior_var

    fitted = x @ post_mean
    residual = y - fitted
    chi2 = float(residual @ _chol_solve(chol_obs, residual))
    contributions = x * post_mean[None, :]

    return TemplateFitResult(
        causes=names,
        posterior_mean=post_mean,
        posterior_cov=post_cov,
        posterior_std=post_std,
        posterior_corr=post_corr,
        prior_shrinkage=prior_shrinkage,
        fitted_profile=fitted,
        residual_profile=residual,
        chi2=chi2,
        contributions=contributions,
    )


def combined_cause_uncertainty(
    result: TemplateFitResult, indices: Sequence[int]
) -> tuple[float, float]:
    """Return posterior mean and 1σ std of a sum of template amplitudes.

    Uses the full posterior covariance matrix so that strongly anti-correlated
    (collinear) causes have a tighter combined uncertainty than each alone.

    Args:
        result: Fitted template budget.
        indices: Cause indices to sum.

    Returns:
        Tuple ``(mean, std)`` for Σ_{k in indices} β_k.
    """
    if not indices:
        raise ValueError("indices must be non-empty")
    selector = np.zeros(len(result.causes), dtype=float)
    for idx in indices:
        if not 0 <= idx < len(result.causes):
            raise IndexError(f"cause index {idx} out of range")
        selector[idx] += 1.0
    mean = float(selector @ result.posterior_mean)
    var = float(selector @ result.posterior_cov @ selector)
    return mean, float(math.sqrt(max(var, 0.0)))


@dataclass(frozen=True)
class PopulationSpec:
    """Parameters describing one synthetic stellar population.

    Attributes:
        sigma_z_kms: Vertical velocity dispersion in km/s.
        sigma_r_kms: Radial velocity dispersion in km/s.
        u_phi_kms: Mean azimuthal rotation speed in km/s.
        u_r_kms: Mean radial velocity in km/s.
        h_density_true_pc: True radial density scale length in pc.
        h_cross_true_pc: True radial scale length of σ_Rz² in pc.
        h_density_assumed_pc: Modelled radial density scale length in pc.
        h_cross_assumed_pc: Modelled radial scale length of σ_Rz² in pc.
        mean_radius_offset_pc: Population mean radius minus scenario radius in pc.
        assumed_scale_height_pc: Fixed vertical scale height for assumed density
            laws, in pc.
        selection_gradient_per_kpc: Unmodelled selection gradient d(ln S)/dz in
            kpc⁻¹.
        rotation_slope_error_kms_per_kpc: True minus assumed dv_c/dR at z = 0,
            in km/s/kpc.
        rotation_slope_z_grad_kms_per_kpc2: Vertical gradient of the
            rotation-curve slope error in km/s/kpc².
        mixing_fraction: Midplane fraction of stars belonging to the other
            population when ``mixed_populations`` is active.
        sigma_phi_z_gradient_kms2_per_kpc: Physical azimuthal cross-covariance
            gradient (1/(R ν)) ∂(ν σ_φz²)/∂φ in (km/s)²/kpc.
    """

    sigma_z_kms: float
    sigma_r_kms: float
    u_phi_kms: float
    u_r_kms: float = 0.0
    h_density_true_pc: float = 2600.0
    h_cross_true_pc: float = 4500.0
    h_density_assumed_pc: float = 2600.0
    h_cross_assumed_pc: float = 4500.0
    mean_radius_offset_pc: float = 0.0
    assumed_scale_height_pc: float = 300.0
    selection_gradient_per_kpc: float = 0.0
    rotation_slope_error_kms_per_kpc: float = 0.0
    rotation_slope_z_grad_kms_per_kpc2: float = 0.0
    mixing_fraction: float = 0.0
    sigma_phi_z_gradient_kms2_per_kpc: float = 0.0


@dataclass(frozen=True)
class MockScenario:
    """Two-population synthetic benchmark with known error sizes.

    Attributes:
        name: Short scenario identifier.
        potential: True vertical potential at the reference radius.
        cold: Colder (thin-disc-like) population specification.
        hot: Hotter (thick-disc-like) population specification.
        heights_pc: Positive reporting heights in pc.
        radius_pc: Reference Galactocentric radius R₀ in pc.
        v_c_kms: Circular speed at R₀ in km/s.
        disc_mass_scale_length_pc: Radial scale length of the disc pull in pc.
        halo_scale_length_pc: Radial scale length of the halo pull in pc.
        tilt_alignment_true: True velocity-ellipsoid tilt fraction relative to
            pointing at the Galactic centre (1.0 = spherical alignment).
        tilt_alignment_model: Assumed tilt fraction in the estimator (0.0 =
            tilt omitted).
        density_law_mode: How the assumed density law is formed when
            ``density_law`` is active: ``"none"`` (use true sample density
            slope), ``"fixed_exponential"``, ``"fitted_exponential"``, or
            ``"fixed_sech2"``.
        assume_isothermal: If True, drop ∂σ²/∂z in the Jeans estimate so that a
            steady mixed population exhibits a vertical-dispersion-gradient bias.
        du_z_dphi_kms_per_kpc: Physical azimuthal gradient (1/R) ∂u_z/∂φ of mean
            vertical velocity in km/s/kpc.
        du_z_dr_kms_per_kpc: Radial gradient ∂u_z/∂R of mean vertical velocity
            in km/s/kpc.
        kick: Optional disequilibrium kick applied at t = 0.
        disequilibrium_time_myr: Snapshot time after the kick in Myr.
    """

    name: str
    potential: DiscHaloPotential
    cold: PopulationSpec
    hot: PopulationSpec
    heights_pc: tuple[float, ...] = DEFAULT_HEIGHTS_PC
    radius_pc: float = 8122.0
    v_c_kms: float = 229.0
    disc_mass_scale_length_pc: float = 2600.0
    halo_scale_length_pc: float = 16000.0
    tilt_alignment_true: float = 1.0
    tilt_alignment_model: float = 0.0
    density_law_mode: str = "none"
    assume_isothermal: bool = False
    du_z_dphi_kms_per_kpc: float = 0.0
    du_z_dr_kms_per_kpc: float = 0.0
    kick: Kick | None = None
    disequilibrium_time_myr: float = 150.0


@dataclass(frozen=True)
class PrecomputedDisequilibrium:
    """Noise-free kicked phase-space snapshots normalised to midplane ν = 1.

    ``populations.isothermal`` returns a peak density of 1 rather than unit
    midplane number density. Dividing each component by √(2π) σ ensures that
    ``mixing_fraction`` is the exact midplane star fraction.
    """

    heights_pc: NDArray[np.float64]
    velocities: NDArray[np.float64]
    dz: float
    f_cold: NDArray[np.float64]
    f_hot: NDArray[np.float64]


def precompute_disequilibrium(
    scenario: MockScenario, grid: Grid | None = None
) -> PrecomputedDisequilibrium:
    """Simulate cold and hot kicked snapshots once for reuse across subsets.

    Args:
        scenario: Mock scenario with a kick (or steady if ``kick is None``).
        grid: Optional numerical grid. By default uses ``t_max = t_output =
            scenario.disequilibrium_time_myr``.
    """
    kick = no_kick if scenario.kick is None else scenario.kick
    t = scenario.disequilibrium_time_myr
    run_grid = (
        Grid(t_max=t, t_output=t)
        if grid is None
        else Grid(
            v_max=grid.v_max,
            n_v=grid.n_v,
            dz=grid.dz,
            dt=grid.dt,
            t_max=t,
            t_output=t,
        )
    )
    heights = np.asarray(scenario.heights_pc, dtype=float)
    snap_cold = simulate(
        scenario.cold.sigma_z_kms, kick, scenario.potential, heights, run_grid
    )
    snap_hot = simulate(
        scenario.hot.sigma_z_kms, kick, scenario.potential, heights, run_grid
    )
    # Normalise each component so ∫ f_k(0, v) dv = 1 in equilibrium.
    norm_cold = math.sqrt(2.0 * math.pi) * scenario.cold.sigma_z_kms * KMS_TO_PC_PER_MYR
    norm_hot = math.sqrt(2.0 * math.pi) * scenario.hot.sigma_z_kms * KMS_TO_PC_PER_MYR
    return PrecomputedDisequilibrium(
        heights_pc=heights,
        velocities=snap_cold.velocities,
        dz=snap_cold.dz,
        f_cold=np.asarray(snap_cold.f[-1] / norm_cold, dtype=float),
        f_hot=np.asarray(snap_hot.f[-1] / norm_hot, dtype=float),
    )


@dataclass(frozen=True)
class MockEvaluation:
    """Two-population estimates and cold-minus-hot differences across heights."""

    heights_pc: NDArray[np.float64]
    a_cold_kms_per_myr: NDArray[np.float64]
    a_hot_kms_per_myr: NDArray[np.float64]
    delta_a_kms_per_myr: NDArray[np.float64]
    sigma_cold_msun_pc2: NDArray[np.float64]
    sigma_hot_msun_pc2: NDArray[np.float64]
    delta_sigma_msun_pc2: NDArray[np.float64]
    rho_cold_msun_pc3: NDArray[np.float64]
    rho_hot_msun_pc3: NDArray[np.float64]
    delta_rho_msun_pc3: NDArray[np.float64]


def _make_evaluation(
    heights: NDArray[np.float64],
    a_cold: NDArray[np.float64],
    a_hot: NDArray[np.float64],
) -> MockEvaluation:
    sigma_cold = effective_surface_density(a_cold)
    sigma_hot = effective_surface_density(a_hot)
    rho_cold = mean_slab_density(a_cold, heights)
    rho_hot = mean_slab_density(a_hot, heights)
    return MockEvaluation(
        heights_pc=heights,
        a_cold_kms_per_myr=a_cold,
        a_hot_kms_per_myr=a_hot,
        delta_a_kms_per_myr=a_cold - a_hot,
        sigma_cold_msun_pc2=sigma_cold,
        sigma_hot_msun_pc2=sigma_hot,
        delta_sigma_msun_pc2=sigma_cold - sigma_hot,
        rho_cold_msun_pc3=rho_cold,
        rho_hot_msun_pc3=rho_hot,
        delta_rho_msun_pc3=rho_cold - rho_hot,
    )


def _steady_moments(
    heights: NDArray[np.float64],
    potential: DiscHaloPotential,
    sigma_main_kms: float,
    sigma_contam_kms: float,
    f_mix: float,
) -> tuple[
    NDArray[np.float64],
    NDArray[np.float64],
    NDArray[np.float64],
    NDArray[np.float64],
]:
    """Analytic (nu, dln_nu_dz, sigma2, dsigma2_dz) in internal units."""
    phi = potential.potential(heights)
    acc = potential.acceleration(heights)
    s1_sq = (sigma_main_kms * KMS_TO_PC_PER_MYR) ** 2
    s2_sq = (sigma_contam_kms * KMS_TO_PC_PER_MYR) ** 2
    nu1 = np.exp(-phi / s1_sq)
    nu2 = np.exp(-phi / s2_sq)
    w1 = (1.0 - f_mix) * nu1
    w2 = f_mix * nu2
    nu = w1 + w2
    p1 = w1 / nu
    p2 = w2 / nu
    dln1 = acc / s1_sq
    dln2 = acc / s2_sq
    dln_nu_dz = p1 * dln1 + p2 * dln2
    sigma2 = p1 * s1_sq + p2 * s2_sq
    dsigma2_dz = (s1_sq - s2_sq) * p1 * p2 * (dln1 - dln2)
    return nu, dln_nu_dz, sigma2, dsigma2_dz


def _diseq_moments(
    f_main: NDArray[np.float64],
    f_contam: NDArray[np.float64],
    velocities: NDArray[np.float64],
    dz: float,
    f_mix: float,
) -> tuple[
    NDArray[np.float64],
    NDArray[np.float64],
    NDArray[np.float64],
    NDArray[np.float64],
]:
    """Finite-difference (nu, dln_nu_dz, sigma2, dsigma2_dz) from snapshots."""
    f = (1.0 - f_mix) * f_main + f_mix * f_contam
    dv = float(velocities[1] - velocities[0])
    number = f.sum(axis=-1) * dv
    flow = (f * velocities).sum(axis=-1) * dv
    mean_v = flow / number
    second = (f * velocities**2).sum(axis=-1) * dv
    variance = second / number - mean_v**2
    nu_c = number[:, 1]
    dln_nu_dz = (np.log(number[:, 2]) - np.log(number[:, 0])) / (2.0 * dz)
    sigma2_c = variance[:, 1]
    dsigma2_dz = (variance[:, 2] - variance[:, 0]) / (2.0 * dz)
    return nu_c, dln_nu_dz, sigma2_c, dsigma2_dz


def _apply_density_law(
    heights: NDArray[np.float64],
    nu: NDArray[np.float64],
    dln_nu_true: NDArray[np.float64],
    mode: str,
    scale_height_pc: float,
    active: bool,
) -> NDArray[np.float64]:
    """Return the density slope ∂ln ν/∂z used by the estimator."""
    if not active or mode == "none":
        return dln_nu_true
    if mode == "fixed_exponential":
        return np.full_like(heights, -1.0 / scale_height_pc)
    if mode == "fixed_sech2":
        return np.asarray(-np.tanh(heights / (2.0 * scale_height_pc)) / scale_height_pc)
    if mode == "fitted_exponential":
        design = np.column_stack([np.ones_like(heights), heights])
        slope = float(np.linalg.lstsq(design, np.log(nu), rcond=None)[0][1])
        return np.full_like(heights, slope)
    raise ValueError(f"unknown density_law_mode: {mode!r}")


def _radius_effect_terms(
    scenario: MockScenario,
    pop: PopulationSpec,
    heights: NDArray[np.float64],
    active: frozenset[str],
) -> NDArray[np.float64]:
    """Return acceleration difference (km/s/Myr) from population mean radius offset."""
    out = np.zeros_like(heights)
    if "scale_lengths" not in active or pop.mean_radius_offset_pc == 0.0:
        return out
    disc_pot = DiscHaloPotential(
        scenario.potential.surface_density,
        scenario.potential.scale_height,
        0.0,
    )
    halo_pot = DiscHaloPotential(
        0.0, scenario.potential.scale_height, scenario.potential.halo_density
    )
    offset = Measured(pop.mean_radius_offset_pc, 0.0)
    part_lengths = (
        Measured(scenario.disc_mass_scale_length_pc, 0.0),
        Measured(scenario.halo_scale_length_pc, 0.0),
    )
    for idx, z_pc in enumerate(heights):
        parts = (
            float(disc_pot.acceleration(z_pc)) / KMS_TO_PC_PER_MYR,
            float(halo_pot.acceleration(z_pc)) / KMS_TO_PC_PER_MYR,
        )
        out[idx] = radius_effect(parts, offset, part_lengths)[0]
    return out


def _tilt_and_radius_error(
    scenario: MockScenario,
    pop: PopulationSpec,
    heights: NDArray[np.float64],
    active: frozenset[str],
) -> NDArray[np.float64]:
    """Return error (estimate minus reference truth) from tilt and radius."""
    use_tilt = "tilt" in active
    use_scales = "scale_lengths" in active
    if not (use_tilt or use_scales):
        return np.zeros_like(heights)

    r_pop = scenario.radius_pc + (pop.mean_radius_offset_pc if use_scales else 0.0)
    true_lengths = ScaleLengths(
        Measured(pop.h_density_true_pc, 0.0), Measured(pop.h_cross_true_pc, 0.0)
    )
    model_lengths = (
        ScaleLengths(
            Measured(pop.h_density_assumed_pc, 0.0),
            Measured(pop.h_cross_assumed_pc, 0.0),
        )
        if use_scales
        else true_lengths
    )
    align_model = (
        scenario.tilt_alignment_model if use_tilt else scenario.tilt_alignment_true
    )

    cross_unit = aligned_cross_term(
        pop.sigma_r_kms**2, pop.sigma_z_kms**2, r_pop, heights
    )
    out = np.zeros_like(heights)
    for idx, c_val in enumerate(cross_unit):
        t_true = tilt_term(
            Measured(float(scenario.tilt_alignment_true * c_val), 0.0),
            r_pop,
            true_lengths,
        )[0]
        t_model = tilt_term(
            Measured(float(align_model * c_val), 0.0), r_pop, model_lengths
        )[0]
        out[idx] = t_model - t_true

    return out + _radius_effect_terms(scenario, pop, heights, active)


def _non_tilt_systematic_terms(
    scenario: MockScenario,
    pop: PopulationSpec,
    heights: NDArray[np.float64],
    active: frozenset[str],
) -> NDArray[np.float64]:
    """Return additive error terms from radius offset, 1D approx and rotation."""
    err = _radius_effect_terms(scenario, pop, heights, active)
    if "one_d_approximation" in active:
        adv_r = (
            pop.u_r_kms * scenario.du_z_dr_kms_per_kpc / 1000.0
        ) * KMS_TO_PC_PER_MYR
        adv_phi = (
            pop.u_phi_kms * scenario.du_z_dphi_kms_per_kpc / 1000.0
        ) * KMS_TO_PC_PER_MYR
        cov_phi = (pop.sigma_phi_z_gradient_kms2_per_kpc / 1000.0) * KMS_TO_PC_PER_MYR
        err = err - (adv_r + adv_phi + cov_phi)
    if "rotation_curve" in active:
        r_pop = scenario.radius_pc + (
            pop.mean_radius_offset_pc if "scale_lengths" in active else 0.0
        )
        err = err + rotation_curve_acceleration_shift(
            scenario.v_c_kms,
            r_pop,
            heights,
            pop.rotation_slope_error_kms_per_kpc,
            pop.rotation_slope_z_grad_kms_per_kpc2,
        )
    return err


def _extra_systematic_terms(
    scenario: MockScenario,
    pop: PopulationSpec,
    heights: NDArray[np.float64],
    active: frozenset[str],
) -> NDArray[np.float64]:
    """Return additive error terms from tilt, scales, 1D approx and rotation."""
    return (
        _tilt_and_radius_error(scenario, pop, heights, active)
        - _radius_effect_terms(scenario, pop, heights, active)
        + _non_tilt_systematic_terms(scenario, pop, heights, active)
    )


def _evaluate_smooth_population(
    scenario: MockScenario,
    pop: PopulationSpec,
    contam: PopulationSpec,
    active: frozenset[str],
    f_main: NDArray[np.float64] | None,
    f_contam: NDArray[np.float64] | None,
    velocities: NDArray[np.float64] | None,
    dz: float,
) -> NDArray[np.float64]:
    """Evaluate one population's inferred acceleration in km/s/Myr."""
    heights = np.asarray(scenario.heights_pc, dtype=float)
    f_mix = pop.mixing_fraction if "mixed_populations" in active else 0.0
    if (
        "disequilibrium" in active
        and scenario.kick is not None
        and f_main is not None
        and f_contam is not None
        and velocities is not None
    ):
        nu, dln_nu, sigma2, dsigma2 = _diseq_moments(
            f_main, f_contam, velocities, dz, f_mix
        )
    else:
        nu, dln_nu, sigma2, dsigma2 = _steady_moments(
            heights, scenario.potential, pop.sigma_z_kms, contam.sigma_z_kms, f_mix
        )

    sel_slope = (
        pop.selection_gradient_per_kpc / 1000.0 if "selection" in active else 0.0
    )
    nu_obs = nu * np.exp(sel_slope * heights)
    dln_nu_obs = dln_nu + sel_slope
    dln_nu_used = _apply_density_law(
        heights,
        nu_obs,
        dln_nu_obs,
        scenario.density_law_mode,
        pop.assumed_scale_height_pc,
        active="density_law" in active,
    )

    grad_sigma2 = np.zeros_like(sigma2) if scenario.assume_isothermal else dsigma2
    a_kms_per_myr = (sigma2 * dln_nu_used + grad_sigma2) / KMS_TO_PC_PER_MYR
    return np.asarray(
        a_kms_per_myr + _extra_systematic_terms(scenario, pop, heights, active),
        dtype=float,
    )


def evaluate_mock_scenario(
    scenario: MockScenario,
    active: frozenset[str],
    precomputed_diseq: PrecomputedDisequilibrium | None = None,
) -> MockEvaluation:
    """Evaluate a smooth noise-free synthetic scenario for one subset of causes.

    Args:
        scenario: Mock scenario specification.
        active: Subset of ``CAUSE_NAMES`` currently turned on.
        precomputed_diseq: Optional precomputed kicked snapshots. If omitted
            and ``"disequilibrium"`` is active with a kick, snapshots are
            simulated on demand.
    """
    if "disequilibrium" in active and scenario.kick is not None:
        diseq = (
            precompute_disequilibrium(scenario)
            if precomputed_diseq is None
            else precomputed_diseq
        )
        f_cold: NDArray[np.float64] | None = diseq.f_cold
        f_hot: NDArray[np.float64] | None = diseq.f_hot
        vels: NDArray[np.float64] | None = diseq.velocities
        dz = diseq.dz
    else:
        f_cold = f_hot = vels = None
        dz = 2.0

    a_cold = _evaluate_smooth_population(
        scenario, scenario.cold, scenario.hot, active, f_cold, f_hot, vels, dz
    )
    a_hot = _evaluate_smooth_population(
        scenario, scenario.hot, scenario.cold, active, f_hot, f_cold, vels, dz
    )
    return _make_evaluation(np.asarray(scenario.heights_pc, dtype=float), a_cold, a_hot)


def evaluate_mock_disagreement(
    scenario: MockScenario,
    active: frozenset[str],
    observable: str = "acceleration",
    precomputed_diseq: PrecomputedDisequilibrium | None = None,
) -> NDArray[np.float64]:
    """Evaluate cold-minus-hot disagreement for one observable across heights.

    Args:
        scenario: Mock scenario specification.
        active: Active subset of causes.
        observable: One of ``"acceleration"``, ``"surface_density"`` or
            ``"slab_density"``.
        precomputed_diseq: Optional precomputed kicked snapshots.
    """
    ev = evaluate_mock_scenario(scenario, active, precomputed_diseq=precomputed_diseq)
    if observable == "acceleration":
        return ev.delta_a_kms_per_myr
    if observable == "surface_density":
        return ev.delta_sigma_msun_pc2
    if observable == "slab_density":
        return ev.delta_rho_msun_pc3
    raise ValueError(f"unknown observable: {observable!r}")


def _column_integral(sigma_kms: float, potential: DiscHaloPotential) -> float:
    """Return ∫ exp(-Φ(z)/σ²) dz over all z in pc."""
    sigma = sigma_kms * KMS_TO_PC_PER_MYR
    for z_max in 1000.0 * 2.0 ** np.arange(10):
        if float(potential.potential(z_max)) > 40.0 * sigma**2:
            grid = np.linspace(-z_max, z_max, 20_001)
            density = np.exp(-potential.potential(grid) / sigma**2)
            return float(np.trapezoid(density, grid))
    raise ValueError(f"potential does not confine stars of {sigma_kms} km/s")


def _column_mixing_probability(
    f_midplane: float,
    sigma_main_kms: float,
    sigma_contam_kms: float,
    potential: DiscHaloPotential,
) -> float:
    """Convert midplane contaminant fraction to full-column star probability."""
    if f_midplane <= 0.0:
        return 0.0
    if f_midplane >= 1.0:
        return 1.0
    i_main = _column_integral(sigma_main_kms, potential)
    i_contam = _column_integral(sigma_contam_kms, potential)
    num = f_midplane * i_contam
    den = (1.0 - f_midplane) * i_main + num
    return num / den


@dataclass(frozen=True)
class StarMockSample:
    """Star catalogues for one finite-star realisation.

    Every subset of causes reuses these catalogues and uniforms, so differences
    between subsets carry less noise. The steady and kicked catalogues are
    independent draws. Radial velocities in km/s are drawn correlated with
    vertical velocities using ``aligned_cross_term``. A mixed population takes
    its contaminants from the other population's catalogue, so the two mixtures
    share some stars.
    """

    cold_steady: Stars
    hot_steady: Stars
    cold_kicked: Stars
    hot_kicked: Stars
    vr_cold_steady_kms: NDArray[np.float64]
    vr_hot_steady_kms: NDArray[np.float64]
    vr_cold_kicked_kms: NDArray[np.float64]
    vr_hot_kicked_kms: NDArray[np.float64]
    mix_u_cold: NDArray[np.float64]
    mix_u_hot: NDArray[np.float64]
    sel_u_cold: NDArray[np.float64]
    sel_u_hot: NDArray[np.float64]


def _draw_correlated_vr_kms(
    stars: Stars,
    pop: PopulationSpec,
    radius_pc: float,
    tilt_alignment: float,
    rng: np.random.Generator,
) -> NDArray[np.float64]:
    """Draw radial velocities correlated with vertical velocities in km/s.

    The target covariance is ``tilt_alignment * aligned_cross_term``. The
    correlation coefficient is clipped to ``[-0.999, 0.999]`` so extreme-tail
    stars near ``|z| ~ R`` (where ``tan(2 arctan(z/R))`` diverges) remain finite
    while all reporting windows stay exact.
    """
    vz_kms = stars.v / KMS_TO_PC_PER_MYR
    c_target = tilt_alignment * aligned_cross_term(
        pop.sigma_r_kms**2, pop.sigma_z_kms**2, radius_pc, stars.z
    )
    rho = np.clip(c_target / (pop.sigma_r_kms * pop.sigma_z_kms), -0.999, 0.999)
    indep = rng.normal(0.0, 1.0, stars.z.size)
    return np.asarray(
        (pop.sigma_r_kms / pop.sigma_z_kms) * rho * vz_kms
        + pop.sigma_r_kms * np.sqrt(1.0 - rho**2) * indep,
        dtype=float,
    )


def draw_star_mock_sample(
    scenario: MockScenario, n_stars: int, rng: np.random.Generator
) -> StarMockSample:
    """Draw steady and kicked catalogues with correlated radial velocities."""
    cold_steady = draw_isothermal(
        n_stars, scenario.cold.sigma_z_kms, scenario.potential, rng
    )
    hot_steady = draw_isothermal(
        n_stars, scenario.hot.sigma_z_kms, scenario.potential, rng
    )
    vr_cold_steady_kms = _draw_correlated_vr_kms(
        cold_steady,
        scenario.cold,
        scenario.radius_pc,
        scenario.tilt_alignment_true,
        rng,
    )
    vr_hot_steady_kms = _draw_correlated_vr_kms(
        hot_steady,
        scenario.hot,
        scenario.radius_pc,
        scenario.tilt_alignment_true,
        rng,
    )
    if scenario.kick is None:
        cold_kicked = cold_steady
        hot_kicked = hot_steady
        vr_cold_kicked_kms = vr_cold_steady_kms
        vr_hot_kicked_kms = vr_hot_steady_kms
    else:
        cold_kicked = make_mock(
            n_stars,
            scenario.cold.sigma_z_kms,
            scenario.kick,
            scenario.potential,
            scenario.disequilibrium_time_myr,
            rng,
        )
        hot_kicked = make_mock(
            n_stars,
            scenario.hot.sigma_z_kms,
            scenario.kick,
            scenario.potential,
            scenario.disequilibrium_time_myr,
            rng,
        )
        vr_cold_kicked_kms = _draw_correlated_vr_kms(
            cold_kicked,
            scenario.cold,
            scenario.radius_pc,
            scenario.tilt_alignment_true,
            rng,
        )
        vr_hot_kicked_kms = _draw_correlated_vr_kms(
            hot_kicked,
            scenario.hot,
            scenario.radius_pc,
            scenario.tilt_alignment_true,
            rng,
        )
    return StarMockSample(
        cold_steady=cold_steady,
        hot_steady=hot_steady,
        cold_kicked=cold_kicked,
        hot_kicked=hot_kicked,
        vr_cold_steady_kms=vr_cold_steady_kms,
        vr_hot_steady_kms=vr_hot_steady_kms,
        vr_cold_kicked_kms=vr_cold_kicked_kms,
        vr_hot_kicked_kms=vr_hot_kicked_kms,
        mix_u_cold=rng.random(n_stars),
        mix_u_hot=rng.random(n_stars),
        sel_u_cold=rng.random(n_stars),
        sel_u_hot=rng.random(n_stars),
    )


def _selection_keep_mask(
    z: NDArray[np.float64],
    uniforms: NDArray[np.float64],
    gradient_per_kpc: float,
) -> NDArray[np.bool_]:
    """Return boolean mask thinning stars with exp(g |z| / 1000) <= 1."""
    if gradient_per_kpc == 0.0:
        return np.ones(z.size, dtype=bool)
    exponent = gradient_per_kpc * np.abs(z) / 1000.0
    prob = np.exp(exponent - float(np.max(exponent)))
    return np.asarray(uniforms < prob, dtype=bool)


def _empirical_density_law_estimate(
    stars: Stars,
    heights: NDArray[np.float64],
    half_width: float,
    mode: str,
    scale_height_pc: float,
    assume_isothermal: bool,
) -> NDArray[np.float64]:
    """Estimate acceleration from empirical σ²(z) and an assumed density law.

    The mean flow is fitted on each side of the plane separately, then the two
    sides are averaged. Breathing moves the sides in opposite directions, so one
    fit to both would count the flow as velocity dispersion.
    """
    abs_z = np.abs(stars.z)
    sigma2 = np.zeros_like(heights)
    dsigma2 = np.zeros_like(heights)
    counts = np.zeros_like(heights)
    for idx, h in enumerate(heights):
        near = np.abs(abs_z - h) < half_width
        for side in (stars.z > 0, stars.z < 0):
            inside = near & side
            z_in = abs_z[inside] - h
            if z_in.size < 3:
                raise ValueError(
                    f"fewer than three stars within {half_width} pc of {h} pc"
                )
            v_in = stars.v[inside]
            design = np.column_stack([np.ones_like(z_in), z_in])
            v_res = v_in - design @ np.linalg.lstsq(design, v_in, rcond=None)[0]
            coeffs = np.linalg.lstsq(design, v_res**2, rcond=None)[0]
            sigma2[idx] += 0.5 * max(float(coeffs[0]), 0.0)
            dsigma2[idx] += 0.5 * float(coeffs[1])
            counts[idx] += z_in.size
    dln_nu = _apply_density_law(
        heights,
        counts,
        np.zeros_like(heights),
        mode,
        scale_height_pc,
        active=True,
    )
    grad = np.zeros_like(heights) if assume_isothermal else dsigma2
    return np.asarray((sigma2 * dln_nu + grad) / KMS_TO_PC_PER_MYR, dtype=float)


def _jeans_side_with_influence(
    z: NDArray[np.float64],
    v: NDArray[np.float64],
    keep: NDArray[np.bool_],
    height: float,
    half_width: float,
) -> tuple[float, NDArray[np.float64], NDArray[np.bool_]]:
    """Run ``jeans_from_stars`` on one side and return star-level influence."""
    inside = keep & (np.abs(z - height) < half_width)
    if np.count_nonzero(inside) < 3:
        raise ValueError(
            f"fewer than three stars within {half_width} pc of {height} pc"
        )
    z_in = z[inside]
    v_in = v[inside]
    design = np.column_stack([np.ones_like(z_in), (z_in - height) / half_width])
    v_res = v_in - design @ np.linalg.lstsq(design, v_in, rcond=None)[0]
    kernel, slope = _window(z_in, height, half_width)
    pull = -(v_res**2) * slope
    k_sum = float(kernel.sum())
    est = float(pull.sum() / k_sum)
    psi_in = (pull - est * kernel) / k_sum
    return est, psi_in, inside


def _jeans_two_sided_with_influence(
    z: NDArray[np.float64],
    v: NDArray[np.float64],
    keep: NDArray[np.bool_],
    heights: NDArray[np.float64],
    half_width: float,
) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    """Compute two-sided ``jeans_from_stars`` acceleration and influence (km/s/Myr)."""
    out = np.zeros(heights.size, dtype=float)
    psi = np.zeros((heights.size, z.size), dtype=float)
    scale = 0.5 / KMS_TO_PC_PER_MYR
    for idx, h in enumerate(heights):
        a_n, psi_n, in_n = _jeans_side_with_influence(z, v, keep, float(h), half_width)
        a_s, psi_s, in_s = _jeans_side_with_influence(z, v, keep, float(-h), half_width)
        out[idx] = scale * (a_n - a_s)
        psi[idx, in_n] += scale * psi_n
        psi[idx, in_s] -= scale * psi_s
    return out, psi


def _cross_side_with_influence(
    z: NDArray[np.float64],
    vz_kms: NDArray[np.float64],
    vr_kms: NDArray[np.float64],
    keep: NDArray[np.bool_],
    height: float,
    half_width: float,
) -> tuple[Measured, NDArray[np.float64], NDArray[np.bool_]]:
    """Estimate radial-vertical covariance and star-level influence on one side."""
    inside = keep & (np.abs(z - height) < half_width)
    if np.count_nonzero(inside) < 3:
        raise ValueError(
            f"fewer than three stars within {half_width} pc of {height} pc"
        )
    z_in = z[inside]
    vr_res = remove_flow(vr_kms[inside], [z_in])
    vz_res = remove_flow(vz_kms[inside], [z_in])
    prod = vr_res * vz_res
    cov = window_mean(prod, z_in, height, half_width)
    kernel, _ = _window(z_in, height, half_width)
    psi_in = kernel * (prod - cov.value) / float(kernel.sum())
    return cov, psi_in, inside


def _empirical_tilt_error_with_influence(
    scenario: MockScenario,
    pop: PopulationSpec,
    z: NDArray[np.float64],
    v: NDArray[np.float64],
    vr_kms: NDArray[np.float64],
    keep: NDArray[np.bool_],
    heights: NDArray[np.float64],
    active: frozenset[str],
    half_width: float,
) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    """Estimate tilt error (estimate minus truth) and star influence from stars."""
    out = np.zeros(heights.size, dtype=float)
    psi = np.zeros((heights.size, z.size), dtype=float)
    use_tilt = "tilt" in active
    use_scales = "scale_lengths" in active
    if not (use_tilt or use_scales):
        return out, psi

    align_true = scenario.tilt_alignment_true
    align_model = scenario.tilt_alignment_model if use_tilt else align_true
    if not use_scales and align_model == align_true:
        return out, psi

    r_pop = scenario.radius_pc + (pop.mean_radius_offset_pc if use_scales else 0.0)
    true_lengths = ScaleLengths(
        Measured(pop.h_density_true_pc, 0.0), Measured(pop.h_cross_true_pc, 0.0)
    )
    model_lengths = (
        ScaleLengths(
            Measured(pop.h_density_assumed_pc, 0.0),
            Measured(pop.h_cross_assumed_pc, 0.0),
        )
        if use_scales
        else true_lengths
    )
    factor_true = (
        1.0 / r_pop - 1.0 / true_lengths.density.value - 1.0 / true_lengths.cross.value
    )
    factor_model = (
        1.0 / r_pop
        - 1.0 / model_lengths.density.value
        - 1.0 / model_lengths.cross.value
    )
    vz_kms = v / KMS_TO_PC_PER_MYR
    for idx, h in enumerate(heights):
        c_n, psi_n, in_n = _cross_side_with_influence(
            z, vz_kms, vr_kms, keep, float(h), half_width
        )
        c_s, psi_s, in_s = _cross_side_with_influence(
            z, vz_kms, vr_kms, keep, float(-h), half_width
        )
        c_2s = 0.5 * (c_n.value - c_s.value)
        c_2s_err = 0.5 * math.hypot(c_n.error, c_s.error)
        psi[idx, in_n] += 0.5 * psi_n
        psi[idx, in_s] -= 0.5 * psi_s

        t_true = tilt_term(Measured(c_2s, c_2s_err), r_pop, true_lengths)[0]
        if align_true != 0.0:
            ratio = align_model / align_true
            t_model = tilt_term(
                Measured(ratio * c_2s, abs(ratio) * c_2s_err), r_pop, model_lengths
            )[0]
            net_factor = (ratio * factor_model - factor_true) * KMS_TO_PC_PER_MYR
        else:
            c_unit = float(
                aligned_cross_term(
                    pop.sigma_r_kms**2, pop.sigma_z_kms**2, r_pop, float(h)
                )
            )
            t_model = tilt_term(
                Measured(align_model * c_unit, 0.0), r_pop, model_lengths
            )[0]
            net_factor = -factor_true * KMS_TO_PC_PER_MYR
        out[idx] = t_model - t_true
        psi[idx] *= net_factor
    return out, psi


def _evaluate_star_population_with_influence(
    scenario: MockScenario,
    pop: PopulationSpec,
    main_stars: Stars,
    main_vr_kms: NDArray[np.float64],
    sel_u: NDArray[np.float64],
    active: frozenset[str],
    half_width: float,
) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    """Evaluate one unmixed, free-density finite-star population and its influence."""
    heights = np.asarray(scenario.heights_pc, dtype=float)
    sel_grad = pop.selection_gradient_per_kpc if "selection" in active else 0.0
    keep = _selection_keep_mask(main_stars.z, sel_u, sel_grad)
    a_base, psi_base = _jeans_two_sided_with_influence(
        main_stars.z, main_stars.v, keep, heights, half_width
    )
    a_tilt, psi_tilt = _empirical_tilt_error_with_influence(
        scenario,
        pop,
        main_stars.z,
        main_stars.v,
        main_vr_kms,
        keep,
        heights,
        active,
        half_width,
    )
    a_total = (
        a_base + a_tilt + _non_tilt_systematic_terms(scenario, pop, heights, active)
    )
    return a_total, psi_base + psi_tilt


def _evaluate_star_population(
    scenario: MockScenario,
    pop: PopulationSpec,
    contam: PopulationSpec,
    main_stars: Stars,
    contam_stars: Stars,
    main_vr_kms: NDArray[np.float64],
    contam_vr_kms: NDArray[np.float64],
    mix_u: NDArray[np.float64],
    sel_u: NDArray[np.float64],
    active: frozenset[str],
    half_width: float,
) -> NDArray[np.float64]:
    """Evaluate one finite-star population with empirical tilt from stars."""
    heights = np.asarray(scenario.heights_pc, dtype=float)
    if "mixed_populations" in active and pop.mixing_fraction > 0.0:
        p_col = _column_mixing_probability(
            pop.mixing_fraction, pop.sigma_z_kms, contam.sigma_z_kms, scenario.potential
        )
        take_contam = mix_u < p_col
        stars = Stars(
            np.where(take_contam, contam_stars.z, main_stars.z),
            np.where(take_contam, contam_stars.v, main_stars.v),
        )
        vr_kms = np.where(take_contam, contam_vr_kms, main_vr_kms)
    else:
        stars = main_stars
        vr_kms = main_vr_kms

    sel_grad = pop.selection_gradient_per_kpc if "selection" in active else 0.0
    keep = _selection_keep_mask(stars.z, sel_u, sel_grad)

    if "density_law" in active and scenario.density_law_mode != "none":
        thinned = Stars(stars.z[keep], stars.v[keep])
        a_base = _empirical_density_law_estimate(
            thinned,
            heights,
            half_width,
            scenario.density_law_mode,
            pop.assumed_scale_height_pc,
            scenario.assume_isothermal,
        )
    else:
        a_base = np.zeros_like(heights)
        z_kept = stars.z[keep]
        v_kept = stars.v[keep]
        for idx, h in enumerate(heights):
            a_north, _ = jeans_from_stars(z_kept, v_kept, float(h), half_width)
            a_south, _ = jeans_from_stars(z_kept, v_kept, float(-h), half_width)
            a_base[idx] = 0.5 * (a_north - a_south) / KMS_TO_PC_PER_MYR

    a_tilt, _ = _empirical_tilt_error_with_influence(
        scenario, pop, stars.z, stars.v, vr_kms, keep, heights, active, half_width
    )
    return np.asarray(
        a_base + a_tilt + _non_tilt_systematic_terms(scenario, pop, heights, active),
        dtype=float,
    )


def evaluate_star_mock_scenario(
    scenario: MockScenario,
    sample: StarMockSample,
    active: frozenset[str],
    window_half_width_pc: float = 150.0,
) -> MockEvaluation:
    """Evaluate a finite-star mock scenario for one subset of causes.

    Uses two-sided averaging ``(a(+z) - a(-z)) / 2`` from ``jeans_from_stars``
    so bulk vertical motions cancel to first order, matching model 9, and
    estimates the tilt term empirically from the stars' radial and vertical
    velocities.
    """
    use_diseq = "disequilibrium" in active
    cold_main = sample.cold_kicked if use_diseq else sample.cold_steady
    hot_main = sample.hot_kicked if use_diseq else sample.hot_steady
    cold_vr = sample.vr_cold_kicked_kms if use_diseq else sample.vr_cold_steady_kms
    hot_vr = sample.vr_hot_kicked_kms if use_diseq else sample.vr_hot_steady_kms
    a_cold = _evaluate_star_population(
        scenario,
        scenario.cold,
        scenario.hot,
        cold_main,
        hot_main,
        cold_vr,
        hot_vr,
        sample.mix_u_cold,
        sample.sel_u_cold,
        active,
        window_half_width_pc,
    )
    a_hot = _evaluate_star_population(
        scenario,
        scenario.hot,
        scenario.cold,
        hot_main,
        cold_main,
        hot_vr,
        cold_vr,
        sample.mix_u_hot,
        sample.sel_u_hot,
        active,
        window_half_width_pc,
    )
    return _make_evaluation(np.asarray(scenario.heights_pc, dtype=float), a_cold, a_hot)


@dataclass(frozen=True)
class StarShapleyEstimate:
    """Finite-star Shapley budget with single-sample first-order standard errors."""

    budget: ShapleyBudget
    baseline_se: NDArray[np.float64]
    shapley_se: NDArray[np.float64]


def star_shapley_budget_with_errors(
    scenario: MockScenario,
    sample: StarMockSample,
    causes: Sequence[str],
    window_half_width_pc: float = 150.0,
) -> StarShapleyEstimate:
    """Compute finite-star Shapley values and first-order single-sample SEs.

    Accumulates each star's linear influence function across all subsets of
    ``causes``, keeping independent steady and kicked catalogues separate so
    shared-catalogue covariance (for example between selection-on and
    selection-off) is propagated exactly to first order.
    """
    cause_tuple = tuple(causes)
    m = len(cause_tuple)
    if m == 0:
        raise ValueError("causes must be non-empty")
    if m > _MAX_SHAPLEY_CAUSES:
        raise ValueError(f"at most {_MAX_SHAPLEY_CAUSES} causes supported, got {m}")
    if "density_law" in cause_tuple and scenario.density_law_mode != "none":
        raise ValueError(
            "star_shapley_budget_with_errors does not support "
            "density_law_mode != 'none'"
        )
    if "mixed_populations" in cause_tuple:
        raise ValueError(
            "star_shapley_budget_with_errors does not support mixed_populations"
        )

    n_heights = len(scenario.heights_pc)
    cold_kicked_slot = 0 if sample.cold_kicked is sample.cold_steady else 2
    hot_kicked_slot = 1 if sample.hot_kicked is sample.hot_steady else 3
    cat_sizes = {
        0: sample.cold_steady.z.size,
        1: sample.hot_steady.z.size,
    }
    if cold_kicked_slot == 2:
        cat_sizes[2] = sample.cold_kicked.z.size
    if hot_kicked_slot == 3:
        cat_sizes[3] = sample.hot_kicked.z.size

    psi_base = {slot: np.zeros((n_heights, n)) for slot, n in cat_sizes.items()}
    psi_shap = {slot: np.zeros((m, n_heights, n)) for slot, n in cat_sizes.items()}

    m_fact = math.factorial(m)
    weights_in = [
        math.factorial(k - 1) * math.factorial(m - k) / m_fact for k in range(1, m + 1)
    ]
    weights_out = [
        -math.factorial(k) * math.factorial(m - k - 1) / m_fact for k in range(m)
    ]

    cached: dict[frozenset[str], NDArray[np.float64]] = {}
    for mask in range(1 << m):
        active = frozenset(cause_tuple[i] for i in range(m) if (mask >> i) & 1)
        use_diseq = "disequilibrium" in active
        c_slot = cold_kicked_slot if use_diseq else 0
        h_slot = hot_kicked_slot if use_diseq else 1
        c_stars = sample.cold_kicked if use_diseq else sample.cold_steady
        h_stars = sample.hot_kicked if use_diseq else sample.hot_steady
        c_vr = sample.vr_cold_kicked_kms if use_diseq else sample.vr_cold_steady_kms
        h_vr = sample.vr_hot_kicked_kms if use_diseq else sample.vr_hot_steady_kms

        a_cold, psi_cold = _evaluate_star_population_with_influence(
            scenario,
            scenario.cold,
            c_stars,
            c_vr,
            sample.sel_u_cold,
            active,
            window_half_width_pc,
        )
        a_hot, psi_hot = _evaluate_star_population_with_influence(
            scenario,
            scenario.hot,
            h_stars,
            h_vr,
            sample.sel_u_hot,
            active,
            window_half_width_pc,
        )
        cached[active] = a_cold - a_hot
        if mask == 0:
            psi_base[c_slot] += psi_cold
            psi_base[h_slot] -= psi_hot
        k = mask.bit_count()
        for i in range(m):
            coeff = weights_in[k - 1] if (mask >> i) & 1 else weights_out[k]
            psi_shap[c_slot][i] += coeff * psi_cold
            psi_shap[h_slot][i] -= coeff * psi_hot

    budget = shapley_budget(cause_tuple, lambda act: cached[act])
    base_var = np.zeros(n_heights, dtype=float)
    shap_var = np.zeros((n_heights, m), dtype=float)
    for slot in cat_sizes:
        base_var += np.sum(psi_base[slot] ** 2, axis=-1)
        shap_var += np.sum(psi_shap[slot] ** 2, axis=-1).T
    return StarShapleyEstimate(
        budget=budget,
        baseline_se=np.sqrt(base_var),
        shapley_se=np.sqrt(shap_var),
    )


@dataclass(frozen=True)
class PrecomputedWindowedDisequilibrium:
    """Noise-free kicked snapshots covering each reporting window."""

    heights_pc: NDArray[np.float64]
    window_half_width_pc: float
    cold_snapshots: tuple[Snapshots, ...]
    hot_snapshots: tuple[Snapshots, ...]


def precompute_windowed_disequilibrium(
    scenario: MockScenario,
    window_half_width_pc: float = 150.0,
    height_step_pc: float = 5.0,
    grid: Grid | None = None,
) -> PrecomputedWindowedDisequilibrium:
    """Simulate kicked snapshots across each window for ``window_average``."""
    kick = no_kick if scenario.kick is None else scenario.kick
    t = scenario.disequilibrium_time_myr
    run_grid = (
        Grid(t_max=t, t_output=t)
        if grid is None
        else Grid(
            v_max=grid.v_max,
            n_v=grid.n_v,
            dz=grid.dz,
            dt=grid.dt,
            t_max=t,
            t_output=t,
        )
    )
    n_heights = round(2.0 * window_half_width_pc / height_step_pc) + 1
    heights = np.asarray(scenario.heights_pc, dtype=float)
    cold_snaps = []
    hot_snaps = []
    for h in heights:
        z = np.linspace(
            float(h) - window_half_width_pc,
            float(h) + window_half_width_pc,
            n_heights,
        )
        cold_snaps.append(
            simulate(scenario.cold.sigma_z_kms, kick, scenario.potential, z, run_grid)
        )
        hot_snaps.append(
            simulate(scenario.hot.sigma_z_kms, kick, scenario.potential, z, run_grid)
        )
    return PrecomputedWindowedDisequilibrium(
        heights_pc=heights,
        window_half_width_pc=window_half_width_pc,
        cold_snapshots=tuple(cold_snaps),
        hot_snapshots=tuple(hot_snaps),
    )


def _windowed_tilt_error(
    scenario: MockScenario,
    pop: PopulationSpec,
    height: float,
    c_win: float,
    active: frozenset[str],
) -> float:
    """Return tilt error (estimate minus truth) from a window-averaged cross term."""
    use_tilt = "tilt" in active
    use_scales = "scale_lengths" in active
    align_true = scenario.tilt_alignment_true
    align_model = scenario.tilt_alignment_model if use_tilt else align_true
    if not (use_tilt or use_scales) or (not use_scales and align_model == align_true):
        return 0.0
    r_pop = scenario.radius_pc + (pop.mean_radius_offset_pc if use_scales else 0.0)
    true_lengths = ScaleLengths(
        Measured(pop.h_density_true_pc, 0.0), Measured(pop.h_cross_true_pc, 0.0)
    )
    model_lengths = (
        ScaleLengths(
            Measured(pop.h_density_assumed_pc, 0.0),
            Measured(pop.h_cross_assumed_pc, 0.0),
        )
        if use_scales
        else true_lengths
    )
    t_true = tilt_term(Measured(c_win, 0.0), r_pop, true_lengths)[0]
    if align_true != 0.0:
        c_model = (align_model / align_true) * c_win
    else:
        c_unit = float(
            aligned_cross_term(pop.sigma_r_kms**2, pop.sigma_z_kms**2, r_pop, height)
        )
        c_model = align_model * c_unit
    t_model = tilt_term(Measured(c_model, 0.0), r_pop, model_lengths)[0]
    return t_model - t_true


def _windowed_population_acceleration(
    scenario: MockScenario,
    pop: PopulationSpec,
    snaps: tuple[Snapshots, ...] | None,
    active: frozenset[str],
    half_width: float,
) -> NDArray[np.float64]:
    """Evaluate window-averaged acceleration (km/s/Myr) for one population."""
    heights = np.asarray(scenario.heights_pc, dtype=float)
    sel_slope = (
        pop.selection_gradient_per_kpc / 1000.0 if "selection" in active else 0.0
    )
    use_scales = "scale_lengths" in active
    r_pop = scenario.radius_pc + (pop.mean_radius_offset_pc if use_scales else 0.0)
    out = np.zeros_like(heights)
    use_diseq = "disequilibrium" in active and scenario.kick is not None
    for idx, h_val in enumerate(heights):
        h = float(h_val)
        if use_diseq and snaps is not None:
            snap = snaps[idx]
            if sel_slope != 0.0:
                z_off = (
                    snap.heights[:, None]
                    + np.array([-snap.dz, 0.0, snap.dz], dtype=float)[None, :]
                )
                scale = np.exp(sel_slope * (np.abs(z_off) - h))
                snap_obs = Snapshots(
                    f=snap.f * scale[None, :, :, None],
                    times=snap.times,
                    heights=snap.heights,
                    velocities=snap.velocities,
                    dz=snap.dz,
                )
            else:
                snap_obs = snap
            smooth = jeans_central(snap_obs.f, snap_obs.velocities, snap_obs.dz)
            a_base = (
                float(window_average(smooth, snap_obs, h, half_width)[-1])
                / KMS_TO_PC_PER_MYR
            )
            f_last = snap_obs.f[-1, :, 1, :]
            vels = snap_obs.velocities
            num = f_last.sum(axis=-1)
            mean_v = (f_last * vels).sum(axis=-1) / num
            var_z_kms2 = (
                (f_last * vels**2).sum(axis=-1) / num - mean_v**2
            ) / KMS_TO_PC_PER_MYR**2
            c_eff_z = (
                scenario.tilt_alignment_true
                * aligned_cross_term(
                    pop.sigma_r_kms**2, pop.sigma_z_kms**2, r_pop, snap_obs.heights
                )
                * (var_z_kms2 / pop.sigma_z_kms**2)
            )
            c_win = float(window_average(c_eff_z, snap_obs, h, half_width)[-1])
        else:
            z = np.linspace(h - half_width, h + half_width, 2001)
            phi = scenario.potential.potential(z)
            sigma = pop.sigma_z_kms * KMS_TO_PC_PER_MYR
            w = _window(z, h, half_width)[0] * np.exp(
                -(phi - phi.min()) / sigma**2 + sel_slope * (np.abs(z) - h)
            )
            a_win = (
                w
                * (
                    scenario.potential.acceleration(z)
                    + sel_slope * np.sign(z) * sigma**2
                )
            ).sum() / w.sum()
            a_base = float(a_win) / KMS_TO_PC_PER_MYR
            c_true_z = scenario.tilt_alignment_true * aligned_cross_term(
                pop.sigma_r_kms**2, pop.sigma_z_kms**2, r_pop, z
            )
            c_win = float((w * c_true_z).sum() / w.sum())

        out[idx] = a_base + _windowed_tilt_error(scenario, pop, h, c_win, active)
    return out + _non_tilt_systematic_terms(scenario, pop, heights, active)


def evaluate_windowed_mock_disagreement(
    scenario: MockScenario,
    active: frozenset[str],
    window_half_width_pc: float = 150.0,
    precomputed: PrecomputedWindowedDisequilibrium | None = None,
) -> NDArray[np.float64]:
    """Evaluate window-averaged cold-minus-hot acceleration truth (km/s/Myr).

    Steady components are integrated over the ``jeans_from_stars`` window
    kernel. Kicked disequilibrium components use ``window_average`` on simulated
    phase-space snapshots spanning each reporting window.
    """
    use_diseq = "disequilibrium" in active and scenario.kick is not None
    if use_diseq:
        win = (
            precompute_windowed_disequilibrium(scenario, window_half_width_pc)
            if precomputed is None
            else precomputed
        )
        cold_snaps: tuple[Snapshots, ...] | None = win.cold_snapshots
        hot_snaps: tuple[Snapshots, ...] | None = win.hot_snapshots
    else:
        cold_snaps = hot_snaps = None
    a_cold = _windowed_population_acceleration(
        scenario, scenario.cold, cold_snaps, active, window_half_width_pc
    )
    a_hot = _windowed_population_acceleration(
        scenario, scenario.hot, hot_snaps, active, window_half_width_pc
    )
    return a_cold - a_hot


def _base_populations() -> tuple[PopulationSpec, PopulationSpec]:
    """Return canonical thin-disc (20 km/s) and thick-disc (37 km/s) specs."""
    cold = PopulationSpec(
        sigma_z_kms=20.0,
        sigma_r_kms=34.0,
        u_phi_kms=220.0,
        h_density_true_pc=2600.0,
        h_cross_true_pc=4500.0,
        h_density_assumed_pc=2600.0,
        h_cross_assumed_pc=4500.0,
        assumed_scale_height_pc=300.0,
    )
    hot = PopulationSpec(
        sigma_z_kms=37.0,
        sigma_r_kms=63.0,
        u_phi_kms=190.0,
        h_density_true_pc=2000.0,
        h_cross_true_pc=5000.0,
        h_density_assumed_pc=2000.0,
        h_cross_assumed_pc=5000.0,
        assumed_scale_height_pc=900.0,
    )
    return cold, hot


def default_benchmark_scenarios() -> dict[str, MockScenario]:
    """Build the canonical Stage 2 synthetic mock benchmark suite."""
    potential = DiscHaloPotential(
        surface_density=53.0, scale_height=250.0, halo_density=0.0084
    )
    cold0, hot0 = _base_populations()
    kick = breathing_kick(amplitude_kms=5.0, scale_height=500.0)

    def spec(base: PopulationSpec, **overrides: float) -> PopulationSpec:
        return PopulationSpec(**{**base.__dict__, **overrides})

    return {
        "steady_null": MockScenario(
            name="steady_null",
            potential=potential,
            cold=cold0,
            hot=hot0,
            tilt_alignment_model=1.0,
        ),
        "single_disequilibrium": MockScenario(
            name="single_disequilibrium",
            potential=potential,
            cold=cold0,
            hot=hot0,
            tilt_alignment_model=1.0,
            kick=kick,
            disequilibrium_time_myr=150.0,
        ),
        "single_tilt": MockScenario(
            name="single_tilt",
            potential=potential,
            cold=cold0,
            hot=hot0,
            tilt_alignment_true=1.0,
            tilt_alignment_model=0.0,
        ),
        "single_selection": MockScenario(
            name="single_selection",
            potential=potential,
            cold=spec(cold0, selection_gradient_per_kpc=0.10),
            hot=spec(hot0, selection_gradient_per_kpc=0.10),
            tilt_alignment_model=1.0,
        ),
        "single_density_law": MockScenario(
            name="single_density_law",
            potential=potential,
            cold=cold0,
            hot=hot0,
            tilt_alignment_model=1.0,
            density_law_mode="fitted_exponential",
        ),
        # A fitted exponential biases isothermal populations equally, whatever
        # their dispersion, so the scenario above has no difference to isolate.
        "single_density_law_fixed": MockScenario(
            name="single_density_law_fixed",
            potential=potential,
            cold=cold0,
            hot=hot0,
            tilt_alignment_model=1.0,
            density_law_mode="fixed_exponential",
        ),
        "single_rotation_curve": MockScenario(
            name="single_rotation_curve",
            potential=potential,
            cold=spec(cold0, rotation_slope_error_kms_per_kpc=-2.9),
            hot=spec(
                hot0,
                rotation_slope_error_kms_per_kpc=-2.9,
                rotation_slope_z_grad_kms_per_kpc2=-1.5,
            ),
            tilt_alignment_model=1.0,
        ),
        "single_one_d_approximation": MockScenario(
            name="single_one_d_approximation",
            potential=potential,
            cold=cold0,
            hot=hot0,
            tilt_alignment_model=1.0,
            du_z_dphi_kms_per_kpc=1.0,
        ),
        "single_mixed_populations": MockScenario(
            name="single_mixed_populations",
            potential=potential,
            cold=spec(cold0, mixing_fraction=0.15),
            hot=spec(hot0, mixing_fraction=0.05),
            tilt_alignment_model=1.0,
            assume_isothermal=False,
        ),
        "single_mixed_populations_isothermal": MockScenario(
            name="single_mixed_populations_isothermal",
            potential=potential,
            cold=spec(cold0, mixing_fraction=0.15),
            hot=spec(hot0, mixing_fraction=0.05),
            tilt_alignment_model=1.0,
            assume_isothermal=True,
        ),
        "single_scale_lengths": MockScenario(
            name="single_scale_lengths",
            potential=potential,
            cold=spec(
                cold0,
                h_density_assumed_pc=3200.0,
                h_cross_assumed_pc=6000.0,
                mean_radius_offset_pc=-200.0,
            ),
            hot=spec(
                hot0,
                h_density_assumed_pc=2600.0,
                h_cross_assumed_pc=6500.0,
                mean_radius_offset_pc=150.0,
            ),
            tilt_alignment_model=1.0,
        ),
        "additive_three": MockScenario(
            name="additive_three",
            potential=potential,
            cold=spec(cold0, selection_gradient_per_kpc=0.10),
            hot=spec(hot0, selection_gradient_per_kpc=0.10),
            tilt_alignment_true=1.0,
            tilt_alignment_model=0.0,
            du_z_dphi_kms_per_kpc=1.0,
        ),
        "overlap_tilt_scales": MockScenario(
            name="overlap_tilt_scales",
            potential=potential,
            cold=spec(
                cold0,
                h_density_assumed_pc=3200.0,
                h_cross_assumed_pc=6000.0,
                mean_radius_offset_pc=-200.0,
            ),
            hot=spec(
                hot0,
                h_density_assumed_pc=2600.0,
                h_cross_assumed_pc=6500.0,
                mean_radius_offset_pc=150.0,
            ),
            tilt_alignment_true=1.0,
            tilt_alignment_model=0.3,
        ),
        "overlap_mix_selection_density": MockScenario(
            name="overlap_mix_selection_density",
            potential=potential,
            cold=spec(cold0, mixing_fraction=0.20, selection_gradient_per_kpc=0.15),
            hot=spec(hot0, mixing_fraction=0.05, selection_gradient_per_kpc=0.15),
            tilt_alignment_model=1.0,
            density_law_mode="fitted_exponential",
            assume_isothermal=False,
        ),
        "full_eight_causes": MockScenario(
            name="full_eight_causes",
            potential=potential,
            cold=spec(
                cold0,
                h_density_assumed_pc=3100.0,
                h_cross_assumed_pc=5500.0,
                mean_radius_offset_pc=-150.0,
                selection_gradient_per_kpc=0.10,
                rotation_slope_error_kms_per_kpc=-2.9,
                mixing_fraction=0.15,
            ),
            hot=spec(
                hot0,
                h_density_assumed_pc=2500.0,
                h_cross_assumed_pc=6000.0,
                mean_radius_offset_pc=100.0,
                selection_gradient_per_kpc=0.10,
                rotation_slope_error_kms_per_kpc=-2.9,
                rotation_slope_z_grad_kms_per_kpc2=-1.5,
                mixing_fraction=0.05,
            ),
            tilt_alignment_true=1.0,
            tilt_alignment_model=0.3,
            density_law_mode="fitted_exponential",
            assume_isothermal=False,
            du_z_dphi_kms_per_kpc=1.0,
            kick=kick,
            disequilibrium_time_myr=150.0,
        ),
    }
