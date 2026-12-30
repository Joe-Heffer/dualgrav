"""Stage 1 calibration metrics, baseline selection, and 1D run design.

Provides the scoring metrics defined in ``docs/study/comparisons.md``, the
Model 3 / Model 9 population selection rule, and the deterministic run-level
train/held-out 1D simulation catalog for Stage 1. A hard guard prevents
running held-out specifications unless explicitly unlocked after human review.
"""

import math
from collections.abc import Sequence
from dataclasses import dataclass
from typing import Literal

import numpy as np
from numpy.typing import ArrayLike, NDArray
from scipy.stats import norm

from dualgrav._kernels import noisy_score_c
from dualgrav.tilt import aligned_cross_term
from dualgrav.units import KMS_TO_PC_PER_MYR


def breathing_gradient_kms_kpc(
    f: NDArray[np.float64],
    z: NDArray[np.float64],
    v: NDArray[np.float64],
    z_max_pc: float = 800.0,
) -> float:
    """Measure the linear breathing gradient ∂u/∂z in km/s/kpc.

    Computes the density-weighted mean vertical velocity u(z) at each height
    with ``|z| <= z_max_pc`` and fits ``u(z) ≈ γ z`` by density-weighted least
    squares through the origin.

    Args:
        f: Phase-space density array of shape ``(n_z, n_v)``.
        z: Heights in pc of length ``n_z``.
        v: Vertical velocities in pc/Myr of length ``n_v``.
        z_max_pc: Maximum ``|z|`` in pc included in the fit.
    """
    f_arr = np.asarray(f, dtype=float)
    z_arr = np.asarray(z, dtype=float)
    v_arr = np.asarray(v, dtype=float)
    if f_arr.ndim != 2 or f_arr.shape != (z_arr.size, v_arr.size):
        raise ValueError("f must have shape (z.size, v.size).")
    mask = (np.abs(z_arr) <= z_max_pc) & (np.abs(z_arr) > 0.0)
    if not np.any(mask):
        raise ValueError("No non-zero heights lie within z_max_pc.")

    density = f_arr[mask].sum(axis=-1)
    flow = (f_arr[mask] * v_arr[None, :]).sum(axis=-1)
    valid = density > 0.0
    if not np.any(valid):
        raise ValueError("Phase-space density is zero within z_max_pc.")

    z_kpc = z_arr[mask][valid] / 1000.0
    u_kms = (flow[valid] / density[valid]) / KMS_TO_PC_PER_MYR
    w = density[valid]
    denom = float(np.sum(w * z_kpc**2))
    return float(np.sum(w * z_kpc * u_kms) / denom)


def rms_error_recovered(disagreement: ArrayLike, true_error: ArrayLike) -> float:
    """Return the ratio RMS(disagreement) / RMS(true_error).

    Measures what fraction of the RMS true error magnitude is reflected in the
    population disagreement magnitude.
    """
    d = np.asarray(disagreement, dtype=float)
    e = np.asarray(true_error, dtype=float)
    if d.shape != e.shape or d.size == 0:
        raise ValueError("disagreement and true_error must be non-empty same shape.")
    rms_e = float(np.sqrt(np.mean(np.square(e))))
    if rms_e == 0.0:
        raise ValueError("true_error has zero RMS.")
    rms_d = float(np.sqrt(np.mean(np.square(d))))
    return rms_d / rms_e


def wilson_interval(
    k: int,
    n: int,
    confidence: float = 0.95,
) -> tuple[float, float]:
    """Return the Wilson score confidence interval for proportion ``k / n``."""
    if n < 0 or k < 0 or k > n:
        raise ValueError("Require 0 <= k <= n.")
    if not 0.0 < confidence < 1.0:
        raise ValueError("confidence must lie strictly between 0 and 1.")
    if n == 0:
        return (0.0, 1.0)
    z = float(norm.ppf(0.5 + 0.5 * confidence))
    p = k / n
    denom = 1.0 + z**2 / n
    centre = (p + z**2 / (2.0 * n)) / denom
    half = z * math.sqrt(p * (1.0 - p) / n + z**2 / (4.0 * n**2)) / denom
    lo = 0.0 if k == 0 else max(0.0, centre - half)
    hi = 1.0 if k == n else min(1.0, centre + half)
    return (lo, hi)


@dataclass(frozen=True)
class DetectionMetrics:
    """Binary detection rate and false-positive rate with Wilson intervals."""

    threshold: float
    error_cutoff: float
    n_total: int
    n_high: int
    n_low: int
    detection_rate: float
    detection_ci_low: float
    detection_ci_high: float
    false_positive_rate: float
    fpr_ci_low: float
    fpr_ci_high: float


def detection_metrics(
    indicator: ArrayLike,
    abs_true_error: ArrayLike,
    threshold: float,
    error_cutoff: float = 0.10,
) -> DetectionMetrics:
    """Compute detection rate and false-positive rate at a fixed threshold.

    A case is counted as high error when ``abs_true_error > error_cutoff`` and
    flagged when ``indicator > threshold``.

    Args:
        indicator: Non-negative disagreement or test statistic per case.
        abs_true_error: Absolute true fractional error ``|e|`` per case.
        threshold: Flagging cutoff on ``indicator``.
        error_cutoff: High-error threshold on ``abs_true_error``.
    """
    ind = np.asarray(indicator, dtype=float).ravel()
    err = np.asarray(abs_true_error, dtype=float).ravel()
    if ind.shape != err.shape or ind.size == 0:
        raise ValueError("indicator and abs_true_error must be non-empty same shape.")
    high = err > error_cutoff
    low = ~high
    flagged = ind > threshold

    n_high = int(np.count_nonzero(high))
    k_high = int(np.count_nonzero(flagged & high))
    n_low = int(np.count_nonzero(low))
    k_low = int(np.count_nonzero(flagged & low))

    det_rate = k_high / n_high if n_high > 0 else math.nan
    fpr = k_low / n_low if n_low > 0 else math.nan
    det_lo, det_hi = wilson_interval(k_high, n_high)
    fpr_lo, fpr_hi = wilson_interval(k_low, n_low)

    return DetectionMetrics(
        threshold=threshold,
        error_cutoff=error_cutoff,
        n_total=int(ind.size),
        n_high=n_high,
        n_low=n_low,
        detection_rate=det_rate,
        detection_ci_low=det_lo,
        detection_ci_high=det_hi,
        false_positive_rate=fpr,
        fpr_ci_low=fpr_lo,
        fpr_ci_high=fpr_hi,
    )


def roc_curve_and_auc(
    indicator: ArrayLike,
    positive_mask: ArrayLike,
) -> tuple[NDArray[np.float64], NDArray[np.float64], float]:
    """Compute the empirical ROC curve and exact tie-aware AUC.

    Args:
        indicator: Scalar score per case (larger means more likely positive).
        positive_mask: Boolean mask marking true positives.

    Returns:
        Tuple ``(fpr, tpr, auc)`` with endpoints ``(0, 0)`` and ``(1, 1)``.
    """
    scores = np.asarray(indicator, dtype=float).ravel()
    pos = np.asarray(positive_mask, dtype=bool).ravel()
    if scores.shape != pos.shape or scores.size == 0:
        raise ValueError("indicator and positive_mask must be non-empty same shape.")
    n_pos = int(np.count_nonzero(pos))
    n_neg = int(pos.size - n_pos)
    if n_pos == 0 or n_neg == 0:
        raise ValueError("Both positive and negative classes must be non-empty.")

    order = np.argsort(-scores, kind="mergesort")
    sorted_scores = scores[order]
    sorted_pos = pos[order]

    # Collect indices at the end of each tied-score group so ties form diagonals.
    distinct = np.flatnonzero(np.diff(sorted_scores))
    stops = np.append(distinct, sorted_scores.size - 1)
    tps = np.cumsum(sorted_pos)[stops]
    fps = (stops + 1) - tps

    fpr = np.concatenate(([0.0], fps / n_neg))
    tpr = np.concatenate(([0.0], tps / n_pos))
    auc = float(np.trapezoid(tpr, fpr))
    return fpr, tpr, auc


@dataclass(frozen=True)
class UpperEnvelopeRow:
    """Distribution of ``|e|`` conditioned on ``indicator <= indicator_cap``."""

    indicator_cap: float
    n_below: int
    fraction_below: float
    median_error: float
    p90_error: float
    p95_error: float
    max_error: float


@dataclass(frozen=True)
class NoisyEnvelopeRow:
    """Distribution of ``|e|`` when a noisy difference is within ``cap``.

    ``agreeing_fraction`` is the expected share of cases that agree. An error is
    ``None`` when no case agrees, or none is likely enough to for the largest.
    """

    cap: float
    agreeing_fraction: float
    p90_error: float | None
    p95_error: float | None
    max_error: float | None


def agreement_probability(
    difference: ArrayLike, noise: ArrayLike, cap: float
) -> NDArray[np.float64]:
    """Return the chance that each difference, plus Gaussian noise, is within ±cap.

    Args:
        difference: Signed difference of each case, without noise.
        noise: Standard error of each difference. Zero gives a sharp cut.
        cap: Largest difference that counts as agreement.
    """
    d, s = np.broadcast_arrays(
        np.asarray(difference, dtype=float), np.asarray(noise, dtype=float)
    )
    if cap < 0.0 or np.any(s < 0.0):
        raise ValueError("cap and noise must not be negative.")
    weight = (np.abs(d) <= cap).astype(float)
    noisy = s > 0.0
    weight[noisy] = norm.cdf((cap - d[noisy]) / s[noisy]) - norm.cdf(
        (-cap - d[noisy]) / s[noisy]
    )
    return weight


def combined_error_bound(
    error: ArrayLike, gaussian_error: ArrayLike, weight: ArrayLike, level: float
) -> float:
    """Return the size that a known error plus Gaussian error stays below.

    Each case has a signed ``error``, to which an independent Gaussian error with
    a mean of zero is added. The bound holds for a share ``level`` of the weighted
    cases. No random numbers are drawn.

    Args:
        error: Signed error of each case.
        gaussian_error: Standard deviation of the Gaussian error of each case.
        weight: Weight of each case, such as its chance of agreeing.
        level: Share of the weight, between 0 and 1.
    """
    e = np.abs(np.asarray(error, dtype=float))
    s = np.asarray(gaussian_error, dtype=float)
    w = np.asarray(weight, dtype=float)
    if e.size == 0 or e.shape != s.shape or e.shape != w.shape:
        raise ValueError("inputs must be non-empty and have the same shape.")
    e, s, w = e.ravel(), s.ravel(), w.ravel()
    if np.any(s < 0.0) or np.any(w < 0.0) or w.sum() <= 0.0:
        raise ValueError("errors and weights must not be negative, or all be zero.")
    if not 0.0 < level < 1.0:
        raise ValueError("level must be between 0 and 1.")
    active = w > 0.0
    e, s, w = e[active], s[active], w[active]

    def share_within(bound: float) -> float:
        return float(w @ agreement_probability(e, s, bound) / w.sum())

    # At the upper end every case is within its bound at this level or higher.
    low, high = 0.0, float(np.max(e + s * norm.isf((1.0 - level) / 2.0)))
    # Halving 60 times leaves an interval at the limit of rounding.
    for _ in range(60):
        middle = (low + high) / 2.0
        if share_within(middle) >= level - 1e-12:
            high = middle
        else:
            low = middle
    return high


def noisy_upper_envelope(
    difference: ArrayLike,
    noise: ArrayLike,
    abs_true_error: ArrayLike,
    caps: Sequence[float],
    min_probability: float = 0.01,
) -> list[NoisyEnvelopeRow]:
    """Summarise missed errors when a difference measured with noise is small.

    Each case is weighted by the probability that its signed ``difference`` plus
    Gaussian ``noise`` lies within ``±cap``. No random numbers are drawn. A
    percentile is the smallest error with at least that share of the weight at or
    below it. The largest error is over cases that agree with a probability of at
    least ``min_probability``, because noise gives every case some chance.

    Args:
        difference: Signed fractional difference of each case, without noise.
        noise: Standard error of each difference. Zero gives a sharp cut.
        abs_true_error: Size of the true error of each case, without noise.
        caps: Largest differences that count as agreement.
        min_probability: Smallest chance of agreeing that counts for the maximum.
    """
    d = np.asarray(difference, dtype=float).ravel()
    s = np.asarray(noise, dtype=float).ravel()
    err = np.asarray(abs_true_error, dtype=float).ravel()
    if d.size == 0 or d.shape != s.shape or d.shape != err.shape:
        raise ValueError("inputs must be non-empty and have the same shape.")
    if np.any(s < 0.0) or np.any(err < 0.0):
        raise ValueError("noise and abs_true_error must be non-negative.")
    order = np.argsort(err)
    d, s, err = d[order], s[order], err[order]
    rows: list[NoisyEnvelopeRow] = []
    for cap in caps:
        weight = agreement_probability(d, s, cap)
        total = float(weight.sum())
        if total <= 0.0:
            rows.append(NoisyEnvelopeRow(cap, 0.0, None, None, None))
            continue
        share = np.cumsum(weight) / total
        # Rounding can leave the last share just below 1, but not below 0.95.
        likely = err[weight >= min_probability]
        rows.append(
            NoisyEnvelopeRow(
                cap=cap,
                agreeing_fraction=total / d.size,
                p90_error=float(err[np.searchsorted(share, 0.90 - 1e-12)]),
                p95_error=float(err[np.searchsorted(share, 0.95 - 1e-12)]),
                max_error=float(likely.max()) if likely.size else None,
            )
        )
    return rows


def conditional_upper_envelope(
    indicator: ArrayLike,
    abs_true_error: ArrayLike,
    caps: Sequence[float],
) -> list[UpperEnvelopeRow]:
    """Summarise missed errors when ``indicator <= X`` for each cap ``X``.

    Implements the conditional upper-envelope report proposed in #122:
    when populations agree within X%, the true error is below Y_90 (Y_95) in
    90% (95%) of cases, and at most Y_max.
    """
    ind = np.asarray(indicator, dtype=float).ravel()
    err = np.asarray(abs_true_error, dtype=float).ravel()
    if ind.shape != err.shape or ind.size == 0:
        raise ValueError("indicator and abs_true_error must be non-empty same shape.")

    rows: list[UpperEnvelopeRow] = []
    n_total = int(ind.size)
    for cap in caps:
        subset = err[ind <= cap]
        n_below = int(subset.size)
        if n_below == 0:
            rows.append(
                UpperEnvelopeRow(
                    indicator_cap=cap,
                    n_below=0,
                    fraction_below=0.0,
                    median_error=math.nan,
                    p90_error=math.nan,
                    p95_error=math.nan,
                    max_error=math.nan,
                )
            )
            continue
        rows.append(
            UpperEnvelopeRow(
                indicator_cap=cap,
                n_below=n_below,
                fraction_below=n_below / n_total,
                median_error=float(np.percentile(subset, 50)),
                p90_error=float(np.percentile(subset, 90)),
                p95_error=float(np.percentile(subset, 95)),
                max_error=float(np.max(subset)),
            )
        )
    return rows


def fit_correction(difference: ArrayLike, error: ArrayLike) -> float:
    """Return the factor k that makes ``k * difference`` closest to ``error``.

    Least squares through the origin, on signed values. Fit it on training runs
    only, then score it on held-out runs with ``error_reduction``.
    """
    d = np.asarray(difference, dtype=float).ravel()
    e = np.asarray(error, dtype=float).ravel()
    if d.shape != e.shape or d.size == 0:
        raise ValueError("difference and error must be non-empty same shape.")
    norm_d = float(np.dot(d, d))
    if norm_d == 0.0:
        raise ValueError("difference is zero everywhere.")
    return float(np.dot(d, e)) / norm_d


def error_reduction(
    difference: ArrayLike,
    error: ArrayLike,
    coefficient: float,
) -> float:
    """Return the fractional cut in RMS error from subtracting ``k * difference``.

    This is "error recovered" in ``docs/study/comparisons.md``. Zero means that
    the difference adds nothing, and a negative value that it does harm.
    """
    d = np.asarray(difference, dtype=float)
    e = np.asarray(error, dtype=float)
    if d.shape != e.shape or d.size == 0:
        raise ValueError("difference and error must be non-empty same shape.")
    rms = float(np.sqrt(np.mean(np.square(e))))
    if rms == 0.0:
        raise ValueError("error has zero RMS.")
    return 1.0 - float(np.sqrt(np.mean(np.square(e - coefficient * d)))) / rms


Verdict = Literal["pass", "fail", "inconclusive"]


def detection_verdict(
    metrics: DetectionMetrics,
    n_disturbances_high: int,
    steady_false_alarm_rate: float,
) -> Verdict:
    """Judge the detection criterion of the Stage 1 decision.

    The test is inconclusive with fewer than ``MIN_HIGH_CASES`` high-error
    cases, or if they come from fewer than ``MIN_HIGH_DISTURBANCES`` separate
    disturbances, because snapshots of one run are not independent.
    """
    if metrics.n_high < MIN_HIGH_CASES or n_disturbances_high < MIN_HIGH_DISTURBANCES:
        return "inconclusive"
    # With no accurate cases there can be no disturbed false alarm.
    disturbed_ok = metrics.n_low == 0 or (
        metrics.false_positive_rate <= MAX_DISTURBED_FALSE_ALARMS
    )
    passed = (
        metrics.detection_rate >= MIN_DETECTION_RATE
        and disturbed_ok
        and steady_false_alarm_rate <= MAX_STEADY_FALSE_ALARMS
    )
    return "pass" if passed else "fail"


@dataclass(frozen=True)
class PopulationErrorBudget:
    """Quadrature error budget for one candidate baseline population."""

    sigma_kms: float
    disequilibrium_rms: float
    selection_error: float
    tilt_error: float
    sampling_error: float
    total_rms: float


def population_error_budget(
    sigma_kms: float,
    disequilibrium_rms: float,
    z_pc: float,
    n_stars: int,
    selection_slope_per_10kms: float = 0.0,
    tilt_fraction: float = 0.0,
    solar_radius_pc: float = 8200.0,
    radial_scale_length_pc: float = 2500.0,
    true_pull_kms_myr: float = 1.54,
) -> PopulationErrorBudget:
    """Combine disequilibrium, selection, tilt and sampling errors in quadrature.

    Uses ``dualgrav.tilt.aligned_cross_term`` to estimate the unmodelled tilt
    scale assuming ``σ_R = 2 σ_z`` and multiplies by ``tilt_fraction`` (the
    fraction left uncorrected). Selection error grows linearly above 15 km/s as
    a simple sensitivity model for dust and volume limits. Sampling error
    scales as ``0.02 * (σ / 12) * sqrt(10_000 / n_stars)`` as a fractional
    benchmark at 400 pc. All returned error components are fractional.
    """
    if sigma_kms <= 0.0 or n_stars <= 0 or true_pull_kms_myr <= 0.0:
        raise ValueError("sigma_kms, n_stars and true_pull_kms_myr must be positive.")
    if disequilibrium_rms < 0.0 or selection_slope_per_10kms < 0.0:
        raise ValueError("Error terms must be non-negative.")
    if tilt_fraction < 0.0:
        raise ValueError("tilt_fraction must be non-negative.")

    selection_err = selection_slope_per_10kms * max(sigma_kms - 15.0, 0.0) / 10.0

    sig_r = 2.0 * sigma_kms
    cross_kms2 = float(
        aligned_cross_term(sig_r**2, sigma_kms**2, solar_radius_pc, abs(z_pc))
    )
    # Approximate |1/R - 1/h_nu - 1/h_C| with h_nu = h_C = radial_scale_length_pc.
    geom_factor = abs(1.0 / solar_radius_pc - 2.0 / radial_scale_length_pc)
    tilt_kms_myr = cross_kms2 * geom_factor * KMS_TO_PC_PER_MYR
    tilt_err = tilt_fraction * tilt_kms_myr / true_pull_kms_myr

    sampling_err = 0.02 * (sigma_kms / 12.0) * math.sqrt(10_000.0 / n_stars)
    total = math.sqrt(
        disequilibrium_rms**2 + selection_err**2 + tilt_err**2 + sampling_err**2
    )
    return PopulationErrorBudget(
        sigma_kms=sigma_kms,
        disequilibrium_rms=disequilibrium_rms,
        selection_error=selection_err,
        tilt_error=tilt_err,
        sampling_error=sampling_err,
        total_rms=total,
    )


def choose_baseline_population(
    budgets: Sequence[PopulationErrorBudget],
) -> PopulationErrorBudget:
    """Return the population minimising ``total_rms`` (ties favour cooler σ)."""
    if not budgets:
        raise ValueError("budgets must be non-empty.")
    return min(budgets, key=lambda b: (b.total_rms, b.sigma_kms))


@dataclass(frozen=True)
class Stage1RunSpec:
    """Specification of one 1D Stage 1 simulation run."""

    run_id: str
    split: Literal["train", "held_out"]
    gravity_model: Literal["fixed", "self_gravity"]
    disturbance_kind: Literal["steady", "uniform", "breathing", "mixed", "forcing"]
    amplitude: float
    forcing_period_myr: float | None
    duration_myr: float
    pair_sigmas_kms: tuple[float, float]
    heights_pc: tuple[float, ...]
    seed: int


# Stage 1 decision rules (#89, #122), from docs/study/stages.md. The reasons, and
# what had been seen when each was set, are in docs/methods/stage1-design.md.
# The best single population at each height in pc, for models 3 and 9. Both stand for
# the low-alpha red clump stars, which are hotter further from the plane.
BASELINE_SIGMAS_KMS: dict[float, float] = {400.0: 19.0, 800.0: 21.0}
# Always reported beside model 9, from docs/study/comparisons.md.
REFERENCE_SIGMA_KMS = 25.0
# The measured split of the low-alpha red clump stars at 400 pc. Reasons are in
# docs/methods/stage1-design.md.
PRIMARY_PAIR_KMS: tuple[float, float] = (16.0, 21.0)
FLAG_THRESHOLD = 0.05
FLAG_NOISE_SIGMA = 3.0
ERROR_CUTOFF = 0.10
MIN_ERROR_REDUCTION = 0.20
MIN_DETECTION_RATE = 0.80
MAX_STEADY_FALSE_ALARMS = 0.05
MAX_DISTURBED_FALSE_ALARMS = 0.10
MODEL8_MIN_AUC_GAIN = 0.05
MODEL8_MIN_DETECTION_GAIN = 0.10
MODEL8_FIXED_FPR = 0.05
MIN_HIGH_CASES = 30
MIN_HIGH_DISTURBANCES = 5
MAX_MILKY_WAY_GRADIENT = 8.0
DECISION_STARS = 35_000


def flag_threshold(sigma_noise: float) -> float:
    """Return the flagging threshold for a population difference.

    It is ``max(FLAG_THRESHOLD, FLAG_NOISE_SIGMA * sigma_noise)`` at every sample
    size, so noise alone flags at most 0.3% of steady discs.

    Args:
        sigma_noise: Standard error of the fractional difference, from sampling
            noise.
    """
    if not (math.isfinite(sigma_noise) and sigma_noise >= 0.0):
        raise ValueError("sigma_noise must be finite and non-negative.")
    return max(FLAG_THRESHOLD, FLAG_NOISE_SIGMA * sigma_noise)


@dataclass(frozen=True)
class NoisyScore:
    """How well a noisy signal separates high-error cases from accurate ones."""

    auc: float
    detection_rate: float


def noisy_score(
    signal: ArrayLike,
    noise: ArrayLike,
    positive: ArrayLike,
    false_alarm_rate: float = MODEL8_FIXED_FPR,
    n_thresholds: int = 4001,
) -> NoisyScore:
    """Score the size of a signal, averaged over Gaussian noise in it.

    A case is flagged when ``|signal + noise|`` exceeds a threshold. The chance of
    that is known exactly, so no random numbers are drawn.

    Args:
        signal: Noise-free signed signal of each case.
        noise: Standard error of each signal. Must be positive.
        positive: True for the cases that should be flagged.
        false_alarm_rate: Rate among the other cases at which to read off the
            detection rate.
        n_thresholds: Number of thresholds on the ROC curve.
    """
    size = np.abs(np.asarray(signal, dtype=float).ravel())
    error = np.asarray(noise, dtype=float).ravel()
    pos = np.asarray(positive, dtype=bool).ravel()
    if size.shape != error.shape or size.shape != pos.shape:
        raise ValueError("signal, noise and positive must have the same shape.")
    if not np.any(pos) or np.all(pos):
        raise ValueError("Both positive and negative classes must be non-empty.")
    if not np.all(np.isfinite(size)) or not np.all(np.isfinite(error) & (error > 0)):
        raise ValueError("signal must be finite, and noise finite and positive.")
    if not 0.0 < false_alarm_rate < 1.0:
        raise ValueError("false_alarm_rate must lie strictly between 0 and 1.")
    # From high to low, so that both rates rise along the curve.
    thresholds = np.linspace(float(np.max(size + 8.0 * error)), 0.0, n_thresholds)
    tpr, fpr = np.empty(n_thresholds), np.empty(n_thresholds)
    noisy_score_c(
        np.ascontiguousarray(size, dtype=float),
        np.ascontiguousarray(error, dtype=float),
        pos.astype(np.uint8, copy=False),
        thresholds,
        tpr,
        fpr,
    )
    return NoisyScore(
        auc=float(np.trapezoid(tpr, fpr)),
        detection_rate=float(np.interp(false_alarm_rate, fpr, tpr)),
    )


def beats_model8(two: NoisyScore, model8: Sequence[NoisyScore]) -> bool:
    """Say whether two populations beat every version of model 8 by the margin.

    Each measure is compared with the best model 8 version on that measure. Either
    margin is enough. This is the gate on held-out 3D runs. In 1D it is a benchmark.
    """
    if not model8:
        raise ValueError("model8 must be non-empty.")
    # The allowance is for rounding in the subtraction only.
    auc_gain = two.auc - max(score.auc for score in model8)
    detection_gain = two.detection_rate - max(s.detection_rate for s in model8)
    return (
        auc_gain >= MODEL8_MIN_AUC_GAIN - 1e-12
        or detection_gain >= MODEL8_MIN_DETECTION_GAIN - 1e-12
    )


STAGE1_PAIRS: tuple[tuple[float, float], ...] = (
    (12.0, 25.0),
    (16.0, 21.0),
    (19.0, 37.0),
)
STAGE1_HEIGHTS_PC: tuple[float, ...] = (-800.0, -400.0, 400.0, 800.0)


def build_stage1_1d_design() -> list[Stage1RunSpec]:
    """Build the deterministic run-level train/held-out 1D catalog for Stage 1.

    Amplitudes are in km/s for impulsive kicks and in km/s/Myr for continuing
    spiral-like forcing. Fixed-potential runs extend to 1,500 Myr; self-gravity
    runs do too, except with spiral-like forcing. Those stop at 600 Myr, because
    their numerical accuracy after that has not been measured. From 1,200 to
    1,500 Myr, self-gravity misses the limit on numerical error, so report those
    times apart (see docs/methods/stage1-design.md).
    Train and held-out runs use strictly disjoint parameters and seed ranges
    (train: 1000–1999; held-out: 2000–2999).
    """
    specs: list[Stage1RunSpec] = []
    train_seed = 1000
    held_seed = 2000

    def add(
        split: Literal["train", "held_out"],
        gravity: Literal["fixed", "self_gravity"],
        kind: Literal["steady", "uniform", "breathing", "mixed", "forcing"],
        amplitude: float,
        period: float | None,
        pair: tuple[float, float],
    ) -> None:
        nonlocal train_seed, held_seed
        if split == "train":
            seed = train_seed
            train_seed += 1
        else:
            seed = held_seed
            held_seed += 1
        unchecked = gravity == "self_gravity" and kind == "forcing"
        duration = 600.0 if unchecked else 1500.0
        p_tag = f"{int(pair[0])}v{int(pair[1])}"
        per_tag = f"_p{int(period)}" if period is not None else ""
        run_id = f"{split}_{gravity}_{kind}_a{amplitude:g}{per_tag}_{p_tag}"
        specs.append(
            Stage1RunSpec(
                run_id=run_id,
                split=split,
                gravity_model=gravity,
                disturbance_kind=kind,
                amplitude=amplitude,
                forcing_period_myr=period,
                duration_myr=duration,
                pair_sigmas_kms=pair,
                heights_pc=STAGE1_HEIGHTS_PC,
                seed=seed,
            )
        )

    for split in ("train", "held_out"):
        kick_amps: dict[Literal["uniform", "breathing", "mixed"], tuple[float, ...]] = (
            {
                "uniform": (2.0, 4.0),
                "breathing": (1.5, 3.0, 5.0, 6.0, 8.0, 10.0),
                "mixed": (2.0, 4.0, 6.0, 8.0, 10.0),
            }
            if split == "train"
            else {
                "uniform": (1.5, 3.5, 5.0),
                "breathing": (1.0, 2.5, 4.0, 5.5, 6.5, 7.0, 7.5, 8.5, 9.0, 9.5),
                "mixed": (1.5, 3.0, 5.0, 7.0, 8.5, 9.0, 9.5),
            }
        )
        periods = (150.0, 300.0, 600.0) if split == "train" else (100.0, 200.0, 450.0)

        for gravity in ("fixed", "self_gravity"):
            for pair in STAGE1_PAIRS:
                add(split, gravity, "steady", 0.0, None, pair)
                if gravity == "fixed":
                    for kind, amps in kick_amps.items():
                        for amp in amps:
                            add(split, gravity, kind, amp, None, pair)
                    for per in periods:
                        add(split, gravity, "forcing", 0.10, per, pair)
                else:
                    # Keep self-gravity catalog compact across the three pairs.
                    sg_kinds: tuple[Literal["uniform", "breathing", "mixed"], ...] = (
                        "uniform",
                        "breathing",
                        "mixed",
                    )
                    for sg_kind in sg_kinds:
                        sg_amp = 2.0 if split == "train" else 3.0
                        add(split, gravity, sg_kind, sg_amp, None, pair)
                    sg_per = 300.0 if split == "train" else 200.0
                    add(split, gravity, "forcing", 0.10, sg_per, pair)

    return specs


def filter_runs_by_split(
    specs: Sequence[Stage1RunSpec],
    split: Literal["train", "held_out"],
    allow_held_out: bool = False,
) -> list[Stage1RunSpec]:
    """Select runs belonging to ``split``, locking held-out runs by default.

    Raises:
        RuntimeError: If ``split == "held_out"`` and ``allow_held_out`` is False.
    """
    if split == "held_out" and not allow_held_out:
        raise RuntimeError(
            "Held-out Stage 1 runs are locked until thresholds (#89, #122) and run "
            "design (#94) are approved, committed and tagged v0.2.0 on Zenodo."
        )
    return [spec for spec in specs if spec.split == split]
