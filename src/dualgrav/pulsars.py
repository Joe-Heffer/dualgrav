"""Published pulsar timing gravity constraints and shared-error detectability.

Pulsar timing measures line-of-sight accelerations directly from the rate of
change of pulse periods and orbital periods, without assuming steady state.
It therefore tests whether all stellar populations share the same error.
"""

import math
from dataclasses import dataclass

import numpy as np
from numpy.typing import ArrayLike, NDArray
from scipy.stats import norm

MM_PER_S_PER_YR_TO_KMS_PER_MYR: float = 1.0
"""Exact conversion: 1 mm/s/yr = 1e-6 km/s/yr = 1 km/s/Myr."""

DONLON_2024_BINARY_SIGMAS_KMS_MYR: tuple[float, ...] = (
    0.9,
    0.8,
    18.0,
    8.0,
    1.7,
    7.0,
    4.0,
    2.8,
    8.0,
    3.2,
    1.9,
    0.8,
    1.9,
    1.4,
    1.5,
    0.12,
    4.0,
    4.0,
    1.0,
    0.34,
    1.4,
    0.8,
    6.0,
    0.4,
    0.34,
    9.0,
)
"""Line-of-sight acceleration uncertainties (mm/s/yr = km/s/Myr) for the 26
binary pulsars in Donlon et al. (2024, arXiv:2401.15808) Table 1."""

DONLON_2025_LORENTZIAN_SCATTER_KMS_MYR: float = 1.6
"""Lorentzian intrinsic scatter ξ (mm/s/yr = km/s/Myr) across the three
Table I potential models in Donlon et al. (2025, arXiv:2501.03409)."""

DONLON_2025_ASYMMETRY_F1: tuple[float, float] = (-0.5, 0.2)
"""Linear north-south asymmetry coefficient f₁ and 1σ error (mm/s/yr/kpc) from
Donlon et al. (2025, arXiv:2501.03409) Eq. (20)."""

DONLON_2025_ASYMMETRY_F3: tuple[float, float] = (0.3, 0.5)
"""Cubic north-south asymmetry coefficient f₃ and 1σ error (mm/s/yr/kpc³) from
Donlon et al. (2025, arXiv:2501.03409) Eq. (20)."""


@dataclass(frozen=True)
class PulsarConstraint:
    """A published local gravity constraint from pulsar timing.

    Attributes:
        name: Short identifier for the model or summary statistic.
        source: Paper citation key (e.g. ``Donlon et al. (2025)``).
        quantity: Physical quantity constrained (e.g. ``rho_0``).
        value: Central published value in ``unit``.
        stat_sigma: Statistical 1σ uncertainty in ``unit``.
        sys_sigma: Systematic 1σ uncertainty in ``unit`` (0 if unquoted).
        unit: Physical unit string for ``value`` and uncertainties.
        n_pulsars: Number of pulsars used in the fit.
    """

    name: str
    source: str
    quantity: str
    value: float
    stat_sigma: float
    sys_sigma: float
    unit: str
    n_pulsars: int

    def total_sigma(self) -> float:
        """Return statistical and systematic uncertainties added in quadrature."""
        return math.hypot(self.stat_sigma, self.sys_sigma)

    def relative_sigma(self, include_sys: bool = True) -> float:
        """Return the fractional 1σ uncertainty relative to ``abs(value)``.

        Args:
            include_sys: Include ``sys_sigma`` in quadrature if True.
        """
        if self.value == 0.0:
            raise ValueError("Cannot compute relative uncertainty when value is zero.")
        sigma = self.total_sigma() if include_sys else self.stat_sigma
        return sigma / abs(self.value)


def log10_relative_uncertainty(sigma_log10: float) -> float:
    """Convert a 1σ error in log₁₀(x) to a first-order fractional error σ_x / x.

    Uses σ_x / x = ln(10) · σ_{log₁₀ x}.

    Args:
        sigma_log10: Non-negative 1σ uncertainty on log₁₀(x).
    """
    if sigma_log10 < 0.0:
        raise ValueError("sigma_log10 must be non-negative.")
    return float(np.log(10.0) * sigma_log10)


def published_pulsar_constraints() -> tuple[PulsarConstraint, ...]:
    """Return local gravity constraints from Donlon et al. (2024, 2025, 2026).

    For the log₁₀(α) parameters of Donlon et al. (2024) Table 2, the value is
    normalised to 1.0 and the uncertainty holds the first-order fractional
    error ln(10) · σ_{log₁₀ α}.
    """
    return (
        PulsarConstraint(
            name="d24_alpha",
            source="Donlon et al. (2024, arXiv:2401.15808)",
            quantity="alpha_rel",
            value=1.0,
            stat_sigma=log10_relative_uncertainty(0.06),
            sys_sigma=0.0,
            unit="fractional",
            n_pulsars=24,
        ),
        PulsarConstraint(
            name="d24_alpha_beta",
            source="Donlon et al. (2024, arXiv:2401.15808)",
            quantity="alpha_rel",
            value=1.0,
            stat_sigma=log10_relative_uncertainty(0.13),
            sys_sigma=0.0,
            unit="fractional",
            n_pulsars=24,
        ),
        PulsarConstraint(
            name="d24_anharmonic",
            source="Donlon et al. (2024, arXiv:2401.15808)",
            quantity="alpha1_rel",
            value=1.0,
            stat_sigma=log10_relative_uncertainty(0.08),
            sys_sigma=0.0,
            unit="fractional",
            n_pulsars=24,
        ),
        PulsarConstraint(
            name="d24_oort_limit",
            source="Donlon et al. (2024, arXiv:2401.15808)",
            quantity="rho_0",
            value=0.062,
            stat_sigma=0.017,
            sys_sigma=0.0,
            unit="M_sun/pc^3",
            n_pulsars=24,
        ),
        PulsarConstraint(
            name="d25_headline_rho0",
            source="Donlon et al. (2025, arXiv:2501.03409)",
            quantity="rho_0",
            value=0.108,
            stat_sigma=0.008,
            sys_sigma=0.011,
            unit="M_sun/pc^3",
            n_pulsars=48,
        ),
        PulsarConstraint(
            name="d25_headline_rho_dm",
            source="Donlon et al. (2025, arXiv:2501.03409)",
            quantity="rho_0_dm",
            value=0.0098,
            stat_sigma=0.0025,
            sys_sigma=0.0003,
            unit="M_sun/pc^3",
            n_pulsars=48,
        ),
        PulsarConstraint(
            name="d25_isothermal_rho0",
            source="Donlon et al. (2025, arXiv:2501.03409)",
            quantity="rho_0",
            value=0.089,
            stat_sigma=0.006,
            sys_sigma=0.0,
            unit="M_sun/pc^3",
            n_pulsars=48,
        ),
        PulsarConstraint(
            name="d25_exponential_rho0",
            source="Donlon et al. (2025, arXiv:2501.03409)",
            quantity="rho_0",
            value=0.130,
            stat_sigma=0.009,
            sys_sigma=0.0,
            unit="M_sun/pc^3",
            n_pulsars=48,
        ),
        PulsarConstraint(
            name="d25_miyamoto_nagai_rho0",
            source="Donlon et al. (2025, arXiv:2501.03409)",
            quantity="rho_0",
            value=0.103,
            stat_sigma=0.010,
            sys_sigma=0.0,
            unit="M_sun/pc^3",
            n_pulsars=48,
        ),
        PulsarConstraint(
            name="d26_divergence_50",
            source="Donlon, Widrow and Chakrabarti (2026, arXiv:2511.15865)",
            quantity="rho_bar_750pc_rel",
            value=1.0,
            stat_sigma=0.10,
            sys_sigma=0.0,
            unit="fractional",
            n_pulsars=50,
        ),
        PulsarConstraint(
            name="d26_divergence_1000",
            source="Donlon, Widrow and Chakrabarti (2026, arXiv:2511.15865)",
            quantity="rho_bar_750pc_rel",
            value=1.0,
            stat_sigma=0.01,
            sys_sigma=0.0,
            unit="fractional",
            n_pulsars=1000,
        ),
        PulsarConstraint(
            name="d26_dm_powerlaw",
            source="Donlon, Widrow and Chakrabarti (2026, arXiv:2511.15865)",
            quantity="rho_dm_1kpc",
            value=0.006,
            stat_sigma=0.012,
            sys_sigma=0.0,
            unit="M_sun/pc^3",
            n_pulsars=50,
        ),
    )


def minimum_detectable_error(
    sigma_pulsar: float,
    sigma_jeans: float = 0.0,
    n_sigma: float = 3.0,
) -> float:
    """Return the smallest shared error exceeding ``n_sigma`` combined errors.

    Args:
        sigma_pulsar: 1σ pulsar uncertainty (fractional or in km/s/Myr).
        sigma_jeans: 1σ Jeans estimate uncertainty in the same units.
        n_sigma: Detection threshold in units of the combined standard error.
    """
    if sigma_pulsar < 0.0 or sigma_jeans < 0.0:
        raise ValueError("Uncertainties must be non-negative.")
    if n_sigma <= 0.0:
        raise ValueError("n_sigma must be positive.")
    return n_sigma * math.hypot(sigma_pulsar, sigma_jeans)


def minimum_detectable_error_power(
    sigma_pulsar: float,
    sigma_jeans: float = 0.0,
    alpha: float = 0.05,
    power: float = 0.80,
) -> float:
    """Return the shared error detected with given power in a two-sided z-test.

    Args:
        sigma_pulsar: 1σ pulsar uncertainty.
        sigma_jeans: 1σ Jeans estimate uncertainty in the same units.
        alpha: Two-sided false-positive rate (between 0 and 1).
        power: Desired detection probability (between 0 and 1).
    """
    if not 0.0 < alpha < 1.0:
        raise ValueError("alpha must lie strictly between 0 and 1.")
    if not 0.0 < power < 1.0:
        raise ValueError("power must lie strictly between 0 and 1.")
    multiplier = float(norm.ppf(1.0 - alpha / 2.0) + norm.ppf(power))
    return minimum_detectable_error(sigma_pulsar, sigma_jeans, n_sigma=multiplier)


def inverse_variance_precision(sigmas: ArrayLike, scatter: float = 0.0) -> float:
    """Return the ideal inverse-variance combined 1σ precision of pulsars.

    This is an optimistic lower bound on the uncertainty of a single shared
    scale or offset, ignoring spatial geometry and potential degeneracy.

    Args:
        sigmas: Per-pulsar 1σ line-of-sight acceleration uncertainties.
        scatter: Intrinsic acceleration scatter added in quadrature to each.
    """
    arr = np.asarray(sigmas, dtype=float)
    if arr.size == 0:
        raise ValueError("sigmas must be non-empty.")
    if np.any(arr < 0.0) or scatter < 0.0:
        raise ValueError("sigmas and scatter must be non-negative.")
    variances = arr**2 + scatter**2
    if np.any(variances == 0.0):
        return 0.0
    return float(1.0 / np.sqrt(np.sum(1.0 / variances)))


def asymmetry_uncertainty(
    z_pc: ArrayLike,
    sigma_f1: float = DONLON_2025_ASYMMETRY_F1[1],
    sigma_f3: float = DONLON_2025_ASYMMETRY_F3[1],
    rho_13: float = 0.0,
) -> NDArray[np.float64]:
    """Return 1σ error on one-sided vertical asymmetry δa(z) = f₁ z + f₃ z³.

    Donlon et al. (2025) Eq. (20) writes the full north-south difference as
    Δa(z) = 2 f₁ z + 2 f₃ z³ with z in kpc, so the half-asymmetry relative to
    the midplane average is f₁ z + f₃ z³ in mm/s/yr (= km/s/Myr).

    Args:
        z_pc: Height above the Galactic plane in pc.
        sigma_f1: 1σ error on f₁ in mm/s/yr/kpc.
        sigma_f3: 1σ error on f₃ in mm/s/yr/kpc³.
        rho_13: Assumed correlation between f₁ and f₃, in [-1, 1].
    """
    if sigma_f1 < 0.0 or sigma_f3 < 0.0:
        raise ValueError("sigma_f1 and sigma_f3 must be non-negative.")
    if not -1.0 <= rho_13 <= 1.0:
        raise ValueError("rho_13 must lie in [-1, 1].")
    z_kpc = np.abs(np.asarray(z_pc, dtype=float)) / 1000.0
    variance = (
        (sigma_f1 * z_kpc) ** 2
        + (sigma_f3 * z_kpc**3) ** 2
        + 2.0 * rho_13 * sigma_f1 * sigma_f3 * z_kpc**4
    )
    return np.asarray(np.sqrt(np.maximum(variance, 0.0)), dtype=float)


def required_pulsars_for_target(
    current_n: int,
    current_stat_rel: float,
    target_mde: float,
    sys_rel: float = 0.0,
    n_sigma: float = 3.0,
) -> float:
    """Return the pulsar count needed to detect ``target_mde`` at ``n_sigma``.

    Assumes statistical precision scales as 1/√N while systematic uncertainty
    stays fixed. Returns ``math.inf`` if ``n_sigma * sys_rel >= target_mde``.

    Args:
        current_n: Current sample size N₀ (positive).
        current_stat_rel: Current fractional statistical 1σ error at N₀.
        target_mde: Target minimum detectable fractional shared error.
        sys_rel: Fixed fractional systematic 1σ floor.
        n_sigma: Detection threshold in standard errors.
    """
    if current_n <= 0:
        raise ValueError("current_n must be positive.")
    if current_stat_rel < 0.0 or sys_rel < 0.0 or target_mde <= 0.0:
        raise ValueError("Uncertainties must be non-negative and target_mde positive.")
    if n_sigma <= 0.0:
        raise ValueError("n_sigma must be positive.")
    allowed_total_sq = (target_mde / n_sigma) ** 2
    remaining_sq = allowed_total_sq - sys_rel**2
    if remaining_sq <= 0.0:
        return math.inf
    return float(current_n * (current_stat_rel**2) / remaining_sq)
