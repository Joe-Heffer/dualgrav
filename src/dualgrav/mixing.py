"""Orbital frequencies, phase winding and envelope decay for 1D populations.

Stars at different vertical energies oscillate up and down through the Galactic
disc at different frequencies. After a kick, that frequency spread shears the
distribution into a phase spiral ("phase mixing"), causing the mean vertical
velocity and steady-state acceleration error to oscillate and fade.

Angles are in radians, times in Myr, heights in pc and velocities in pc/Myr
unless a name ends in ``_kms``.
"""

import numpy as np
from numpy.typing import ArrayLike, NDArray

from dualgrav.potentials import Potential
from dualgrav.simulation import Snapshots
from dualgrav.units import KMS_TO_PC_PER_MYR


def turning_point(energy: ArrayLike, potential: Potential) -> NDArray[np.float64]:
    """Return the height z_max >= 0 in pc where Φ(z_max) equals the vertical energy.

    Assumes a symmetric potential with Φ(0) = 0 that grows monotonically away
    from the Galactic plane.

    Args:
        energy: Specific vertical energy in pc²/Myr². Must be non-negative.
        potential: Fixed potential to invert.

    Returns:
        Turning-point heights in pc, matching the shape of ``energy``.
    """
    values = np.asarray(energy, dtype=float)
    if np.any(values < 0):
        raise ValueError("energy must not be negative")

    flat = values.ravel()
    lo = np.zeros_like(flat)
    hi = np.where(flat > 0, 100.0, 0.0)
    positive = flat > 0
    while np.any(positive):
        below = positive & (potential.potential(hi) < flat)
        if not np.any(below):
            break
        hi = np.where(below, hi * 2.0, hi)

    for _ in range(60):
        mid = 0.5 * (lo + hi)
        too_low = positive & (potential.potential(mid) < flat)
        lo = np.where(too_low, mid, lo)
        hi = np.where(too_low, hi, np.where(positive, mid, 0.0))
    return (0.5 * (lo + hi)).reshape(values.shape)


def vertical_period(
    energy: ArrayLike, potential: Potential, n_points: int = 64
) -> NDArray[np.float64]:
    """Return the full vertical oscillation period T(E) in Myr.

    Uses the substitution z = z_max sin(θ) with Gauss-Legendre quadrature on
    [0, π/2], which removes the turning-point singularity.

    Args:
        energy: Specific vertical energy in pc²/Myr². Must be positive.
        potential: Fixed potential with Φ(0) = 0.
        n_points: Number of quadrature nodes.

    Returns:
        Vertical periods in Myr, matching the shape of ``energy``.
    """
    values = np.asarray(energy, dtype=float)
    if np.any(values <= 0):
        raise ValueError("energy must be positive")
    if n_points < 1:
        raise ValueError("n_points must be positive")

    z_max = turning_point(values, potential)
    nodes, weights = np.polynomial.legendre.leggauss(n_points)
    theta = 0.25 * np.pi * (nodes + 1.0)
    quad_weights = 0.25 * np.pi * weights

    z = z_max[..., None] * np.sin(theta)
    kinetic = values[..., None] - potential.potential(z)
    integrand = z_max[..., None] * np.cos(theta) / np.sqrt(2.0 * kinetic)
    return np.asarray(4.0 * (integrand @ quad_weights), dtype=float)


def vertical_frequency(
    energy: ArrayLike, potential: Potential, n_points: int = 64
) -> NDArray[np.float64]:
    """Return the vertical angular frequency Ω(E) = 2π / T(E) in rad/Myr."""
    return 2.0 * np.pi / vertical_period(energy, potential, n_points=n_points)


def _population_frequencies(
    sigma_kms: float, potential: Potential, n_grid: int, reach: float
) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    """Return Ω(E) on a grid of rising energy, and the share of stars at each point.

    The weight T(E) exp(-E/σ²) dE counts the stars of a steady isothermal
    population. With E = (u σ)² / 2, dE = σ² u du, which resolves low-energy orbits.
    The grid covers u from 0 to ``reach``, so it stops at v = reach × σ.
    """
    u = (np.arange(n_grid) + 0.5) * reach / n_grid
    omega = vertical_frequency(
        0.5 * (u * sigma_kms * KMS_TO_PC_PER_MYR) ** 2, potential
    )
    return omega, u * np.exp(-0.5 * u**2) / omega


def frequency_spread(
    sigma_kms: float,
    potential: Potential,
    height: float | None = None,
    n_grid: int = 401,
) -> tuple[float, float]:
    """Return the mean and standard deviation of Ω(E) for an isothermal population.

    A wider spread in vertical frequency means neighbouring orbits drift out of
    step sooner, so phase mixing acts faster.

    Args:
        sigma_kms: Velocity dispersion in km/s.
        potential: Fixed potential with Φ(0) = 0.
        height: If given, average over stars at this height in pc. If ``None``,
            average over the whole population using the Liouville weight
            proportional to T(E) exp(-E/σ²) dE.
        n_grid: Number of midpoint grid points in velocity or scaled energy.

    Returns:
        Tuple ``(mean_omega, std_omega)`` in rad/Myr.
    """
    if sigma_kms <= 0:
        raise ValueError("sigma_kms must be positive")
    if n_grid < 1:
        raise ValueError("n_grid must be positive")

    sigma = sigma_kms * KMS_TO_PC_PER_MYR
    if height is not None:
        dv = 6.0 * sigma / n_grid
        v = (np.arange(n_grid) + 0.5) * dv
        energy = 0.5 * v**2 + float(potential.potential(height))
        weight = np.exp(-0.5 * (v / sigma) ** 2)
        omega = vertical_frequency(energy, potential)
    else:
        omega, weight = _population_frequencies(sigma_kms, potential, n_grid, reach=6.0)
    weight = weight / weight.sum()
    mean_omega = float(weight @ omega)
    variance = float(weight @ (omega - mean_omega) ** 2)
    return mean_omega, float(np.sqrt(max(variance, 0.0)))


def winding_turns(
    sigma_kms: float,
    potential: Potential,
    time: float,
    shares: tuple[float, float] = (0.16, 0.84),
    n_grid: int = 2000,
) -> float:
    """Return how many turns the phase spiral has made after a time in Myr.

    Stars with less vertical energy go round faster, so they pull ahead of the
    others. The number of turns is the lead, in full cycles, of a fast star over a
    slow one. By default these are at the edges of the central 68% of a steady
    isothermal population, ranked by frequency.

    This ignores self-gravity, which can delay the winding.

    Args:
        sigma_kms: Velocity dispersion in km/s.
        potential: Fixed potential with Φ(0) = 0.
        time: Time since the disturbance in Myr.
        shares: Shares of the stars, ranked by energy, that mark the fast and the
            slow star.
        n_grid: Number of midpoint grid points in energy.
    """
    if sigma_kms <= 0:
        raise ValueError("sigma_kms must be positive")
    if not 0 < shares[0] < shares[1] < 1:
        raise ValueError("shares must increase, between 0 and 1")
    omega, weight = _population_frequencies(sigma_kms, potential, n_grid, reach=8.0)
    # The share below the middle of each cell holds half of that cell.
    below = (np.cumsum(weight) - weight / 2) / weight.sum()
    fast, slow = np.interp(shares, below, omega)
    return float((fast - slow) * time / (2 * np.pi))


def energies_at_shares(
    sigma_kms: float,
    potential: Potential,
    shares: ArrayLike,
    n_grid: int = 2000,
) -> NDArray[np.float64]:
    """Return the energies in pc²/Myr² that have given shares of the stars below them.

    Args:
        sigma_kms: Velocity dispersion in km/s of a steady isothermal population.
        potential: Fixed potential with Φ(0) = 0.
        shares: Shares of the stars, ranked by energy, between 0 and 1.
        n_grid: Number of midpoint grid points in energy.
    """
    wanted = np.asarray(shares, dtype=float)
    if sigma_kms <= 0:
        raise ValueError("sigma_kms must be positive")
    if n_grid < 1:
        raise ValueError("n_grid must be positive")
    if np.any(~((wanted > 0) & (wanted < 1))):
        raise ValueError("shares must be between 0 and 1")
    reach = 8.0
    _, weight = _population_frequencies(sigma_kms, potential, n_grid, reach)
    below = np.concatenate([[0.0], np.cumsum(weight)]) / weight.sum()
    u = np.interp(wanted, below, np.linspace(0, reach, n_grid + 1))
    return np.asarray(0.5 * (u * sigma_kms * KMS_TO_PC_PER_MYR) ** 2)


def winding_age(
    f: NDArray[np.float64], omega: NDArray[np.float64], arms: int
) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    """Return how long a phase spiral appears to have been winding, in Myr.

    In a fixed potential a star's phase grows as Ω(E) t, so a disturbance that
    starts in step at every energy has phase -Ω(E) t after a time t. The slope of
    phase against Ω is then the time since the disturbance. If the disc's own
    gravity holds the stars in step, the slope is smaller.

    Args:
        f: Phase-space density with axes (..., energy, orbital phase). The phases
            are even over a full cycle, starting anywhere, and rise with time.
        omega: Orbital frequency in rad/Myr at each energy, in order.
        arms: Number of arms of the spiral. A uniform kick makes one, and a
            breathing kick makes two.

    Returns:
        The age in Myr, and the RMS distance of the phase from a straight line in
        radians. A large distance means that the age is not well defined.
    """
    if arms < 1 or f.ndim < 2 or f.shape[-1] <= 2 * arms:
        raise ValueError("arms must be positive, with over two phases for each")
    if omega.ndim != 1 or f.shape[-2] != omega.size or omega.size < 3:
        raise ValueError("omega must match the energy axis of f, with at least three")
    offset = omega - omega.mean()
    variance = float(offset @ offset)
    if variance == 0.0:
        raise ValueError("omega must vary across energies")
    wave = np.fft.fft(f, axis=-1)[..., arms]
    phase = np.unwrap(np.angle(wave), axis=-1) / arms
    centred = phase - phase.mean(axis=-1, keepdims=True)
    slope = centred @ offset / variance
    residual = arms * (centred - slope[..., None] * offset)
    return np.asarray(-slope), np.sqrt(np.mean(residual**2, axis=-1))


def mean_velocity(snapshots: Snapshots) -> NDArray[np.float64]:
    """Return the mean vertical velocity u(t, z) in pc/Myr at the central height."""
    f = snapshots.f[..., 1, :]
    number = f.sum(axis=-1)
    flow = (f * snapshots.velocities).sum(axis=-1)
    return np.asarray(flow / number, dtype=float)


def sliding_rms(
    values: NDArray[np.float64], times: NDArray[np.float64], half_width: float
) -> NDArray[np.float64]:
    """Return the RMS of ``values`` in a window centred on each snapshot time.

    The moment t = 0 is excluded, matching ``metrics.windowed_rms``.

    Args:
        values: Array with time along axis 0.
        times: One-dimensional array of snapshot times in Myr.
        half_width: Half-width of the centred time window in Myr.

    Returns:
        Array with the same shape as ``values``. Entries whose window contains
        no snapshots with t > 0 are NaN.
    """
    if half_width <= 0:
        raise ValueError("half_width must be positive")
    data = np.asarray(values, dtype=float)
    t = np.asarray(times, dtype=float)
    if t.ndim != 1 or data.shape[0] != t.shape[0]:
        raise ValueError("times must be 1D and match the first axis of values")

    out = np.full_like(data, np.nan, dtype=float)
    if t.size > 0 and np.all(np.diff(t) >= 0):
        positive = t > 0
        t_pos = t[positive]
        if t_pos.size == 0:
            return out
        sq = np.square(data[positive])
        prefix = np.zeros((t_pos.size + 1, *data.shape[1:]), dtype=float)
        np.cumsum(sq, axis=0, out=prefix[1:])
        left = np.searchsorted(t_pos, t - half_width, side="left")
        right = np.searchsorted(t_pos, t + half_width, side="right")
        count = right - left
        valid = count > 0
        if np.any(valid):
            diff = prefix[right[valid]] - prefix[left[valid]]
            denom = count[valid].reshape((-1,) + (1,) * (data.ndim - 1))
            out[valid] = np.sqrt(np.maximum(diff, 0.0) / denom)
        return out
    for i, t_i in enumerate(t):
        inside = (np.abs(t - t_i) <= half_width) & (t > 0)
        if np.any(inside):
            out[i] = np.sqrt(np.mean(np.square(data[inside]), axis=0))
    return out


def decay_time(
    envelope: NDArray[np.float64], times: NDArray[np.float64], fraction: float
) -> NDArray[np.float64]:
    """Return the last time an envelope drops below ``fraction`` of its peak.

    Searches for the global peak at t > 0, then finds the final downward
    crossing after that peak using linear interpolation. Returns NaN if the
    peak is non-positive or if the final value has not dropped below the
    threshold.

    Args:
        envelope: Non-negative envelope with time along axis 0.
        times: One-dimensional array of snapshot times in Myr.
        fraction: Threshold as a fraction of the peak, strictly between 0 and 1.

    Returns:
        Array of crossing times in Myr, with shape ``envelope.shape[1:]``.
    """
    if not 0.0 < fraction < 1.0:
        raise ValueError("fraction must be strictly between 0 and 1")
    data = np.asarray(envelope, dtype=float)
    t = np.asarray(times, dtype=float)
    if t.ndim != 1 or data.shape[0] != t.shape[0]:
        raise ValueError("times must be 1D and match the first axis of envelope")

    trailing_shape = data.shape[1:]
    flat = data.reshape(t.shape[0], -1)
    result = np.full(flat.shape[1], np.nan, dtype=float)
    valid = np.flatnonzero(t > 0)
    if valid.size == 0:
        return result.reshape(trailing_shape)

    for col in range(flat.shape[1]):
        series = flat[:, col]
        i_peak = int(valid[int(np.argmax(series[valid]))])
        peak = float(series[i_peak])
        level = fraction * peak
        if not np.isfinite(peak) or peak <= 0.0 or series[-1] >= level:
            continue
        above = np.flatnonzero(series[i_peak:] >= level)
        k = i_peak + int(above[-1])
        y0, y1 = float(series[k]), float(series[k + 1])
        if y0 == y1:
            result[col] = t[k]
        else:
            result[col] = t[k] + (level - y0) / (y1 - y0) * (t[k + 1] - t[k])

    return result.reshape(trailing_shape)
