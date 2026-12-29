"""Positions, cuts and the chemical split for the first-pass red clump sample.

The choices are in docs/methods/sample.md. Nothing here uses velocities.
"""

from dataclasses import dataclass
from functools import cache
from itertools import pairwise

import numpy as np
from numpy.typing import NDArray
from scipy.ndimage import gaussian_filter1d
from scipy.signal import find_peaks
from zero_point import zpt

from dualgrav.kinematics import PLANE_TILT, SUN_HEIGHT_PC

LONGITUDE_RANGE = (60.0, 120.0)
PLANAR_DISTANCE_RANGE_PC = (500.0, 2000.0)
HEIGHT_RANGE_PC = (200.0, 1200.0)
MAX_G_RVS = 13.0
MAX_PARALLAX_ERROR_FRACTION = 0.1
MAX_RUWE = 1.4
ALPHA_GAP_DEX = 0.05
RV_ERROR_BRIGHT = (0.318, 0.3884, -0.02778)
RV_ERROR_FAINT = (16.554, -2.4899, 0.09933)
"""Table 1 of Babusiaux et al. (2022), arXiv:2206.05989, below and above G_RVS = 12."""


@cache
def _load_zpt_tables() -> None:
    """Fill the zero_point module tables once, on first use."""
    zpt.load_tables()


def parallax_zero_point(
    g_mag: np.ndarray,
    nu_eff: np.ndarray,
    pseudocolour: np.ndarray,
    ecliptic_latitude: np.ndarray,
    params_solved: np.ndarray,
) -> np.ndarray:
    """Gaia DR3 parallax zero point in mas. Subtract it from the parallax.

    Gaia parallaxes are slightly too small, by an amount that depends on
    brightness, colour and position. Colour is the effective wavenumber, in
    1/μm. Gaia measured it separately for most stars (31 in params_solved), and
    fitted it with the astrometry for the rest (95).

    The values come from the ``gaiadr3-zeropoint`` package, which follows
    Lindegren et al. (2021), A&A 649, A4 (arXiv:2012.01742). It rounds them to
    1e-6 mas.

    Returns NaN outside the range in which the correction was calibrated, and for
    stars with any other value of params_solved.
    """
    _load_zpt_tables()
    result = np.full(g_mag.shape, np.nan)
    # The package raises an error if any star has another value.
    known = np.isin(params_solved, (31, 95))
    columns = (g_mag, nu_eff, pseudocolour, ecliptic_latitude, params_solved)
    # Without warnings, stars outside the calibrated range are NaN.
    result[known] = zpt.get_zpt(*(x[known] for x in columns), _warnings=False)
    return result


def radial_velocity_error_factor(
    g_rvs: NDArray[np.float64],
) -> NDArray[np.float64]:
    """True Gaia DR3 radial velocity errors over the quoted ones.

    Gaia's quoted errors are too small for most bright stars. This is Equation 1 of
    Babusiaux et al. (2022), arXiv:2206.05989, a quadratic in the magnitude in the
    spectrometer's band, G_RVS. They fix it only down to magnitude 8, and suggest the
    value there for brighter stars.
    """
    g = np.maximum(np.asarray(g_rvs, dtype=float), 8.0)
    bright, faint = (
        np.polynomial.polynomial.polyval(g, c)
        for c in (RV_ERROR_BRIGHT, RV_ERROR_FAINT)
    )
    return np.where(g < 12.0, bright, faint)


def galactic_position(
    parallax: np.ndarray, l_deg: np.ndarray, b_deg: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """Distance from the Sun along the plane, and height above the plane, in pc.

    The plane passes through the Galactic centre and below the Sun, so it is tilted
    from Galactic latitude zero. See ``kinematics.PLANE_TILT``.

    Args:
        parallax: Corrected parallax in mas. The distance is its inverse.
        l_deg: Galactic longitude in degrees.
        b_deg: Galactic latitude in degrees.
    """
    distance = 1000 / parallax
    longitude, latitude = np.radians(l_deg), np.radians(b_deg)
    galactic = distance * np.stack(
        [
            np.cos(latitude) * np.cos(longitude),
            np.cos(latitude) * np.sin(longitude),
            np.sin(latitude),
        ]
    )
    x, y, z = PLANE_TILT @ galactic
    return np.hypot(x, y), z + SUN_HEIGHT_PC


def cut_masks(
    l_deg: np.ndarray,
    planar_distance: np.ndarray,
    height: np.ndarray,
    g_rvs: np.ndarray,
    parallax: np.ndarray,
    parallax_error: np.ndarray,
    ruwe: np.ndarray,
) -> dict[str, np.ndarray]:
    """Which stars pass each first-pass sample cut, by name."""
    return {
        "longitude": (l_deg >= LONGITUDE_RANGE[0]) & (l_deg < LONGITUDE_RANGE[1]),
        "distance": (planar_distance > PLANAR_DISTANCE_RANGE_PC[0])
        & (planar_distance < PLANAR_DISTANCE_RANGE_PC[1]),
        "height": (np.abs(height) > HEIGHT_RANGE_PC[0])
        & (np.abs(height) < HEIGHT_RANGE_PC[1]),
        "brightness": g_rvs < MAX_G_RVS,
        "parallax_error": parallax_error < MAX_PARALLAX_ERROR_FRACTION * parallax,
        "ruwe": ruwe < MAX_RUWE,
    }


@dataclass(frozen=True)
class DividingLine:
    """Line between high-α and low-α stars, level outside the fitted range.

    Attributes:
        intercept: [α/M] of the line at [M/H] = 0.
        slope: Change in [α/M] for each dex of [M/H].
        metallicity_range: [M/H] range in which the line slopes.
    """

    intercept: float
    slope: float
    metallicity_range: tuple[float, float]

    def alpha(self, metallicity: np.ndarray) -> np.ndarray:
        """[α/M] of the line at each metallicity."""
        return self.intercept + self.slope * np.clip(
            metallicity, *self.metallicity_range
        )

    def split(
        self, metallicity: np.ndarray, alpha: np.ndarray, gap: float = ALPHA_GAP_DEX
    ) -> tuple[np.ndarray, np.ndarray]:
        """Masks for high-α and low-α stars. Stars in the gap are in neither."""
        offset = alpha - self.alpha(metallicity)
        return offset > gap / 2, offset < -gap / 2


def density_minimum(
    alpha: np.ndarray,
    smoothing: float = 0.01,
    min_depth: float = 0.1,
    min_peak: float = 0.05,
) -> float | None:
    """[α/M] of the minimum between the two main peaks, or None if it is unclear.

    Args:
        alpha: [α/M] of stars in a narrow range of [M/H].
        smoothing: Standard deviation of the Gaussian smoothing, in dex.
        min_depth: How far the minimum must lie below the lower peak, as a
            fraction of that peak.
        min_peak: Lowest peak to consider, as a fraction of the highest. This
            stops a few stray stars from counting as a population.
    """
    step = 0.002
    edges = np.arange(-0.2, 0.5 + step / 2, step)
    centres = (edges[1:] + edges[:-1]) / 2
    counts = np.histogram(alpha, edges)[0]
    density = gaussian_filter1d(counts.astype(float), smoothing / step, mode="constant")
    peaks = find_peaks(density, height=min_peak * density.max())[0]
    best, best_drop = None, 0.0
    # The two populations are the pair of peaks with the deepest gap between them.
    for i, left in enumerate(peaks):
        for right in peaks[i + 1 :]:
            low = left + int(np.argmin(density[left : right + 1]))
            peak = min(density[left], density[right])
            drop = peak - density[low]
            if drop > best_drop and drop >= min_depth * peak:
                best, best_drop = float(centres[low]), drop
    return best


def fit_dividing_line(
    metallicity: np.ndarray,
    alpha: np.ndarray,
    edges: np.ndarray,
    min_stars: int = 500,
    smoothing: float = 0.01,
) -> tuple[DividingLine, list[tuple[float, int, float]]]:
    """Fit a straight line to the density minimum in bins of metallicity.

    Every bin with a clear minimum has equal weight.

    Returns:
        The line, and (bin centre, stars, minimum) for each bin used.
    """
    points = []
    for low, high in pairwise(edges):
        selected = alpha[(metallicity >= low) & (metallicity < high)]
        if selected.size < min_stars:
            continue
        minimum = density_minimum(selected, smoothing)
        if minimum is not None:
            points.append((float((low + high) / 2), int(selected.size), minimum))
    if len(points) < 3:
        raise ValueError("Fewer than three metallicity bins have a clear minimum")
    centres = np.array([point[0] for point in points])
    slope, intercept = np.polyfit(centres, [point[2] for point in points], 1)
    limits = (float(centres.min()), float(centres.max()))
    return DividingLine(float(intercept), float(slope), limits), points
