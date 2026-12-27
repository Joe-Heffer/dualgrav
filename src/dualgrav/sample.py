"""Positions, cuts and the chemical split for the first-pass red clump sample.

The choices are in docs/methods/sample.md. Nothing here uses velocities.
"""

from dataclasses import dataclass
from itertools import pairwise

import numpy as np

from dualgrav.kinematics import PLANE_TILT, SUN_HEIGHT_PC

LONGITUDE_RANGE = (60.0, 120.0)
PLANAR_DISTANCE_RANGE_PC = (500.0, 2000.0)
HEIGHT_RANGE_PC = (200.0, 1200.0)
MAX_G_RVS = 13.0
MAX_PARALLAX_ERROR_FRACTION = 0.1
MAX_RUWE = 1.4
ALPHA_GAP_DEX = 0.05

# Parallax zero point in microarcseconds, from Lindegren et al. (2021),
# A&A 649, A4 (arXiv:2012.01742), Tables 9 and 10. Each row is a G magnitude.
# Each column multiplies one colour term and one power of sin(ecliptic latitude).
_ZERO_POINT_G = np.array(
    [6.0, 10.8, 11.2, 11.8, 12.2, 12.9, 13.1, 15.9, 16.1, 17.5, 19.0, 20.0, 21.0]
)
_FIVE_PARAMETER_TERMS = ((0, 0), (0, 1), (0, 2), (1, 0), (1, 1), (2, 0), (3, 0), (4, 0))
_FIVE_PARAMETER = np.array(
    [
        [-26.98, -9.62, 27.40, -25.1, -0.0, -1257, 0, 0],
        [-27.23, -3.07, 23.04, 35.3, 15.7, -1257, 0, 0],
        [-30.33, -9.23, 9.08, -88.4, -11.8, -1257, 0, 0],
        [-33.54, -10.08, 13.28, -126.7, 11.6, -1257, 0, 0],
        [-13.65, -0.07, 9.35, -111.4, 40.6, -1257, 0, 0],
        [-19.53, -1.64, 15.86, -66.8, 20.6, -1257, 0, 0],
        [-37.99, 2.63, 16.14, -5.7, 14.0, -1257, 107.9, 104.3],
        [-38.33, 5.61, 15.42, 0, 18.7, -1189, 243.8, 155.2],
        [-31.05, 2.83, 8.59, 0, 15.5, -1404, 105.5, 170.7],
        [-29.18, -0.09, 2.41, 0, 24.5, -1165, 189.7, 325.0],
        [-18.40, 5.98, -6.46, 0, 5.5, 0, 0, 276.6],
        [-12.65, -4.57, -7.46, 0, 97.9, 0, 0, 0],
        [-18.22, -15.24, -18.54, 0, 128.2, 0, 0, 0],
    ]
)
_SIX_PARAMETER_TERMS = ((0, 0), (0, 1), (0, 2), (1, 0), (1, 1), (1, 2), (2, 0))
_SIX_PARAMETER = np.array(
    [
        [-27.85, -7.78, 27.47, -32.1, 14.4, 9.5, -67],
        [-28.91, -3.57, 22.92, 7.7, 12.6, 1.6, -572],
        [-26.72, -8.74, 9.36, -30.3, 5.6, 17.2, -1104],
        [-29.04, -9.69, 13.63, -49.4, 36.3, 17.7, -1129],
        [-12.39, -2.16, 10.23, -92.6, 19.8, 27.6, -365],
        [-18.99, -1.93, 15.90, -57.2, -8.0, 19.9, -554],
        [-38.29, 2.59, 16.20, -10.5, 1.4, 0.4, -960],
        [-36.83, 4.20, 15.76, 22.3, 11.1, 10.0, -1367],
        [-28.37, 1.99, 9.28, 50.4, 17.2, 13.7, -1351],
        [-24.68, -1.37, 3.52, 86.8, 19.8, 21.3, -1380],
        [-15.32, 4.01, -6.03, 29.2, 14.1, 0.4, -563],
        [-13.73, -10.92, -8.30, -74.4, 196.4, -42.0, 536],
        [-29.53, -20.34, -18.74, -39.5, 326.8, -262.3, 1598],
    ]
)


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

    Returns NaN outside the range in which the correction was calibrated.
    """
    five = params_solved == 31
    six = params_solved == 95
    colour = np.where(five, nu_eff, pseudocolour)
    colour_terms = (
        np.ones_like(colour),
        np.clip(colour - 1.48, -0.24, 0.24),
        np.clip(1.48 - colour, 0.0, 0.24) ** 3,
        np.minimum(colour - 1.24, 0.0),
        np.maximum(colour - 1.72, 0.0),
    )
    sin_beta = np.sin(np.radians(ecliptic_latitude))
    latitude_terms = (np.ones_like(sin_beta), sin_beta, sin_beta**2 - 1 / 3)

    def evaluate(terms: tuple[tuple[int, int], ...], table: np.ndarray) -> np.ndarray:
        return sum(
            (
                np.interp(g_mag, _ZERO_POINT_G, column)
                * colour_terms[j]
                * latitude_terms[k]
                for (j, k), column in zip(terms, table.T, strict=True)
            ),
            start=np.zeros(()),
        )

    result = np.where(
        five,
        evaluate(_FIVE_PARAMETER_TERMS, _FIVE_PARAMETER),
        evaluate(_SIX_PARAMETER_TERMS, _SIX_PARAMETER),
    )
    valid = (
        (five & (colour > 1.1) & (colour < 1.9))
        | (six & (colour > 1.24) & (colour < 1.72))
    ) & ((g_mag > 6) & (g_mag < 21))
    return np.where(valid, result / 1000, np.nan)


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
    offsets = np.arange(-round(4 * smoothing / step), round(4 * smoothing / step) + 1)
    kernel = np.exp(-0.5 * (offsets * step / smoothing) ** 2)
    density = np.convolve(counts, kernel / kernel.sum(), mode="same")
    inner = density[1:-1]
    peaks = 1 + np.flatnonzero((inner > density[:-2]) & (inner >= density[2:]))
    peaks = peaks[density[peaks] >= min_peak * density.max()]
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
