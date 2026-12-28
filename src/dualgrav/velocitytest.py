"""The velocity test: does one population give the same answer at every velocity?

In a steady state, the estimate at one height does not depend on velocity. Here the
Jeans estimate is split into a part from slow stars and a part from fast stars. The
signal is the slow part minus the fast part. It is zero in a steady state.

This is model 8 in docs/study/comparisons.md. The method is set out in
docs/methods/velocity-test.md. Velocities are in pc/Myr and accelerations in pc/Myr².
"""

from dataclasses import dataclass

import numpy as np
from numpy.typing import NDArray


@dataclass(frozen=True)
class VelocityTest:
    """Result of the velocity test in one window.

    Attributes:
        slow: Acceleration from the slow stars, in pc/Myr².
        fast: Acceleration from the fast stars.
        jeans: The usual Jeans estimate, with the mean velocity subtracted. It is a
            weighted average of the other two.
        signal_error: Standard error of the signal, from sampling noise only.
        jeans_error: Standard error of ``jeans``, from sampling noise only.
    """

    slow: float
    fast: float
    jeans: float
    signal_error: float
    jeans_error: float

    @property
    def signal(self) -> float:
        """Slow estimate minus fast estimate, in pc/Myr²."""
        return self.slow - self.fast


def _split_estimates(
    z: NDArray[np.float64],
    v: NDArray[np.float64],
    weight: NDArray[np.float64],
    height: float,
    half_width: float,
    n_stars: int,
) -> VelocityTest:
    """Apply the test to weighted points that all lie inside the window.

    Multiply the steady-state Boltzmann equation by K(z) g(v) and integrate over
    both. Integrating by parts moves the gradients on to K and g:

        a = -Σ v g(v) K'(z) / Σ g'(v) K(z)

    With g = v this is the Jeans estimate. The slow part uses g = v exp(-v²/2s²),
    where s is the dispersion in the window, and the fast part uses the rest of v.
    """
    share = weight / weight.sum()
    x = (z - height) / half_width
    kernel, slope = 1 - x**2, -2 * x / half_width
    # Subtract a straight line in height, as jeans_from_stars does.
    x_centred = x - share @ x
    spread = float(share @ x_centred**2)
    line_slope = float(share @ (x_centred * v)) / spread if spread > 0 else 0.0
    v = v - share @ v - line_slope * x_centred
    variance = float(share @ v**2)
    if variance <= 0:
        raise ValueError("velocity dispersion is zero")
    scaled = v**2 / variance
    slow_part = np.exp(-scaled / 2)

    def estimate(
        g_over_v: NDArray[np.float64], g_slope: NDArray[np.float64]
    ) -> tuple[float, NDArray[np.float64]]:
        """Return an estimate, and how much each point pulls on it."""
        push, scale = -(v**2) * g_over_v * slope, g_slope * kernel
        total = share @ scale
        value = float(share @ push / total)
        return value, (push - value * scale) / total

    slow_slope = (1 - scaled) * slow_part
    slow, slow_pull = estimate(slow_part, slow_slope)
    fast, fast_pull = estimate(1 - slow_part, 1 - slow_slope)
    jeans, jeans_pull = estimate(np.ones_like(v), np.ones_like(v))

    def standard_error(pull: NDArray[np.float64]) -> float:
        return float(np.sqrt(share @ pull**2 / n_stars))

    return VelocityTest(
        slow,
        fast,
        jeans,
        standard_error(slow_pull - fast_pull),
        standard_error(jeans_pull),
    )


def velocity_test(
    z: NDArray[np.float64], v: NDArray[np.float64], height: float, half_width: float
) -> VelocityTest:
    """Apply the velocity test to a list of stars.

    Measurement errors in velocity are not corrected.

    Args:
        z: Heights in pc.
        v: Vertical velocities in pc/Myr.
        height: Centre of the window in pc.
        half_width: Distance in pc from the centre to the edge of the window.
    """
    if half_width <= 0:
        raise ValueError("half_width must be positive")
    z, v = np.asarray(z, dtype=float), np.asarray(v, dtype=float)
    inside = np.abs(z - height) < half_width
    n_stars = int(np.count_nonzero(inside))
    if n_stars < 3:
        raise ValueError(
            f"fewer than three stars within {half_width} pc of {height} pc"
        )
    return _split_estimates(
        z[inside], v[inside], np.ones(n_stars), height, half_width, n_stars
    )


def expected_velocity_test(
    density: NDArray[np.float64],
    heights: NDArray[np.float64],
    velocities: NDArray[np.float64],
    n_stars: int,
) -> VelocityTest:
    """Return what ``velocity_test`` approaches for many stars, without noise.

    Args:
        density: Phase-space density with axes (height, velocity). Its scale does
            not matter.
        heights: Evenly spaced heights in pc, from one edge of the window to the
            other. There must be an odd number of them.
        velocities: Evenly spaced velocities in pc/Myr.
        n_stars: Number of stars in the window, used for the standard errors only.
    """
    density = np.asarray(density, dtype=float)
    heights = np.asarray(heights, dtype=float)
    velocities = np.asarray(velocities, dtype=float)
    if heights.ndim != 1 or heights.size < 3 or heights.size % 2 == 0:
        raise ValueError("give an odd number of heights, and at least 3")
    if heights[-1] <= heights[0] or not np.allclose(
        np.diff(heights), heights[1] - heights[0]
    ):
        raise ValueError("heights must be increasing and evenly spaced")
    if density.shape != (heights.size, velocities.size):
        raise ValueError("density must have shape (heights.size, velocities.size)")
    if n_stars < 1:
        raise ValueError("n_stars must be at least 1")
    # Simpson's rule. The window's slope does not vanish at the edges.
    simpson = np.where(np.arange(heights.size) % 2 == 1, 4.0, 2.0)
    simpson[[0, -1]] = 1.0
    z, v = np.meshgrid(heights, velocities, indexing="ij")
    return _split_estimates(
        z.ravel(),
        v.ravel(),
        (simpson[:, None] * density).ravel(),
        (heights[0] + heights[-1]) / 2,
        (heights[-1] - heights[0]) / 2,
        n_stars,
    )
