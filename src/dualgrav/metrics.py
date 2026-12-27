"""Summaries of acceleration errors over time."""

import numpy as np
from numpy.typing import ArrayLike, NDArray

TIME_WINDOWS = ((0.0, 100.0), (100.0, 300.0), (300.0, 600.0))
"""Reference windows in Myr after the kick."""


def rms(values: ArrayLike, axis: int | None = None) -> NDArray[np.float64]:
    """Return the root mean square. The mean is not subtracted."""
    return np.sqrt(np.mean(np.square(values), axis=axis))


def windowed_rms(
    errors: NDArray[np.float64],
    times: NDArray[np.float64],
    window: tuple[float, float],
) -> NDArray[np.float64]:
    """Return the RMS error over a time window, for each height.

    Args:
        errors: Errors with time as the first axis.
        times: Snapshot times in Myr.
        window: Lower and upper limits in Myr. The lower limit is included and
            the upper one is not. The moment of the kick, t = 0, is always left
            out.
    """
    start, stop = window
    selected = (times >= start) & (times < stop) & (times > 0)
    if not selected.any():
        raise ValueError(f"no snapshots between {start} and {stop} Myr")
    return rms(errors[selected], axis=0)
