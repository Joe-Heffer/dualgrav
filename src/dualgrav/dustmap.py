"""Dust in front of a star, from a three-dimensional map.

The map of Edenhofer et al. (2024), arXiv:2308.01295, gives the amount of dust in
cells on the sky, at a series of distances. The cells follow the HEALPix scheme, which
divides the sky into equal areas. Its ``nested`` order gives nearby cells nearby
numbers. The dust in front of a star is the sum along the line of sight.

The map measures dust in a unit called E. The map's paper converts it to A_V as
2.8 E. See docs/methods/selection-model.md.
"""

import numpy as np
from numpy.typing import NDArray


def healpix_nested(
    l_deg: NDArray[np.float64], b_deg: NDArray[np.float64], nside: int
) -> NDArray[np.int64]:
    """Number of the HEALPix cell that holds each direction, in nested order.

    The scheme is described in arXiv:astro-ph/0409513.
    The sky has 12 base faces. Each is a grid of ``nside`` by ``nside`` cells, whose
    numbers interleave the bits of the two grid positions.

    Args:
        l_deg: Longitude in degrees.
        b_deg: Latitude in degrees.
        nside: Cells along the side of a base face. Must be a power of two.
    """
    if nside < 1 or nside & (nside - 1):
        raise ValueError(f"nside must be a power of two, not {nside}")
    z = np.sin(np.radians(np.asarray(b_deg, dtype=float)))
    # Longitude in quarter turns, from 0 to 4.
    turn = np.mod(np.asarray(l_deg, dtype=float), 360.0) / 90.0
    equator = np.abs(z) <= 2 / 3

    # Near the equator, cells lie along lines that rise and fall across the sky.
    rising = np.floor(nside * (0.5 + turn - 0.75 * z)).astype(np.int64)
    falling = np.floor(nside * (0.5 + turn + 0.75 * z)).astype(np.int64)
    up, down = rising // nside, falling // nside
    face_e = np.where(up == down, up % 4 + 4, np.where(up < down, up % 4, down % 4 + 8))
    x_e = falling % nside
    y_e = nside - 1 - rising % nside

    # Near the poles, the cells narrow with latitude.
    quarter = np.minimum(np.floor(turn).astype(np.int64), 3)
    within = turn - quarter
    reach = nside * np.sqrt(3 * (1 - np.abs(z)))
    first = np.minimum(np.floor(within * reach).astype(np.int64), nside - 1)
    second = np.minimum(np.floor((1 - within) * reach).astype(np.int64), nside - 1)
    north = z > 0
    face_p = np.where(north, quarter, quarter + 8)
    x_p = np.where(north, nside - 1 - second, first)
    y_p = np.where(north, nside - 1 - first, second)

    face = np.where(equator, face_e, face_p)
    x, y = np.where(equator, x_e, x_p), np.where(equator, y_e, y_p)
    inside = np.zeros_like(face)
    for bit in range(nside.bit_length() - 1):
        inside |= ((x >> bit) & 1) << (2 * bit)
        inside |= ((y >> bit) & 1) << (2 * bit + 1)
    return face * nside**2 + inside


def shell_edges(centres: NDArray[np.float64]) -> NDArray[np.float64]:
    """Edges of shells evenly spaced in the logarithm of distance."""
    logs = np.log(centres)
    middle = (logs[1:] + logs[:-1]) / 2
    ends = [2 * logs[0] - middle[0]], [2 * logs[-1] - middle[-1]]
    return np.exp(np.concatenate([ends[0], middle, ends[1]]))


def dust_in_front(
    density: NDArray[np.floating],
    centres: NDArray[np.float64],
    cell: NDArray[np.int64],
    distance: NDArray[np.float64],
) -> NDArray[np.float64]:
    """Dust between the inner edge of the map and each star.

    Args:
        density: Dust per pc, by (shell, cell).
        centres: Distance of each shell in pc, evenly spaced in its logarithm.
        cell: Column of ``density`` in the direction of each star.
        distance: Distance of each star in pc.

    Returns:
        The sum along the line of sight. It is zero for stars nearer than the map,
        and NaN for stars beyond it.
    """
    edges = shell_edges(centres)
    column = np.zeros((edges.size, density.shape[1]))
    np.cumsum(density * np.diff(edges)[:, None], axis=0, out=column[1:])
    shell = np.clip(np.searchsorted(edges, distance, side="right") - 1, 0, None)
    beyond = distance > edges[-1]
    shell = np.minimum(shell, centres.size - 1)
    share = (distance - edges[shell]) / (edges[shell + 1] - edges[shell])
    near, far = column[shell, cell], column[shell + 1, cell]
    result = near + np.clip(share, 0.0, 1.0) * (far - near)
    return np.where(beyond, np.nan, result)
