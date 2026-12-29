"""Download the red clump stars in the development slice.

The red clump and AspGap catalogues are all-sky files that cannot be filtered
before transfer. This script streams them and keeps only rows with Galactic
longitude 60° to 120°. Rows outside the slice are dropped in memory and are
never written. See docs/methods/sample.md.

By default, no radial velocity or proper motion is requested, because the line
that divides the populations had to be fixed first. With --velocities, the script
fetches only those, for the same Gaia stars. See docs/methods/first-pass-jeans.md.
With --parent, it fetches giants near the red clump whatever their quality, to show
where the sample loses stars. See docs/results/count-audit.md.
With --dr4, it fetches bright giants near the red clump from Gaia DR4, and counts of
DR4 stars by magnitude. With --apogee, it fetches APOGEE DR17 chemistry, masses and
ages, and AspGap chemistry for the same stars. It needs the Gaia file first. Both
archives filter by longitude. See docs/methods/errors-and-selection.md.
With --dust, it reads the cells of two dust maps that touch the slice. It asks the
server for those cells only. See docs/methods/selection-model.md.

Each stage saves its output and a .request.json file that says what was asked for.
A later run reuses the output if the request is the same, and stops if it is not.
So a failed run can be repeated, and a changed query cannot reuse old rows.
Each stage also saves each part as it arrives, in a .chunks folder, so a repeated
run asks only for the missing parts. The folder is removed when the stage is
complete.

Usage: uv run python scripts/fetch_development_slice.py [--velocities | --parent |
           --dr4 | --apogee | --dust] [--data-dir data]
"""

import argparse
import csv
import hashlib
import http.client
import io
import json
import re
import shutil
import time
import urllib.error
import urllib.parse
import urllib.request
from collections import Counter
from collections.abc import Callable
from concurrent.futures import ThreadPoolExecutor
from functools import partial
from pathlib import Path

import numpy as np

from dualgrav.dustmap import healpix_nested
from dualgrav.provenance import run_metadata
from dualgrav.sample import LONGITUDE_RANGE

ATTEMPTS = 8
THROTTLED_WAIT_S = 90
"""Least wait after a server says that there have been too many requests."""
CONNECTIONS = 4

RED_CLUMP_URL = "https://nadc.china-vo.org/res/file_upload/download?id={}"
RED_CLUMP_HEADER_BYTES = 14_400
RED_CLUMP_CHUNK_ROWS = 25_000
# File id, size in bytes and number of rows, on 27 December 2026.
RED_CLUMP_FILES = {
    "tier1": (1467622, 63_878_400, 532_189),
    "tier2": (1467623, 784_206_720, 6_534_931),
}
RED_CLUMP_DTYPE = np.dtype(
    [
        ("source_id", ">i8"),
        *((name, ">f8") for name in ("ra", "dec", "l", "b", "parallax")),
        *(
            (name, ">f4")
            for name in (
                "parallax_error",
                "ruwe",
                "teff",
                "logg",
                "feh",
                "DeltaPi1_pred",
                "DeltaPi1_sigma",
                "DeltaNu_pred",
                "DeltaNu_sigma",
                "M_Ks",
                "A_Ks",
            )
        ),
        *((name, ">f8") for name in ("d_phot", "d_phot_err", "d_phot_err_percent")),
        ("DeltaPi1_pimax", ">f4"),
    ]
)

ASPGAP_URL = (
    "https://zenodo.org/api/records/10469859/files/JDrgb_37m.hdf5/content"  # v4
)
ASPGAP_BYTES = 8_272_621_016
ASPGAP_ROWS = 36_931_122
ASPGAP_CHUNK_ROWS = 1_000_000
ASPGAP_MAX_GAP_ROWS = 20_000
# Byte offset and type of each uncompressed column, read from the HDF5 header.
ASPGAP_COLUMNS = {
    "source_id": (8_728, "<i8"),
    "moh_xp": (7_090_821_016, "<f4"),
    "e_moh_xp": (7_238_545_504, "<f8"),
    "aom_xp": (7_533_996_528, "<f4"),
    "e_aom_xp": (7_681_721_016, "<f8"),
}

DUST_URL = "https://zenodo.org/api/records/10658339/files/{}/content"  # v1.0.2
DUST_NSIDE = 256
DUST_HEADER_BYTES = 5_760
DUST_LATITUDE_RANGE = (5.0, 68.0)
"""Stars in the sample volume lie between these distances from latitude zero."""
# File, size in bytes and number of shells. The files hold the mean, the standard
# deviation and the shell distances, in that order.
DUST_MAPS = {
    "2kpc": (
        "validation_with_less_data_but_2kpc_mean_and_std_healpix.fits",
        4_120_937_280,
        654,
    ),
    "main": ("mean_and_std_healpix.fits", 3_252_715_200, 516),
}
# The server refuses a longer request header.
DUST_RANGES_PER_REQUEST = 305
DUST_REQUESTS_PER_MINUTE = 110

GAIA_URL = "https://gea.esac.esa.int/tap-server/tap/async"
GAIA_STEP_DEG = 10
GAIA_TIMEOUT_S = 1_500
# The archive silently returns 50,000 rows if no limit is given.
GAIA_MAX_ROWS = 3_000_000
# Wider than the cuts, which need the corrected parallax. The cuts imply
# |b| > 5.1° and a corrected parallax of 0.42 to 2 mas.
GAIA_COLUMNS = (
    "source_id, l, b, ecl_lat, parallax, parallax_error, ruwe, phot_g_mean_mag, "
    "bp_rp, grvs_mag, nu_eff_used_in_astrometry, pseudocolour, "
    "astrometric_params_solved"
)
GAIA_VELOCITY_COLUMNS = (
    "source_id, ra, dec, pmra, pmra_error, pmdec, pmdec_error, radial_velocity, "
    "radial_velocity_error, parallax_pmra_corr, parallax_pmdec_corr, pmra_pmdec_corr"
)
GAIA_QUERY = """\
SELECT {columns}
FROM gaiadr3.gaia_source
WHERE l >= {low} AND l < {high} AND ABS(b) > 5
  AND parallax BETWEEN 0.3 AND 2.1 AND parallax_over_error > 8
  AND ruwe < 1.4 AND grvs_mag < 13 AND radial_velocity IS NOT NULL"""

# Giants with the colour and brightness of the red clump, without the quality cuts.
# The magnitude G - 1.9 (BP - RP) hardly changes with dust. The limits hold about 95%
# of Tier 1 stars. ABS is there because the archive may take the logarithm before it
# applies the parallax limit. See docs/results/count-audit.md.
GAIA_PARENT_COLUMNS = GAIA_COLUMNS + ", radial_velocity_error, has_xp_continuous"
GAIA_PARENT_QUERY = """\
SELECT {columns}
FROM gaiadr3.gaia_source
WHERE l >= {low} AND l < {high} AND ABS(b) > 5
  AND parallax BETWEEN 0.3 AND 2.1 AND parallax_over_error > 5
  AND phot_g_mean_mag < 16 AND bp_rp > 1
  AND phot_g_mean_mag - 1.9 * bp_rp + 5 * LOG10(ABS(parallax)) - 10
    BETWEEN -2.15 AND -1.42"""

# The same limits in DR4, down to the faintest magnitude in docs/study/data.md.
GAIA_DR4_COLUMNS = (
    "source_id, ra, dec, l, b, parallax, parallax_error, tentative_parallax_bias, "
    "pmra, pmra_error, pmdec, pmdec_error, radial_velocity, radial_velocity_error, "
    "parallax_pmra_corr, parallax_pmdec_corr, pmra_pmdec_corr, phot_g_mean_mag, "
    "bp_rp, grvs_mag, teff, ruwe"
)
GAIA_DR4_FROM = """\
FROM gaiadr4.gaia_source
WHERE l >= {low} AND l < {high} AND grvs_mag < 14
  AND radial_velocity IS NOT NULL AND teff BETWEEN 3500 AND 6500"""
GAIA_DR4_CLUMP = """
  AND bp_rp > 1 AND parallax > 0
  AND phot_g_mean_mag - 1.9 * bp_rp + 5 * LOG10(ABS(parallax)) - 10
    BETWEEN -2.15 AND -1.42"""
GAIA_DR4_QUERY = (
    f"SELECT {GAIA_DR4_COLUMNS}\n{GAIA_DR4_FROM}{GAIA_DR4_CLUMP}"
    "\n  AND source_id >= {first} AND source_id < {last}"
)
GAIA_DR4_COUNTS = "SELECT FLOOR(2 * grvs_mag) AS half_magnitudes, COUNT(*) AS stars\n"
GAIA_DR4_COUNT_QUERIES = {
    "stars": f"{GAIA_DR4_COUNTS}{GAIA_DR4_FROM}\nGROUP BY half_magnitudes",
    "candidates": (
        f"{GAIA_DR4_COUNTS}{GAIA_DR4_FROM}{GAIA_DR4_CLUMP}\nGROUP BY half_magnitudes"
    ),
}
# The archive stops jobs that take over about a minute. A range that is stopped is
# split in two, down to the smallest width.
GAIA_DR4_STEP_DEG = 1.0
GAIA_DR4_MIN_STEP_DEG = 0.05
# Rows are read by pixel of sky, in the order in which the archive stores them. A
# Gaia identifier holds its HEALPix pixel. This is the number in each of 768 pixels.
GAIA_DR4_PIXEL = 2**35 * 4**9
# Bright DR3 stars at every latitude show which pixels the slice covers.
GAIA_PIXEL_QUERY = """\
SELECT source_id
FROM gaiadr3.gaia_source
WHERE l >= {low} AND l < {high} AND phot_g_mean_mag < 12"""

APOGEE_URL = "https://skyserver.sdss.org/dr17/SkyServerWS/SearchTools/SqlSearch"
APOGEE_STEP_DEG = 2
# EXTRATARG = 0 keeps one spectrum of each star. Bit 23 of ASPCAPFLAG is STAR_BAD.
APOGEE_QUERY = """\
SELECT s.gaiaedr3_source_id AS source_id, s.snr, a.teff, a.logg, a.fe_h, a.m_h,
  a.alpha_m, a.aspcapflag, d.mass, d.mass_err, d.age, d.bitmask
FROM apogeeStar AS s
JOIN aspcapStar AS a ON a.apstar_id = s.apstar_id
LEFT JOIN apogeeDistMass AS d ON d.apstar_id = s.apstar_id
WHERE s.glon >= {low} AND s.glon < {high} AND s.extratarg = 0
  AND s.gaiaedr3_source_id > 0"""
APOGEE_MAX_ROWS = 100_000


def parse_number(text: str) -> float:
    """Read one CSV value. Empty is NaN, and true and false are 1 and 0."""
    words = {"": np.nan, "true": 1.0, "false": 0.0}
    return words[text.lower()] if text.lower() in words else float(text)


def server_wait(error: Exception) -> int:
    """Seconds that the server asks us to wait after an error, or 0."""
    if not isinstance(error, urllib.error.HTTPError):
        return 0
    value = error.headers.get("Retry-After", "")
    return int(value) if value.isdigit() else 0


def saved(
    folder: Path | None, name: str, fetch: Callable[[], np.ndarray]
) -> np.ndarray:
    """Load one saved part of a download, or fetch and save it."""
    if folder is None:
        return fetch()
    path = folder / f"{name}.npy"
    if not path.exists():
        folder.mkdir(parents=True, exist_ok=True)
        unfinished = folder / f"{name}.partial.npy"
        np.save(unfinished, fetch())
        unfinished.rename(path)
    return np.load(path)


def chunk_folder(path: Path, request: dict[str, object]) -> Path:
    """Where the parts of one table are saved. A new request gets a new folder."""
    digest = hashlib.sha256(json.dumps(request, sort_keys=True).encode())
    return path.with_suffix(f".{digest.hexdigest()[:12]}.chunks")


def typed_rows(
    names: list[str], rows: list[list[str]], integers: set[str]
) -> np.ndarray:
    """Turn CSV rows into a table. An empty integer is -1."""
    dtype = [(name, "i8" if name in integers else "f8") for name in names]
    return np.array(
        [
            tuple(
                int(value or -1)
                if name in integers
                else parse_number("" if value == "null" else value)
                for name, value in zip(names, row, strict=True)
            )
            for row in rows
        ],
        dtype,
    )


def retry[T](action: Callable[[], T]) -> T:
    """Call a function again after network errors, waiting longer each time."""
    for attempt in range(ATTEMPTS):
        try:
            return action()
        # A connection that closes early raises HTTPException, which is not OSError.
        except (OSError, http.client.HTTPException) as error:
            if attempt == ATTEMPTS - 1:
                raise
            print(f"Retrying after: {error}", flush=True)
            wait = max(5 * 2**attempt, server_wait(error))
            if isinstance(error, urllib.error.HTTPError) and error.code == 429:
                wait = max(wait, THROTTLED_WAIT_S)
            time.sleep(wait)
    raise AssertionError("unreachable")


def read_range(url: str, start: int, length: int, total: int) -> bytes:
    """Read part of a remote file, and check that the file has not changed."""

    def action() -> bytes:
        request = urllib.request.Request(
            url, headers={"Range": f"bytes={start}-{start + length - 1}"}
        )
        with urllib.request.urlopen(request, timeout=120) as response:
            expected = f"bytes {start}-{start + length - 1}/{total}"
            found = response.headers.get("Content-Range")
            if found != expected:
                raise ValueError(f"Expected range {expected!r}, got {found!r}")
            content = response.read()
        if len(content) != length:
            raise OSError(f"Got {len(content)} bytes of {length}")
        return content

    return retry(action)


def fetch_red_clump(tier: str, folder: Path | None = None) -> np.ndarray:
    """Stream one red clump catalogue and return its rows inside the slice.

    Args:
        tier: Key of RED_CLUMP_FILES.
        folder: Where to save the rows inside the slice, one file for each chunk.
    """
    file_id, total, n_rows = RED_CLUMP_FILES[tier]
    size = RED_CLUMP_DTYPE.itemsize

    def download(first: int) -> np.ndarray:
        count = min(RED_CLUMP_CHUNK_ROWS, n_rows - first)
        content = read_range(
            RED_CLUMP_URL.format(file_id),
            RED_CLUMP_HEADER_BYTES + first * size,
            count * size,
            total,
        )
        rows = np.frombuffer(content, RED_CLUMP_DTYPE)
        low, high = LONGITUDE_RANGE
        return rows[(rows["l"] >= low) & (rows["l"] < high)]

    def chunk(first: int) -> np.ndarray:
        # The size is in the name, so a changed size cannot reuse old parts.
        name = f"{first}-{RED_CLUMP_CHUNK_ROWS}"
        rows = saved(folder, name, partial(download, first))
        done.append(first)
        print(f"{tier}: {len(done)} of {len(starts)} chunks", flush=True)
        return rows

    starts = range(0, n_rows, RED_CLUMP_CHUNK_ROWS)
    done: list[int] = []

    with ThreadPoolExecutor(CONNECTIONS) as pool:
        rows = np.concatenate(list(pool.map(chunk, starts)))
    return rows.astype(rows.dtype.newbyteorder("="))


def group_rows(rows: np.ndarray, max_gap: int) -> list[np.ndarray]:
    """Split sorted row numbers wherever the gap is larger than max_gap."""
    return np.split(rows, np.flatnonzero(np.diff(rows) > max_gap) + 1)


def fetch_aspgap(wanted: np.ndarray, folder: Path | None = None) -> np.ndarray:
    """Return AspGap chemistry for the wanted stars.

    Args:
        wanted: Gaia identifiers.
        folder: Where to save matching row numbers and values as they arrive.
    """

    def read(name: str, first: int, count: int) -> np.ndarray:
        offset, dtype = ASPGAP_COLUMNS[name]
        size = np.dtype(dtype).itemsize
        content = read_range(
            ASPGAP_URL, offset + first * size, count * size, ASPGAP_BYTES
        )
        return np.frombuffer(content, dtype)

    def search(first: int) -> np.ndarray:
        ids = read("source_id", first, min(ASPGAP_CHUNK_ROWS, ASPGAP_ROWS - first))
        return first + np.flatnonzero(np.isin(ids, wanted))

    def matching_rows(first: int) -> np.ndarray:
        name = f"rows-{first}-{ASPGAP_CHUNK_ROWS}"
        return saved(folder, name, partial(search, first))

    with ThreadPoolExecutor(CONNECTIONS) as pool:
        rows = np.concatenate(
            list(pool.map(matching_rows, range(0, ASPGAP_ROWS, ASPGAP_CHUNK_ROWS)))
        )
        groups = [
            part
            for group in group_rows(rows, ASPGAP_MAX_GAP_ROWS)
            for part in np.split(
                group,
                np.flatnonzero(np.diff((group - group[0]) // ASPGAP_CHUNK_ROWS)) + 1,
            )
        ]
        print(f"AspGap: {rows.size} matches in {len(groups)} blocks", flush=True)

        def block(name: str, group: np.ndarray) -> np.ndarray:
            first, last = int(group[0]), int(group[-1])

            def values() -> np.ndarray:
                return read(name, first, last - first + 1)[group - first]

            return saved(folder, f"{name}-{first}-{last}", values)

        columns = {
            name: np.concatenate(list(pool.map(block, [name] * len(groups), groups)))
            for name in ASPGAP_COLUMNS
        }
    result = np.empty(
        rows.size, [(name, dtype) for name, (_, dtype) in ASPGAP_COLUMNS.items()]
    )
    for name, values in columns.items():
        result[name] = values
    return result


def dust_cells() -> np.ndarray:
    """Return the numbers of the dust map's cells that touch the slice, in order."""
    # The cells are 0.23° across, so this grid finds all but slivers of cells.
    longitude = np.arange(LONGITUDE_RANGE[0], LONGITUDE_RANGE[1], 0.04)
    latitude = np.arange(*DUST_LATITUDE_RANGE, 0.04)
    grid = np.meshgrid(longitude, np.concatenate([-latitude, latitude]))
    return np.unique(healpix_nested(grid[0].ravel(), grid[1].ravel(), DUST_NSIDE))


PART_HEADER = re.compile(
    rb"content-range: bytes (\d+)-(\d+)/\d+\r?\n(?:[^\r\n]+\r?\n)*\r?\n", re.IGNORECASE
)
"""The end of a part's header. Zenodo ends lines without a carriage return."""


def split_multipart(body: bytes) -> list[tuple[int, bytes]]:
    """Return the first byte and the content of each part of a reply."""
    parts, position = [], 0
    while header := PART_HEADER.search(body, position):
        first, last = int(header[1]), int(header[2])
        # The content may look like a header by chance, so step over it.
        position = header.end() + last - first + 1
        parts.append((first, body[header.end() : position]))
    return parts


def read_ranges(url: str, ranges: list[tuple[int, int]]) -> bytes:
    """Read several parts of a remote file with one request, and join them.

    Each range is a first byte and a length.
    """
    wanted = ",".join(f"{start}-{start + length - 1}" for start, length in ranges)

    def action() -> bytes:
        request = urllib.request.Request(url, headers={"Range": f"bytes={wanted}"})
        with urllib.request.urlopen(request, timeout=120) as response:
            parts = split_multipart(response.read())
        # Several threads share the server's limit of 133 requests a minute.
        time.sleep(CONNECTIONS * 60 / DUST_REQUESTS_PER_MINUTE)
        if [(start, len(content)) for start, content in parts] != ranges:
            raise OSError("The server did not return the ranges asked for")
        return b"".join(content for _, content in parts)

    return retry(action)


def fetch_dust(name: str) -> np.ndarray:
    """Read the mean of one dust map in the slice, by (shell, cell).

    Only cells that touch the slice are transferred.
    """
    file, _, shells = DUST_MAPS[name]
    url, cells = DUST_URL.format(file), dust_cells()
    groups = group_rows(cells, 1)
    row_bytes = 12 * DUST_NSIDE**2 * 4

    def read(shell: int) -> np.ndarray:
        first = DUST_HEADER_BYTES + shell * row_bytes
        ranges = [(first + 4 * int(g[0]), 4 * g.size) for g in groups]
        step = DUST_RANGES_PER_REQUEST
        body = b"".join(
            read_ranges(url, ranges[i : i + step]) for i in range(0, len(ranges), step)
        )
        if shell % 50 == 0:
            print(f"Dust map {name}: shell {shell} of {shells}", flush=True)
        return np.frombuffer(body, ">f4").astype(np.float32)

    with ThreadPoolExecutor(CONNECTIONS) as pool:
        return np.stack(list(pool.map(read, range(shells))))


def fetch_dust_distances(name: str) -> np.ndarray:
    """Read the distance of each shell of one dust map, in pc."""
    file, size, shells = DUST_MAPS[name]

    def padded(length: int) -> int:
        """Size of a FITS block that holds this many bytes."""
        return -(-length // 2880) * 2880

    image = padded(shells * 12 * DUST_NSIDE**2 * 4)
    # Two images, the second with its own header, and then the table's header.
    start = DUST_HEADER_BYTES + image + 2880 + image + 2880
    body = read_range(DUST_URL.format(file), start, 4 * shells, size)
    distances = np.frombuffer(body, ">f4").astype(float)
    steps = np.diff(np.log(distances))
    if not np.allclose(steps, steps.mean(), rtol=1e-2):
        raise ValueError("The shells are not evenly spaced in log distance")
    return distances


def run_gaia_query(query: str) -> str:
    """Run one asynchronous query on the Gaia archive and return the CSV."""
    form = {
        "REQUEST": "doQuery",
        "LANG": "ADQL",
        "FORMAT": "csv",
        "PHASE": "RUN",
        "MAXREC": GAIA_MAX_ROWS,
        "QUERY": query,
    }
    data = urllib.parse.urlencode(form).encode()

    def submit() -> str:
        with urllib.request.urlopen(GAIA_URL, data, timeout=120) as response:
            return response.url

    def get(url: str) -> str:
        def action() -> str:
            with urllib.request.urlopen(url, timeout=300) as response:
                return response.read().decode()

        return retry(action)

    job = retry(submit)
    deadline = time.monotonic() + GAIA_TIMEOUT_S
    while (phase := get(f"{job}/phase").strip()) != "COMPLETED":
        if phase in {"ERROR", "ABORTED"} or time.monotonic() > deadline:
            raise RuntimeError(f"Gaia job {job} ended in phase {phase}")
        time.sleep(5)
    return get(f"{job}/results/result")


def fetch_gaia(
    columns: str, query: str = GAIA_QUERY, folder: Path | None = None
) -> np.ndarray:
    """Return Gaia columns for the stars in the slice that match a query.

    Args:
        columns: Columns to select.
        query: ADQL with places for the columns and the longitude limits.
        folder: Where to save the rows of each strip of longitude.
    """

    def download(low: int) -> np.ndarray:
        limits = {"low": low, "high": low + GAIA_STEP_DEG}
        count_query = query.format(columns="COUNT(*) AS n", **limits)
        expected = int(run_gaia_query(count_query).split()[1])
        reader = csv.reader(
            io.StringIO(run_gaia_query(query.format(columns=columns, **limits)))
        )
        names = next(reader)
        rows = typed_rows(names, list(reader), {"source_id"})
        if rows.size != expected:
            raise RuntimeError(f"Gaia returned {rows.size} rows of {expected}")
        print(f"Gaia: {rows.size} rows from l = {low}°", flush=True)
        return rows

    def fetch(low: int) -> np.ndarray:
        return saved(folder, f"l-{low}-{GAIA_STEP_DEG}", partial(download, low))

    low, high = (int(limit) for limit in LONGITUDE_RANGE)
    with ThreadPoolExecutor(3) as pool:
        return np.concatenate(list(pool.map(fetch, range(low, high, GAIA_STEP_DEG))))


def split_query(query: str, low: float, high: float) -> list[list[str]]:
    """Run a query on a range of longitude, in smaller parts if it is stopped."""
    try:
        reader = csv.reader(
            io.StringIO(run_gaia_query(query.format(low=low, high=high)))
        )
    except RuntimeError:
        if high - low < 2 * GAIA_DR4_MIN_STEP_DEG:
            raise
        middle = round((low + high) / 2, 6)
        return split_query(query, low, middle) + split_query(query, middle, high)[1:]
    rows = list(reader)
    if len(rows) > GAIA_MAX_ROWS:
        raise RuntimeError("Gaia returned as many rows as the limit allows")
    print(f"Gaia DR4: {len(rows) - 1} rows from l = {low}° to {high}°", flush=True)
    return rows


def slice_pixels() -> list[int]:
    """Return the pixels of sky that the slice covers, from its bright stars."""
    low, high = LONGITUDE_RANGE
    bright = run_gaia_query(GAIA_PIXEL_QUERY.format(low=low, high=high)).split()[1:]
    return sorted({int(source_id) // GAIA_DR4_PIXEL for source_id in bright})


def fetch_dr4_stars(expected: int, folder: Path | None = None) -> np.ndarray:
    """Return red clump candidates in the slice from Gaia DR4.

    Args:
        expected: Number of candidates that the archive counts in the slice.
        folder: Where to save the rows of each pixel of sky.
    """
    low, high = LONGITUDE_RANGE

    def download(pixel: int) -> np.ndarray:
        first = pixel * GAIA_DR4_PIXEL
        query = GAIA_DR4_QUERY.format(
            low=low, high=high, first=first, last=first + GAIA_DR4_PIXEL
        )
        names, *rows = csv.reader(io.StringIO(run_gaia_query(query)))
        return typed_rows(names, rows, {"source_id"})

    def fetch(pixel: int) -> np.ndarray:
        return saved(folder, f"pixel-{pixel}", partial(download, pixel))

    with ThreadPoolExecutor(3) as pool:
        rows = np.concatenate(list(pool.map(fetch, slice_pixels())))
    if rows.size != expected:
        # A saved pixel is wrong, so none can be trusted on the next run.
        if folder is not None:
            shutil.rmtree(folder, ignore_errors=True)
        raise RuntimeError(f"Gaia returned {rows.size} rows of {expected}")
    return rows


def fetch_dr4_counts(kind: str, folder: Path | None = None) -> np.ndarray:
    """Count DR4 stars in the slice in steps of half a magnitude in G_RVS."""
    query = GAIA_DR4_COUNT_QUERIES[kind]
    edges = np.arange(*LONGITUDE_RANGE, GAIA_DR4_STEP_DEG).tolist()

    def download(low: float) -> np.ndarray:
        _, *rows = split_query(query, low, low + GAIA_DR4_STEP_DEG)
        return np.array([(float(step), int(stars)) for step, stars in rows], float)

    def fetch(low: float) -> np.ndarray:
        name = f"l-{low}-{GAIA_DR4_STEP_DEG}"
        return saved(folder, name, partial(download, low))

    totals: Counter[int] = Counter()
    with ThreadPoolExecutor(3) as pool:
        for rows in pool.map(fetch, edges):
            for step, stars in rows.reshape(-1, 2):
                totals[round(float(step))] += int(stars)
    return np.array(
        [(step / 2, stars) for step, stars in sorted(totals.items())],
        [("brightest_g_rvs", "f8"), ("stars", "i8")],
    )


def fetch_apogee(folder: Path | None = None) -> np.ndarray:
    """Return APOGEE stars in the slice, one row for each."""

    def download(low: int) -> np.ndarray:
        query = APOGEE_QUERY.format(low=low, high=low + APOGEE_STEP_DEG)
        form = urllib.parse.urlencode({"cmd": query, "format": "csv"})

        def action() -> str:
            with urllib.request.urlopen(f"{APOGEE_URL}?{form}", timeout=300) as reply:
                return reply.read().decode()

        # The first line names the table.
        rows = list(csv.reader(io.StringIO(retry(action))))[1:]
        if len(rows) < 2 or rows[0][0] != "source_id" or len(rows) > APOGEE_MAX_ROWS:
            raise RuntimeError(
                f"Unexpected reply from APOGEE at l = {low}°: {rows[:2]}"
            )
        return typed_rows(rows[0], rows[1:], {"source_id", "aspcapflag", "bitmask"})

    def fetch(low: int) -> np.ndarray:
        return saved(folder, f"l-{low}-{APOGEE_STEP_DEG}", partial(download, low))

    low, high = (int(limit) for limit in LONGITUDE_RANGE)
    with ThreadPoolExecutor(3) as pool:
        return np.concatenate(list(pool.map(fetch, range(low, high, APOGEE_STEP_DEG))))


def red_clump_request(tier: str) -> dict[str, object]:
    """Everything that decides which red clump rows are kept."""
    return {
        "url": RED_CLUMP_URL,
        "file": RED_CLUMP_FILES[tier],
        "dtype": RED_CLUMP_DTYPE.descr,
        "longitude_range_deg": LONGITUDE_RANGE,
    }


def aspgap_request(wanted: np.ndarray) -> dict[str, object]:
    """Everything that decides which AspGap rows are kept."""
    ids = np.sort(wanted).astype("<i8").tobytes()
    return {
        "url": ASPGAP_URL,
        "columns": ASPGAP_COLUMNS,
        "wanted_sha256": hashlib.sha256(ids).hexdigest(),
    }


def gaia_request(columns: str, query: str = GAIA_QUERY) -> dict[str, object]:
    """Everything that decides which Gaia rows and columns are returned."""
    return {
        "url": GAIA_URL,
        "query": query,
        "columns": columns,
        "longitude_range_deg": LONGITUDE_RANGE,
    }


def cached(
    path: Path, request: dict[str, object], fetch: Callable[[], np.ndarray]
) -> tuple[np.ndarray, dict[str, object] | None]:
    """Load a saved table, or fetch and save it.

    Returns the rows and the record of the run that fetched them. The record is
    None for a file saved before requests were recorded.
    """
    sidecar = path.with_suffix(".request.json")
    # Through JSON, so that tuples compare equal to the lists read back.
    request = json.loads(json.dumps(request))
    record = None
    if path.exists():
        if sidecar.exists():
            record = json.loads(sidecar.read_text(encoding="utf-8"))
            if record["parameters"] != request:
                raise SystemExit(
                    f"{path} was fetched with a different request. "
                    "Delete it to fetch it again."
                )
        else:
            print(f"Warning: {path} has no record of its request, so is unchecked")
    else:
        unfinished = path.with_suffix(".partial.npy")
        np.save(unfinished, fetch())
        record = run_metadata(request, seed=None)
        # The record goes first, so that a saved table never lacks one.
        sidecar.write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")
        unfinished.rename(path)
    rows = np.load(path)
    print(f"{path}: {rows.size} rows", flush=True)
    return rows, record


def fetch_apogee_aspgap(
    stage: Callable[[str, dict[str, object], Callable[[], np.ndarray]], np.ndarray],
    parts: Callable[[str, dict[str, object]], Path],
    data_dir: Path,
    apogee_ids: np.ndarray,
) -> np.ndarray:
    """Fetch AspGap chemistry for the APOGEE stars that are in the Gaia file.

    The main AspGap file holds red clump stars only.
    """
    gaia = np.load(data_dir / "slice_gaia.npy")["source_id"]
    shared = np.intersect1d(apogee_ids, gaia)
    request = aspgap_request(shared)
    fetch = partial(fetch_aspgap, shared, parts("apogee_aspgap", request))
    return stage("apogee_aspgap", request, fetch)


def fetch_dust_maps(
    stage: Callable[[str, dict[str, object], Callable[[], np.ndarray]], np.ndarray],
) -> dict[str, tuple[int, ...]]:
    """Fetch both dust maps, and return the number of shells and cells in each."""
    shapes: dict[str, tuple[int, ...]] = {}
    for name, (file, size, shells) in DUST_MAPS.items():
        request: dict[str, object] = {
            "url": DUST_URL.format(file),
            "size_bytes": size,
            "shells": shells,
            "longitude_range_deg": LONGITUDE_RANGE,
            "latitude_range_deg": DUST_LATITUDE_RANGE,
            "nside": DUST_NSIDE,
        }
        stage(f"dust_{name}_distances", request, partial(fetch_dust_distances, name))
        density = stage(f"dust_{name}", request, partial(fetch_dust, name))
        shapes[name] = density.shape
    return shapes


def fetch_first_pass(
    stage: Callable[[str, dict[str, object], Callable[[], np.ndarray]], np.ndarray],
    parts: Callable[[str, dict[str, object]], Path],
) -> dict[str, np.ndarray]:
    """Fetch the red clump catalogues, Gaia and AspGap, and return each table.

    Args:
        stage: Loads or fetches one table.
        parts: Gives the folder for the parts of one table.
    """

    def red_clump(tier: str) -> np.ndarray:
        request = red_clump_request(tier)
        folder = parts(tier, request)
        return stage(tier, request, partial(fetch_red_clump, tier, folder))

    def gaia() -> np.ndarray:
        request = gaia_request(GAIA_COLUMNS)
        folder = parts("gaia", request)
        fetch = partial(fetch_gaia, GAIA_COLUMNS, folder=folder)
        return stage("gaia", request, fetch)

    independent: dict[str, Callable[[], np.ndarray]] = {
        "tier1": partial(red_clump, "tier1"),
        "tier2": partial(red_clump, "tier2"),
        "gaia": gaia,
    }
    with ThreadPoolExecutor(len(independent)) as pool:
        futures = {name: pool.submit(job) for name, job in independent.items()}
        tables = {name: future.result() for name, future in futures.items()}
    wanted = np.union1d(tables["tier1"]["source_id"], tables["tier2"]["source_id"])
    request = aspgap_request(wanted)
    tables["aspgap"] = stage(
        "aspgap", request, partial(fetch_aspgap, wanted, parts("aspgap", request))
    )
    return tables


def parse_args() -> argparse.Namespace:
    """Read the command line."""
    parser = argparse.ArgumentParser(description="Download the development slice.")
    extra = parser.add_mutually_exclusive_group()
    extra.add_argument("--velocities", action="store_true")
    extra.add_argument("--parent", action="store_true")
    extra.add_argument("--dr4", action="store_true")
    extra.add_argument("--apogee", action="store_true")
    extra.add_argument("--dust", action="store_true")
    parser.add_argument("--data-dir", type=Path, default=Path("data"))
    return parser.parse_args()


def main() -> None:
    """Fetch each source in turn, and record what was fetched."""
    args = parse_args()
    args.data_dir.mkdir(parents=True, exist_ok=True)

    fetches: dict[str, dict[str, object] | None] = {}

    def stage(
        name: str, request: dict[str, object], fetch: Callable[[], np.ndarray]
    ) -> np.ndarray:
        path = args.data_dir / f"slice_{name}.npy"
        rows, fetches[name] = cached(path, request, fetch)
        # The table is complete, so its parts are no longer needed.
        for folder in args.data_dir.glob(f"{path.stem}.*.chunks"):
            shutil.rmtree(folder)
        return rows

    def parts(name: str, request: dict[str, object]) -> Path:
        return chunk_folder(args.data_dir / f"slice_{name}.npy", request)

    def write_record(name: str, parameters: dict[str, object]) -> None:
        record = args.data_dir / f"{name}.json"
        metadata = run_metadata(parameters | {"fetches": fetches}, seed=None)
        record.write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
        print(f"Wrote {record}")

    if args.dr4:
        kept = {}
        for kind, query in GAIA_DR4_COUNT_QUERIES.items():
            name = f"dr4_{kind}_counts"
            request = gaia_request("", query)
            counts = stage(
                name, request, partial(fetch_dr4_counts, kind, parts(name, request))
            )
            kept[kind] = int(counts["stars"].sum())
        request = gaia_request(GAIA_DR4_COLUMNS, GAIA_DR4_QUERY)
        rows = stage(
            "dr4",
            request,
            partial(fetch_dr4_stars, kept["candidates"], parts("dr4", request)),
        )
        write_record("slice_dr4_record", {"counted": kept, "rows_kept": int(rows.size)})
        return
    if args.dust:
        shapes = fetch_dust_maps(stage)
        write_record("slice_dust_record", {"shells_and_cells": shapes})
        return
    if args.apogee:
        request = {
            "url": APOGEE_URL,
            "query": APOGEE_QUERY,
            "longitude_range_deg": LONGITUDE_RANGE,
        }
        rows = stage("apogee", request, partial(fetch_apogee, parts("apogee", request)))
        ids = rows["source_id"]
        chemistry = fetch_apogee_aspgap(stage, parts, args.data_dir, ids)
        kept = {"apogee": int(rows.size), "apogee_aspgap": int(chemistry.size)}
        write_record("slice_apogee_record", {"rows_kept": kept})
        return
    if args.velocities:
        request = gaia_request(GAIA_VELOCITY_COLUMNS)
        folder = parts("velocities", request)
        rows = stage(
            "velocities",
            request,
            partial(fetch_gaia, GAIA_VELOCITY_COLUMNS, folder=folder),
        )
        write_record(
            "slice_velocities",
            {
                "longitude_range_deg": LONGITUDE_RANGE,
                "gaia_url": GAIA_URL,
                "gaia_query": GAIA_QUERY,
                "gaia_columns": GAIA_VELOCITY_COLUMNS,
                "rows_kept": int(rows.size),
            },
        )
        return
    if args.parent:
        request = gaia_request(GAIA_PARENT_COLUMNS, GAIA_PARENT_QUERY)
        folder = parts("parent", request)
        rows = stage(
            "parent",
            request,
            partial(fetch_gaia, GAIA_PARENT_COLUMNS, GAIA_PARENT_QUERY, folder),
        )
        parent_ids = np.sort(rows["source_id"])
        request = aspgap_request(parent_ids)
        chemistry = stage(
            "parent_aspgap",
            request,
            partial(fetch_aspgap, parent_ids, parts("parent_aspgap", request)),
        )
        write_record(
            "slice_parent",
            {
                "longitude_range_deg": LONGITUDE_RANGE,
                "aspgap_url": ASPGAP_URL,
                "gaia_url": GAIA_URL,
                "gaia_query": GAIA_PARENT_QUERY,
                "gaia_columns": GAIA_PARENT_COLUMNS,
                "rows_kept": {
                    "parent": int(rows.size),
                    "parent_aspgap": int(chemistry.size),
                },
            },
        )
        return

    tables = fetch_first_pass(stage, parts)
    write_record(
        "slice",
        {
            "longitude_range_deg": LONGITUDE_RANGE,
            "red_clump_url": RED_CLUMP_URL,
            "red_clump_files": RED_CLUMP_FILES,
            "aspgap_url": ASPGAP_URL,
            "gaia_url": GAIA_URL,
            "gaia_query": GAIA_QUERY,
            "gaia_columns": GAIA_COLUMNS,
            "rows_kept": {name: int(rows.size) for name, rows in tables.items()},
        },
    )


if __name__ == "__main__":
    main()
