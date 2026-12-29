"""Checks of the dust map lookup and the selection fits against known answers."""

import sys
from pathlib import Path

import numpy as np
import pytest

from dualgrav.dustmap import dust_in_front, healpix_nested, shell_edges
from dualgrav.selection import cluster_ratio, fit_logistic, logistic, smoothed_share

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

import fetch_development_slice as fetch
import selection_model as model


def test_sky_cells_match_healpy():
    """Reference cells are from healpy 1.18, with nest=True and lonlat=True."""
    longitude = np.array([60.0, 75.3, 89.9, 101.7, 119.9, 33.0, 250.0])
    latitude = np.array([5.0, -12.4, 48.2, -70.0, 85.0, -41.0, 60.0])
    expected = [372077, 361552, 23893, 598780, 130681, 563573, 184647]
    np.testing.assert_array_equal(healpix_nested(longitude, latitude, 256), expected)


def test_sky_cells_have_equal_areas_and_nest():
    rng = np.random.default_rng(1)
    n = 480_000
    longitude = rng.uniform(0, 360, n)
    latitude = np.degrees(np.arcsin(rng.uniform(-1, 1, n)))
    cells = healpix_nested(longitude, latitude, 4)
    counts = np.bincount(cells, minlength=192)
    mean = n / 192
    assert counts.size == 192
    assert np.abs(counts - mean).max() < 5 * np.sqrt(mean)
    # Four cells of one size fill each cell of the next.
    np.testing.assert_array_equal(healpix_nested(longitude, latitude, 8) // 4, cells)
    with pytest.raises(ValueError, match="power of two"):
        healpix_nested(longitude, latitude, 6)


def test_uniform_dust_grows_with_distance():
    centres = np.geomspace(50.0, 2000.0, 300)
    start, end = shell_edges(centres)[[0, -1]]
    density = np.array([[2.0, 0.0]]).repeat(300, axis=0)
    distance = np.array([start / 2, 333.3, 1234.5, 1234.5, end * 1.01])
    cell = np.array([0, 0, 0, 1, 0])
    found = dust_in_front(density, centres, cell, distance)
    expected = [0.0, 2 * (333.3 - start), 2 * (1234.5 - start), 0.0, np.nan]
    np.testing.assert_allclose(found, expected, rtol=1e-10)


def test_only_cells_in_the_slice_are_requested():
    """Every cell must hold part of the slice."""
    longitude = np.arange(0.0, 360.0, 0.05)
    grid = np.meshgrid(longitude[(longitude < 59.7) | (longitude > 120.3)], [6.0, -30])
    outside = healpix_nested(grid[0].ravel(), grid[1].ravel(), fetch.DUST_NSIDE)
    assert not np.isin(outside, fetch.dust_cells()).any()


@pytest.mark.parametrize("newline", [b"\n", b"\r\n"])
def test_multipart_reply_is_split_even_with_a_header_inside(newline):
    lines = [b"--XYZ", b"Content-Type: x/y", b"Content-Range: bytes 1-2/100", b"", b""]
    inner = newline.join(lines)
    contents = [(5, b"ab" + inner + b"cd"), (90, b"\x00\x01")]
    reply = b""
    for start, data in contents:
        span = b"%d-%d" % (start, start + len(data) - 1)
        reply += newline + inner.replace(b"1-2", span) + data
    assert fetch.split_multipart(reply + newline + b"--XYZ--") == contents
    assert fetch.split_multipart(b"<html></html>") == []


def test_logistic_fit_of_groups_gives_their_shares():
    """With one constant for each group, the fit must return the shares."""
    group = np.repeat([0, 1], [400, 1000])
    outcome = np.concatenate([np.arange(400) < 100, np.arange(1000) < 900])
    design = np.eye(2)[group]
    beta = fit_logistic(design, outcome, ridge=1e-9)
    np.testing.assert_allclose(logistic(beta), [0.25, 0.9], rtol=1e-8)
    # A weight of two counts a star twice.
    doubled = fit_logistic(design, outcome, 1.0 + outcome, ridge=1e-9)
    np.testing.assert_allclose(logistic(doubled), [200 / 500, 1800 / 1900], rtol=1e-8)


def test_logistic_fit_recovers_a_slope_and_survives_no_overlap():
    rng = np.random.default_rng(1)
    x = rng.normal(size=100_000)
    design = np.column_stack([np.ones_like(x), x])
    outcome = rng.random(x.size) < logistic(design @ [-2.0, 0.7])
    beta = fit_logistic(design, outcome)
    chance = logistic(design @ beta)
    curve = (design * (chance * (1 - chance))[:, None]).T @ design
    errors = np.sqrt(np.diag(np.linalg.inv(curve)))
    assert np.all(np.abs(beta - [-2.0, 0.7]) < 4 * errors)
    assert np.isfinite(fit_logistic(design, np.zeros(x.size, bool))).all()


def test_smoothed_share_lies_between_the_cell_and_its_surroundings():
    # Cell 0 keeps 1 of 2, cell 1 keeps 8 of 8, and cell 2 has no stars.
    kept = np.array([True, False, *[True] * 8])
    cell = np.array([0, 0, *[1] * 8])
    share = smoothed_share(kept, cell, np.array([0, 0, 0, 1]), 4, 10.0)
    np.testing.assert_allclose(share, [10 / 12, 17 / 18, 0.9, 0.9])


def test_cluster_error_counts_patches_and_not_stars():
    """Copying every star in its own patch must not shrink the error."""
    rng = np.random.default_rng(1)
    cluster = np.repeat(np.arange(50), 20)
    chance = np.repeat(rng.uniform(0.2, 0.8, 50), 20)
    found = (rng.random(1000) < chance).astype(float)
    predicted = np.full(1000, 0.5)
    once = cluster_ratio(found, predicted, cluster)
    twice = cluster_ratio(*(np.tile(x, 2) for x in (found, predicted, cluster)))
    assert twice == pytest.approx(once)
    assert once[0] == pytest.approx(found.mean() / 0.5)
    with pytest.raises(ValueError, match="two patches"):
        cluster_ratio(found, predicted, np.zeros(1000, int))


def sky(n: int, seed: int) -> model.Table:
    """Mock parent stars with dust near the plane and a known loss."""
    rng = np.random.default_rng(seed)
    height = rng.uniform(200, 1200, n) * rng.choice([-1, 1], n)
    dust = rng.exponential(0.2, n) * np.where(height > 0, 1.5, 0.5)
    share = np.exp(-dust)
    true_chance = 0.1 + 0.3 * np.abs(height) / 1200
    return {
        "height_pc": height,
        "radius_pc": rng.uniform(7000, 9000, n),
        "dust": dust,
        "cell_a_ks": np.where(rng.random(n) < 0.1, np.nan, 0.28 * dust),
        "share": share,
        "high_alpha": rng.random(n) < true_chance * share,
        "patch": rng.integers(0, 100, n),
    }


@pytest.mark.parametrize("version", model.VERSIONS)
def test_dust_fit_recovers_a_known_loss(version):
    stars = sky(200_000, 1)
    fit = model.fit_dust(stars, "high_alpha", version)
    share = model.share_behind_dust(fit, stars)
    # The lowest class keeps this share, and classes are compared with it.
    known = np.isfinite(stars["cell_a_ks"])
    dusty = stars["dust"] > model.CLASS_LIMITS[2]
    lowest = stars["dust"] < model.CLASS_LIMITS[0]
    if version == "catalogue_dust":
        dusty &= known
        lowest = stars["cell_a_ks"] < model.CATALOGUE_LIMITS[0]
        np.testing.assert_array_equal(share[~known], 1.0)
    truth = stars["share"][dusty].mean()
    if version != "smooth_dust":
        truth /= stars["share"][lowest].mean()
    assert share[dusty].mean() == pytest.approx(truth, abs=0.03)


def test_without_dust_nothing_is_corrected():
    stars = sky(10_000, 1)
    fit = model.fit_dust(stars, "high_alpha", "no_dust")
    np.testing.assert_array_equal(model.share_behind_dust(fit, stars), 1.0)


def test_lost_stars_are_put_back_in_the_pull():
    """Weights of one over the share kept must return the pull of all the stars."""
    rng = np.random.default_rng(1)
    n = 400_000
    side = rng.choice([-1, 1], n)
    height = side * rng.exponential(300, n)
    share = np.exp(-np.abs(height) / 600)
    kept = rng.random(n) < share
    stars = {
        "height_pc": height,
        "v": rng.normal(0, 20, n),
        "v_variance": np.zeros(n),
        "low_alpha": np.ones(n, bool),
        "high_alpha": np.ones(n, bool),
    }
    seen = {name: values[kept] for name, values in stars.items()}
    whole, lost, back = (
        model.pulls(table, dict.fromkeys(model.POPULATIONS, weight))
        for table, weight in (
            (stars, np.ones(n)),
            (seen, np.ones(kept.sum())),
            (seen, 1 / share[kept]),
        )
    )
    errors = np.hypot(back[..., 1], whole[..., 1])
    assert np.all(np.abs(back - whole)[..., 0] < 4 * errors)
    # An isothermal population with this fall in numbers has a pull of σ²/h.
    assert whole[0, :, 0] == pytest.approx(20**2 / 300 * 1.0227, rel=0.05)
    assert np.all(lost[..., 0] > whole[..., 0] + 4 * errors)


def test_draws_stay_finite_where_the_sky_map_has_few_stars():
    """A cell with one kept star must not get a share of zero in any draw."""
    parent = sky(20_000, 1)
    parent["patch"] = np.arange(20_000) % 100
    parent["patch"][:2] = 100
    parent["map_cell"] = parent["patch"] * 4
    parent["kept"] = np.arange(20_000) % 10 > 0
    parent["low_alpha"] = ~parent["high_alpha"]
    stars = {name: values[parent["kept"]] for name, values in parent.items()}
    stars["v"] = np.random.default_rng(1).normal(0, 20, stars["dust"].size)
    stars["v_variance"] = np.zeros(stars["dust"].size)
    refit = model.draw(parent, stars, "main")
    drawn = [refit(seed) for seed in np.random.SeedSequence(1).spawn(20)]
    assert np.isfinite(drawn).all()


def test_dust_limit_keeps_stars_up_to_the_limit():
    stars = {"dust": np.array([0.0, 0.28, 0.29]), "source_id": np.array([1, 2, 3])}
    kept = model.limit_dust(stars, 0.28)
    np.testing.assert_array_equal(kept["source_id"], [1, 2])
