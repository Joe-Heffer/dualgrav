"""Checks on the size of the tilt term and of the difference in mean radius."""

import numpy as np
import pytest

from dualgrav.estimators import jeans_from_stars
from dualgrav.kinematics import (
    CORRELATIONS,
    SUN_RADIUS_PC,
    galactocentric_motion,
    radial_noise,
    vertical_velocity_variance,
)
from dualgrav.mock import MeasurementErrors, Stars, observe
from dualgrav.sample import galactic_position
from dualgrav.tilt import (
    Measured,
    ScaleLengths,
    aligned_cross_term,
    matching_weights,
    radius_effect,
    remove_flow,
    tilt_term,
    window_mean,
)
from dualgrav.units import KMS_TO_PC_PER_MYR

MEASUREMENTS = ("ra", "dec", "parallax", "pmra", "pmdec", "radial_velocity")


ASTROPY = {
    "ra": [320.0, 40.0, 350.0, 266.0, 85.0],
    "dec": [45.0, 60.0, 5.0, -28.0, 30.0],
    "distance": [1000.0, 1500.0, 800.0, 2000.0, 2000.0],
    "pmra": [3.0, -5.0, 10.0, 1.0, 2.0],
    "pmdec": [-4.0, 2.0, 7.0, -3.0, -1.0],
    "radial_velocity": [-20.0, 35.0, -60.0, 80.0, -50.0],
    "l": [88.55668, 136.116416, 84.977327, 0.612267, 178.451733],
    "b": [-3.298302, -0.06316, -51.007329, 0.79267, -0.480438],
    "planar_distance": [998.33989, 1499.99961, 503.24147, 1999.87235, 1999.96578],
    "z": [-36.797509, 21.889452, -601.090681, 43.395951, 9.101074],
    "radius": [8235.669034, 9339.162269, 8172.877789, 6200.252267, 10199.352416],
    "azimuth": [0.121482, 0.111568, 0.061393, 0.003447, 0.005298],
    "v_radius": [12.890618, 20.422535, 50.88375, -90.783697, -59.34599],
    "v_z": [-15.014906, 5.770404, 54.853099, -14.82073, 18.568682],
}
"""Five stars from ``astropy.coordinates.Galactocentric`` in astropy 8.0.3.

The settings are galcen_distance = 8.2 kpc, z_sun = 20.8 pc, galcen_v_sun =
(11.1, 242.24, 7.25) km/s, and galcen_coord = (266.40499, -28.93617) degrees. The last
two stars are close to the centre and the anticentre, where the tilt of the plane
changes the height most.
"""


def test_motion_matches_astropy():
    stars = {name: np.array(values) for name, values in ASTROPY.items()}
    stars["parallax"] = 1000 / stars["distance"]
    motion = galactocentric_motion(*(stars[name] for name in MEASUREMENTS))
    assert motion["radius"] == pytest.approx(stars["radius"], abs=0.05)
    assert motion["azimuth"] == pytest.approx(stars["azimuth"], abs=1e-5)
    assert motion["v_radius"] == pytest.approx(stars["v_radius"], abs=3e-3)
    assert motion["v_z"] == pytest.approx(stars["v_z"], abs=2e-3)


def test_position_matches_astropy():
    stars = {name: np.array(values) for name, values in ASTROPY.items()}
    distance, z = galactic_position(1000 / stars["distance"], stars["l"], stars["b"])
    # Each axis is published to 5 decimals of a degree. That is 2e-4 pc at 2 kpc.
    assert distance == pytest.approx(stars["planar_distance"], abs=1e-3)
    assert z == pytest.approx(stars["z"], abs=1e-3)


def test_plane_tilt_is_not_mistaken_for_velocity_tilt():
    """Uncoupled radial and vertical motions stay uncoupled.

    Without the rotation to the plane, the cross term would be about 8 km²/s² here.
    """
    n = 400_000
    rng = np.random.default_rng(1)
    stars = Stars(np.full(n, 400.0), rng.normal(0, 20, n) * KMS_TO_PC_PER_MYR)
    seen = observe(stars, 60.0, MeasurementErrors(), rng)
    motion = galactocentric_motion(*(seen[name] for name in MEASUREMENTS))
    product = motion["v_radius"] * motion["v_z"]
    noise = product.std() / np.sqrt(n)
    assert product.mean() == pytest.approx(0, abs=3 * noise)
    assert noise < 2


def test_circular_orbits_have_no_radial_velocity():
    rng = np.random.default_rng(1)
    stars = Stars(rng.uniform(-1200, 1200, 1000), rng.normal(0, 40, 1000))
    seen = observe(stars, 0.0, MeasurementErrors(), rng)
    motion = galactocentric_motion(*(seen[name] for name in MEASUREMENTS))
    # The axes are an exact rotation, so only rounding is left.
    assert np.abs(motion["v_radius"]).max() < 1e-9


@pytest.mark.parametrize(
    "errors",
    [
        MeasurementErrors(parallax=0.01),
        MeasurementErrors(proper_motion=0.3),
        MeasurementErrors(radial_velocity=5.0),
    ],
)
def test_radial_noise_matches_scatter(errors):
    """The first-order variance and covariance match those from random errors."""
    n = 100_000
    stars = Stars(np.full(n, 700.0), np.random.default_rng(1).normal(0, 20, n))
    # The same random seed gives the same stars with and without errors.
    exact, seen = (
        observe(stars, 30.0, e, np.random.default_rng(2))
        for e in (MeasurementErrors(), errors)
    )
    true, found = (
        galactocentric_motion(*(columns[name] for name in MEASUREMENTS))
        for columns in (exact, seen)
    )
    radial, vertical = (found[name] - true[name] for name in ("v_radius", "v_z"))
    variance, covariance = radial_noise(seen)
    assert np.mean(radial**2) == pytest.approx(variance.mean(), rel=0.05)
    noise = np.std(radial * vertical) / np.sqrt(n)
    assert np.mean(radial * vertical) == pytest.approx(covariance.mean(), abs=4 * noise)
    assert abs(covariance.mean()) > 8 * noise  # the check can tell it from zero


def noisy_stars(n: int) -> dict[str, np.ndarray]:
    """Stars across the slice, with a different error and correlation for each."""
    rng = np.random.default_rng(1)
    stars = Stars(rng.uniform(-1200, 1200, n), rng.normal(0, 30, n))
    seen = observe(stars, 40.0, MeasurementErrors(), rng)
    names = MEASUREMENTS[2:]
    seen |= {
        f"{name}_error": rng.uniform(0.5, 1.5, n) * size
        for name, size in zip(names, (0.02, 0.05, 0.05, 1.5), strict=True)
    }
    # Below 0.5 in size, any three correlations are possible together.
    return seen | {name: rng.uniform(-0.45, 0.45, n) for name in CORRELATIONS}


def test_radial_noise_matches_correlated_scatter():
    """Variance and covariance match random errors with Gaia-like correlations."""
    n = 100_000
    one = {name: values[:1] for name, values in noisy_stars(1).items()}
    one |= dict(zip(CORRELATIONS, np.array([[0.6], [-0.5], [0.2]]), strict=True))
    one["parallax_error"] = 0.01 * one["parallax"]
    a, b, c = (one[name][0] for name in CORRELATIONS)
    matrix = np.array([[1, a, b, 0], [a, 1, c, 0], [b, c, 1, 0], [0, 0, 0, 1]])
    errors = np.array([one[f"{name}_error"][0] for name in MEASUREMENTS[2:]])
    true = np.array([one[name][0] for name in MEASUREMENTS[2:]])
    drawn = np.random.default_rng(2).multivariate_normal(
        true, matrix * np.outer(errors, errors), n
    )
    motion = galactocentric_motion(one["ra"], one["dec"], *drawn.T)
    radial, vertical = (
        motion[name] - motion[name].mean() for name in ("v_radius", "v_z")
    )
    variance, covariance = radial_noise(one)
    # The variance of a Gaussian sample has a relative error of sqrt(2/n) = 0.45%.
    assert np.mean(radial**2) == pytest.approx(variance[0], rel=0.02)
    noise = np.std(radial * vertical) / np.sqrt(n)
    assert np.mean(radial * vertical) == pytest.approx(covariance[0], abs=4 * noise)
    # The check can tell these from the results for independent errors.
    independent = radial_noise(
        {name: values for name, values in one.items() if name not in CORRELATIONS}
    )
    assert abs(np.mean(radial**2) / independent[0][0] - 1) > 0.05
    assert abs(np.mean(radial * vertical) - independent[1][0]) > 8 * noise


def test_radial_noise_matches_numerical_derivatives():
    """The derivatives equal small finite differences, for every star."""
    stars = noisy_stars(1000)
    names = MEASUREMENTS[2:]
    step = 1e-4
    changes = []
    for changed in names:
        up, down = (
            galactocentric_motion(
                stars["ra"],
                stars["dec"],
                *(
                    stars[name]
                    + sign * step * stars[f"{name}_error"] * (name == changed)
                    for name in names
                ),
            )
            for sign in (1, -1)
        )
        changes.append([(up[v] - down[v]) / (2 * step) for v in ("v_radius", "v_z")])
    jacobian = np.array(changes)
    matrix = np.zeros((4, 4, 1000)) + np.eye(4)[:, :, None]
    for name, (i, j) in zip(CORRELATIONS, ((0, 1), (0, 2), (1, 2)), strict=True):
        matrix[i, j] = matrix[j, i] = stars[name]
    expected = np.einsum("ian,ijn,jbn->abn", jacobian, matrix, jacobian)
    variance, covariance = radial_noise(stars)
    # Rounding in speeds of 300 km/s, divided by the step, is about 1e-9 km/s. The
    # step leaves a relative error of about (1e-4 * 0.1)² = 1e-10.
    assert variance == pytest.approx(expected[0, 0], rel=1e-6)
    assert covariance == pytest.approx(expected[0, 1], abs=1e-6)
    vertical = vertical_velocity_variance(
        *(stars[name] for name in MEASUREMENTS[:5]),
        *(stars[f"{name}_error"] for name in names),
        *(stars[name] for name in CORRELATIONS),
    )
    assert vertical == pytest.approx(expected[1, 1], rel=1e-6)


@pytest.mark.parametrize("fraction", [0.1, 1.0, 3.0])
def test_radial_noise_is_first_order_for_large_parallax_errors(fraction):
    """The noise grows as the square of the error, even past the parallax itself.

    A step of one standard error divides by zero when the two are equal.
    """
    stars = noisy_stars(1000)
    for name in MEASUREMENTS[3:]:
        stars[f"{name}_error"] = np.zeros(1000)
    small, large = (
        radial_noise(stars | {"parallax_error": size * stars["parallax"]})
        for size in (1e-3, fraction)
    )
    ratio = (fraction / 1e-3) ** 2
    for before, after in zip(small, large, strict=True):
        assert np.isfinite(after).all()
        assert after == pytest.approx(before * ratio, rel=1e-9)


def test_window_mean_uses_the_weights_of_the_jeans_estimate():
    """The tilt term can only be added to the estimate if the weights match.

    For stars with v² = z² + constant and uniform density, the Jeans estimate is the
    average of ∂v²/∂z = 2 z with those weights.
    """
    z = np.linspace(200.0, 600.0, 200_001)
    v = np.sqrt(z**2 + 1e6)
    estimate, _ = jeans_from_stars(z, v, 400.0, 200.0, subtract_mean=False)
    assert window_mean(2 * z, z, 400.0, 200.0).value == pytest.approx(
        estimate, rel=1e-4
    )


def test_window_mean_error_matches_scatter():
    rng = np.random.default_rng(1)
    results = [
        window_mean(rng.normal(3, 2, 400), rng.uniform(200, 600, 400), 400.0, 200.0)
        for _ in range(2000)
    ]
    values = np.array([result.value for result in results])
    assert values.mean() == pytest.approx(3, abs=0.02)
    assert values.std() == pytest.approx(
        np.mean([result.error for result in results]), rel=0.06
    )


def test_remove_flow_leaves_only_the_spread():
    rng = np.random.default_rng(1)
    x, y = rng.uniform(7000, 9000, 1000), rng.uniform(0, 0.3, 1000)
    flow = 5 + 0.01 * x - 30 * y
    assert remove_flow(flow, [x, y]) == pytest.approx(np.zeros(1000), abs=1e-9)
    assert np.abs(remove_flow(flow, [y])).max() > 1


def test_tilt_term_matches_numerical_gradient():
    """The formula equals (1/(R ν)) ∂(R ν C)/∂R for exponential ν and C."""
    lengths = ScaleLengths(Measured(2600.0, 0.0), Measured(4500.0, 0.0))

    def flux(radius):
        return radius * np.exp(-radius / 2600.0) * 40 * np.exp(-radius / 4500.0)

    radius = 8200.0
    numerical = (flux(radius + 1) - flux(radius - 1)) / 2
    numerical /= radius * np.exp(-radius / 2600.0)
    cross = Measured(40 * np.exp(-radius / 4500.0), 0.0)
    term, sampling, scale = tilt_term(cross, radius, lengths)
    # From (km/s)²/pc to km/s/Myr.
    assert term == pytest.approx(numerical * KMS_TO_PC_PER_MYR, rel=1e-6)
    assert sampling == scale == 0


def test_tilt_term_errors_match_scatter():
    rng = np.random.default_rng(1)
    cross = Measured(50.0, 5.0)
    lengths = ScaleLengths(Measured(2600.0, 50.0), Measured(4500.0, 100.0))
    _, sampling, scale = tilt_term(cross, 8200.0, lengths)
    draws = [
        tilt_term(
            Measured(rng.normal(50, 5), 0.0),
            8200.0,
            ScaleLengths(
                Measured(rng.normal(2600, 50), 0.0),
                Measured(rng.normal(4500, 100), 0.0),
            ),
        )[0]
        for _ in range(20_000)
    ]
    assert np.std(draws) == pytest.approx(np.hypot(sampling, scale), rel=0.03)


def test_aligned_cross_term_matches_rotated_velocities():
    rng = np.random.default_rng(1)
    z = 1500.0
    angle = np.arctan2(z, SUN_RADIUS_PC)
    along, across = rng.normal(0, 60, 400_000), rng.normal(0, 35, 400_000)
    v_radius = along * np.cos(angle) - across * np.sin(angle)
    v_z = along * np.sin(angle) + across * np.cos(angle)
    expected = aligned_cross_term(v_radius.var(), v_z.var(), SUN_RADIUS_PC, z)
    assert np.mean(v_radius * v_z) == pytest.approx(expected, rel=0.03)
    assert aligned_cross_term(1.0, 1.0, SUN_RADIUS_PC, z) == 0


def test_radius_effect():
    """One scale length further out, the pull is smaller by a factor of e."""
    exact = Measured(2600.0, 0.0)
    change, error = radius_effect([2.0], exact, [exact])
    assert change == pytest.approx(2 * (np.exp(-1) - 1))
    assert error == 0
    change, error = radius_effect([1.5], Measured(-26.0, 13.0), [exact])
    assert change == pytest.approx(0.015, rel=0.01)
    assert error == pytest.approx(0.0075, rel=0.02)


def test_radius_effect_of_two_parts():
    offset = Measured(200.0, 20.0)
    disc, halo = Measured(2600.0, 500.0), Measured(5200.0, 1000.0)
    both, _ = radius_effect([1.5, 0.4], offset, [disc, halo])
    each = [radius_effect([1.5], offset, [disc]), radius_effect([0.4], offset, [halo])]
    assert both == pytest.approx(sum(change for change, _ in each))
    # Parts with the same length act as one, including the shared error of the offset.
    exact = Measured(2600.0, 0.0)
    assert radius_effect([1.5, 0.4], offset, [exact, exact]) == pytest.approx(
        radius_effect([1.9], offset, [exact])
    )
    # A part that does not change with radius adds nothing.
    flat = Measured(1e12, 0.0)
    assert radius_effect([1.5, 0.4], offset, [disc, flat]) == pytest.approx(
        each[0], rel=1e-6
    )


def test_radius_effect_error_matches_scatter():
    rng = np.random.default_rng(1)
    parts = [1.5, 0.4]
    _, error = radius_effect(
        parts,
        Measured(200.0, 10.0),
        [Measured(2600.0, 130.0), Measured(5200.0, 260.0)],
    )
    draws = [
        radius_effect(
            parts,
            Measured(rng.normal(200, 10), 0.0),
            [
                Measured(rng.normal(2600, 130), 0.0),
                Measured(rng.normal(5200, 260), 0.0),
            ],
        )[0]
        for _ in range(20_000)
    ]
    assert np.std(draws) == pytest.approx(error, rel=0.03)


def test_matching_weights_give_the_wanted_histogram():
    rng = np.random.default_rng(1)
    x, wanted = rng.uniform(0, 10, 5000), 10 * rng.beta(2, 4, 500)
    x_weights, wanted_weights = rng.uniform(0, 1, 5000), rng.uniform(0, 1, 500)
    edges = np.linspace(0, 10, 11)
    factors = matching_weights(x, wanted, edges, x_weights, wanted_weights)
    np.testing.assert_allclose(
        np.histogram(x, edges, weights=factors * x_weights)[0],
        np.histogram(wanted, edges, weights=wanted_weights)[0],
        atol=1e-9,
    )
    with pytest.raises(ValueError, match="nothing to be matched"):
        matching_weights(x[x > 2], wanted, edges, x_weights[x > 2], wanted_weights)
