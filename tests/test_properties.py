"""Rules that the code should obey for every input, tried on generated inputs.

Hypothesis picks the inputs. It is set to pick the same ones on every run. The
rules are exact in real arithmetic, so each tolerance covers rounding alone. All
were set from rounding arguments, given beside them, before the first run. Where
possible, the inputs are chosen so that no rounding differs and the tolerance is
zero.

A pass says nothing about inputs that were not tried.
"""

import numpy as np
import pytest
from hypothesis import given, settings
from hypothesis import strategies as st
from hypothesis.extra.numpy import arrays

from dualgrav.causebudget import (
    effective_surface_density,
    fit_template_cause_budget,
    mean_slab_density,
    shapley_budget,
)
from dualgrav.counts import fit_symmetric
from dualgrav.dynamics import leapfrog, trace_back_changing
from dualgrav.estimators import ESTIMATORS, jeans_central, jeans_from_stars, pointwise
from dualgrav.fullheight import jeans_strength
from dualgrav.kinematics import (
    MAS_PER_YEAR_TO_KMS,
    SUN_VERTICAL_VELOCITY_KMS,
    galactocentric_motion,
    vertical_velocity,
)
from dualgrav.losses import (
    abundance_least_squares,
    least_absolute,
    least_squares_free_density,
)
from dualgrav.mock import MeasurementErrors, Stars, observe
from dualgrav.potentials import DiscHaloPotential
from dualgrav.sample import DividingLine, galactic_position
from dualgrav.selfgravity import disc_acceleration
from dualgrav.units import KMS_TO_PC_PER_MYR, G

EPS = np.finfo(float).eps
"""Gap between 1 and the next number. One rounding is wrong by at most half of it."""

ALL_ESTIMATORS = {**ESTIMATORS, "pointwise": pointwise}
fixed_inputs = settings(derandomize=True, database=None, deadline=None)


@pytest.mark.parametrize("name", ALL_ESTIMATORS)
@fixed_inputs
@given(
    f=arrays(float, (3, 21), elements=st.floats(1e-6, 1.0)),
    power=st.integers(-100, 100),
)
def test_scale_of_the_density_does_not_matter(name, f, power):
    """Multiplying f by a positive constant changes nothing.

    The constants are powers of two, which multiply without rounding. The two
    answers must then be identical.
    """
    velocities = 2.0 * np.arange(-10, 11)
    # A density that is the same at every velocity fixes no acceleration.
    f[1, 10] = 2.0
    estimate = ALL_ESTIMATORS[name]
    np.testing.assert_array_equal(
        estimate(f * 2.0**power, velocities, 2.0), estimate(f, velocities, 2.0)
    )


@pytest.mark.parametrize("name", ALL_ESTIMATORS)
@fixed_inputs
@given(exponents=arrays(int, (3, 21), elements=st.integers(0, 10)))
def test_reflection_reverses_the_acceleration(name, exponents):
    """Swapping (z, v) for (-z, -v) reverses the estimate.

    Every density is a power of two and the grid steps are whole numbers. Each
    sum then fits in a float exactly, including the one with weight 1/f, so the
    order of the velocities does not matter and the answers must match exactly.
    """
    f, velocities = 2.0**exponents, np.arange(-10.0, 11.0)
    # As above, the density must vary with velocity.
    f[1, 10] = 2048.0
    estimate = ALL_ESTIMATORS[name]
    reflected = estimate(f[::-1, ::-1], velocities, 2.0)
    if name == "pointwise":
        reflected = reflected[::-1]
    np.testing.assert_array_equal(reflected, -estimate(f, velocities, 2.0))


@fixed_inputs
@given(
    z=st.floats(-2000, 2000, allow_subnormal=False),
    v=st.floats(-100, 100, allow_subnormal=False),
    dt=st.floats(0.01, 0.5),
    n_steps=st.integers(1, 200),
)
def test_leapfrog_retraces_its_path(z, v, dt, n_steps):
    """Running forwards and then backwards returns to the start.

    Errors are measured as the length of (ω δz, δv), where ω² is the largest
    gradient of the acceleration. One step can stretch that length by at most
    exp(ω dt), because each half kick stretches it by at most exp(ω dt / 4) and
    the drift by exp(ω dt / 2). The same holds for a step backwards.

    Number the half kicks and drifts of the run forwards in order. Without
    rounding, each is exactly undone by its partner in the run backwards. Let e_j
    be the rounding error added by part j on the way out, g_j that added by its
    partner, and L_j the most that either stretches an error. Compare the two
    computed paths. If they are d_j apart after part j, then undoing it gives

        d_(j-1) ≤ L_j (d_j + e_j) + g_j

    The run backwards starts where the run forwards ends, so the first d is zero.
    An error made in part j is therefore stretched by at most L_j ... L_1. The
    later parts of the run forwards do not count, because their partners undo
    them. Parts 1 to j lie within n steps, so none of the errors from the 2n steps
    is stretched by more than exp(ω n dt).
    """
    potential = DiscHaloPotential()
    there = leapfrog(z, v, potential, dt, n_steps)
    back_z, back_v = leapfrog(*there, potential, -dt, n_steps)

    omega = np.sqrt(
        2 * np.pi * G * potential.surface_density / potential.scale_height
        + 4 * np.pi * G * potential.halo_density
    )
    duration = n_steps * dt
    # Energy limits the speed, because the potential is below ω²z²/2. The factor
    # of two allows for the energy error of the scheme.
    v_max = 2 * np.hypot(omega * z, v)
    z_max = abs(z) + v_max * duration
    a_max = omega**2 * z_max
    # Per step: two roundings of v, two accelerations good to about 12 roundings
    # for half a step each, and the drift. The smallest normal number covers
    # products too small to hold full precision.
    added = (EPS / 2) * (
        2 * v_max + 12 * a_max * dt + omega * (z_max + v_max * dt)
    ) + np.finfo(float).tiny
    limit = 2 * n_steps * added * np.exp(omega * duration)
    assert np.hypot(omega * (back_z - z), back_v - v) <= limit


@pytest.mark.parametrize("subtract_mean", [True, False])
@fixed_inputs
@given(data=st.data())
def test_order_of_the_stars_does_not_matter(subtract_mean, data):
    """Shuffling the stars, with their noise variances, changes nothing.

    Heights, velocities and variances are whole numbers and the half-width is a
    power of two. Without the mean subtracted, the sums in the estimate are then
    exact and it must be identical.
    """
    height, half_width = 400.0, 64.0
    # Some stars fall outside the window.
    star = st.tuples(st.integers(300, 500), st.integers(-100, 100), st.integers(0, 100))
    # Two stars well apart in height keep the fit of the mean well defined.
    stars = [(368, 5, 1), (432, -7, 2), (400, 3, 0)]
    stars += data.draw(st.lists(star, max_size=50))
    shuffled = data.draw(st.permutations(stars))

    def estimate(rows):
        z, v, variance = np.array(rows, dtype=float).T
        return jeans_from_stars(
            z,
            v,
            height,
            half_width,
            subtract_mean=subtract_mean,
            noise_variance=variance,
        )

    (first, first_error), (again, again_error) = estimate(stars), estimate(shuffled)

    z, v, variance = np.array(stars, dtype=float).T
    x = (z - height) / half_width
    inside = np.abs(x) < 1
    n, x = np.count_nonzero(inside), x[inside]
    # No choice of signs or mean can make the estimate larger.
    largest = (2 / half_width) * (v**2 + variance)[inside].sum() / (1 - x**2).sum()
    if subtract_mean:
        # A least-squares fit is good to a modest multiple of n times EPS times
        # the condition number. Ten is taken for each of the two fits, and the
        # change doubles when the residuals are squared.
        condition = np.linalg.cond(np.column_stack([np.ones(n), x]))
        limit = 40 * n * EPS * condition * largest
        assert abs(again - first) <= limit
        # The error is the length of (pull - estimate * kernel) / kernel.sum(). A
        # length is at most the sum of sizes, so the changes in the pulls and in
        # the estimate each move it by at most the limit.
        assert abs(again_error - first_error) <= 2 * limit
    else:
        assert again == first
        # The error sums n positive terms that need not be whole numbers.
        assert abs(again_error - first_error) <= n * EPS * first_error


@fixed_inputs
@given(
    z=arrays(float, 20, elements=st.floats(-3000, 3000)),
    v_kms=arrays(float, 20, elements=st.floats(-200, 200)),
    seed=st.integers(0, 2**32 - 1),
)
def test_gaia_units_round_trip(z, v_kms, seed):
    """Stars turned into Gaia measurements and back keep their height and velocity.

    This goes through km/s, pc/Myr, mas, mas/yr and degrees.
    """
    stars = Stars(z, v_kms * KMS_TO_PC_PER_MYR)
    seen = observe(stars, 0.0, MeasurementErrors(), np.random.default_rng(seed))
    _, height = galactic_position(seen["parallax"], seen["l"], seen["b"])
    # Tens of roundings on distances of up to a few thousand pc.
    np.testing.assert_allclose(height, z, rtol=0, atol=1e-9)

    columns = ("ra", "dec", "parallax", "pmra", "pmdec", "radial_velocity")
    velocity = vertical_velocity(*(seen[name] for name in columns))
    # Tens of roundings on speeds of up to a few hundred km/s.
    np.testing.assert_allclose(velocity, v_kms, rtol=0, atol=1e-10)


@pytest.mark.parametrize("name", ALL_ESTIMATORS)
@fixed_inputs
@given(
    f=arrays(float, (3, 21), elements=st.floats(1e-6, 1.0)),
    length_power=st.integers(-10, 10),
    velocity_power=st.integers(-10, 10),
)
def test_dimensional_scaling_of_estimators(name, f, length_power, velocity_power):
    """Scaling lengths by 2^p and velocities by 2^q scales acceleration by 2^(2q - p).

    Powers of two change only the binary exponent, so no rounding differs and
    the two answers must match identically.
    """
    base_v = 2.0 * np.arange(-10, 11)
    f[1, 10] = 2.0
    estimate = ALL_ESTIMATORS[name]
    scaled = estimate(f, base_v * 2.0**velocity_power, 2.0 * 2.0**length_power)
    expected = estimate(f, base_v, 2.0) * 2.0 ** (2 * velocity_power - length_power)
    np.testing.assert_array_equal(scaled, expected)


@pytest.mark.parametrize("subtract_mean", [False, True])
@fixed_inputs
@given(
    data=st.data(),
    length_power=st.integers(-8, 8),
    velocity_power=st.integers(-8, 8),
)
def test_dimensional_scaling_of_star_estimators(
    subtract_mean, data, length_power, velocity_power
):
    """Rescaling star heights and velocities rescales ``jeans_from_stars``.

    With no mean subtracted, every input and factor is scaled by a power of two,
    so the result and its standard error scale with no rounding difference. With
    the mean subtracted, the least-squares fit adds at most a modest multiple of
    n * EPS * condition * largest, as in ``test_order_of_the_stars_does_not_matter``.
    """
    height, half_width = 400.0, 64.0
    star = st.tuples(st.integers(340, 460), st.integers(-100, 100), st.integers(0, 100))
    stars = [(368, 5, 1), (432, -7, 2), (400, 3, 0)]
    stars += data.draw(st.lists(star, max_size=40))
    z, v, variance = np.array(stars, dtype=float).T

    s_z = 2.0**length_power
    s_v = 2.0**velocity_power
    scale = 2.0 ** (2 * velocity_power - length_power)

    first, first_error = jeans_from_stars(
        z, v, height, half_width, subtract_mean=subtract_mean, noise_variance=variance
    )
    scaled, scaled_error = jeans_from_stars(
        z * s_z,
        v * s_v,
        height * s_z,
        half_width * s_z,
        subtract_mean=subtract_mean,
        noise_variance=variance * s_v**2,
    )

    if not subtract_mean:
        assert scaled == first * scale
        assert scaled_error == first_error * scale
    else:
        x = (z - height) / half_width
        inside = np.abs(x) < 1
        n, x = np.count_nonzero(inside), x[inside]
        largest = (2 / half_width) * (v**2 + variance)[inside].sum() / (1 - x**2).sum()
        condition = np.linalg.cond(np.column_stack([np.ones(n), x]))
        limit = 40 * n * EPS * condition * largest * scale
        assert abs(scaled - first * scale) <= limit
        assert abs(scaled_error - first_error * scale) <= 2 * limit


@fixed_inputs
@given(
    exponents=arrays(int, (3, 21), elements=st.integers(0, 10)),
    shift=st.floats(-50.0, 50.0, allow_subnormal=False),
)
def test_velocity_shift_leaves_jeans_central_unchanged(exponents, shift):
    """Adding a constant velocity leaves ``jeans_central`` unchanged.

    In Σ f (v + c)² - (Σ f (v + c))² / Σ f, each shifted velocity rounds by at
    most (EPS/2)|w| and the squared sum is bounded by N (v_max + |c|)², where N
    is the largest row total. Each pressure value has m + 3 rounding steps of
    this scale (m velocities), and the difference of two pressures divided by
    2 dz ν doubles the bound.
    """
    f = 2.0**exponents
    velocities = np.arange(-10.0, 11.0)
    dz = 2.0
    m = velocities.size
    v_bound = np.abs(velocities).max() + abs(shift)
    n_max = f.sum(axis=-1).max()
    limit = 4 * (m + 3) * EPS * (n_max / f[1].sum()) * v_bound**2 / dz

    base = jeans_central(f, velocities, dz)
    shifted = jeans_central(f, velocities + shift, dz)
    assert abs(shifted - base) <= limit


@fixed_inputs
@given(
    data=st.data(),
    shift=st.floats(-50.0, 50.0, allow_subnormal=False),
)
def test_velocity_shift_leaves_jeans_from_stars_unchanged(data, shift):
    """Adding a constant velocity leaves ``jeans_from_stars`` unchanged.

    With ``subtract_mean=True``, the fitted straight line absorbs the shift.
    Squaring the perturbed residuals gives the same condition-number bound as in
    ``test_order_of_the_stars_does_not_matter``, evaluated at the shifted speed
    scale |v| + |shift|.
    """
    height, half_width = 400.0, 64.0
    star = st.tuples(st.integers(340, 460), st.integers(-100, 100))
    stars = [(368, 5), (432, -7), (400, 3)]
    stars += data.draw(st.lists(star, max_size=40))
    z, v = np.array(stars, dtype=float).T

    base, base_error = jeans_from_stars(z, v, height, half_width, subtract_mean=True)
    shifted, shifted_error = jeans_from_stars(
        z, v + shift, height, half_width, subtract_mean=True
    )
    x = (z - height) / half_width
    inside = np.abs(x) < 1
    n, x = np.count_nonzero(inside), x[inside]
    largest = (
        (2 / half_width)
        * ((np.abs(v) + abs(shift)) ** 2)[inside].sum()
        / (1 - x**2).sum()
    )
    condition = np.linalg.cond(np.column_stack([np.ones(n), x]))
    limit = 40 * n * EPS * condition * largest
    assert abs(shifted - base) <= limit
    assert abs(shifted_error - base_error) <= 2 * limit


@fixed_inputs
@given(
    z=st.floats(-2000.0, 2000.0, allow_subnormal=False),
    v=st.floats(-100.0, 100.0, allow_subnormal=False),
    rho=st.floats(0.002, 0.05),
    dt=st.floats(0.01, 0.5),
    n_steps=st.integers(1, 200),
)
def test_leapfrog_preserves_phase_space_area(z, v, rho, dt, n_steps):
    """Leapfrog is symplectic, so its Jacobian has determinant 1.

    In a uniform halo the map is strictly linear in (z, v), so unit shifts in z
    and v give the exact Jacobian with no truncation error. In scaled coordinates
    (ω z, v), every entry has size at most S = exp(ω n dt). Using the same
    per-step rounding bound e as ``test_leapfrog_retraces_its_path``, differences
    of two runs have scaled errors at most 2e/ω (for the z+1 shift) and 2e (for
    the v+1 shift).
    """
    potential = DiscHaloPotential(surface_density=0.0, halo_density=rho)
    omega = np.sqrt(4 * np.pi * G * rho)
    z0, v0 = leapfrog(z, v, potential, dt, n_steps)
    zz, vz = leapfrog(z + 1.0, v, potential, dt, n_steps)
    zv, vv = leapfrog(z, v + 1.0, potential, dt, n_steps)

    # Jacobian in (z, v): determinant equals that in scaled coordinates (ω z, v).
    det = (zz - z0) * (vv - v0) - (zv - z0) * (vz - v0)

    duration = n_steps * dt
    growth = np.exp(omega * duration)
    v_max = 2 * np.hypot(omega * (abs(z) + 1.0), abs(v) + 1.0)
    z_max = abs(z) + 1.0 + v_max * duration
    a_max = omega**2 * z_max
    added = (EPS / 2) * (
        2 * v_max + 12 * a_max * dt + omega * (z_max + v_max * dt)
    ) + np.finfo(float).tiny
    e = n_steps * added * growth
    err_z, err_v = 2 * e / omega, 2 * e
    limit = 2 * growth * (err_z + err_v) + 2 * err_z * err_v + 2 * EPS * growth**2
    assert abs(det - 1.0) <= limit


@fixed_inputs
@given(
    z=st.floats(-1500.0, 1500.0, allow_subnormal=False),
    v=st.floats(-80.0, 80.0, allow_subnormal=False),
    dt=st.floats(0.02, 0.5),
    n_steps=st.integers(1, 150),
    amp=st.floats(-0.5, 0.5, allow_subnormal=False),
    freq=st.floats(0.005, 0.08),
    phase=st.floats(0.0, 2 * np.pi),
)
def test_trace_back_changing_retraces_forward_path(z, v, dt, n_steps, amp, freq, phase):
    """``trace_back_changing`` undoes a forward leapfrog run with forcing.

    Both directions call the same forcing function at each integer step, so
    only rounding in height and velocity differs. The bound follows the same
    growth argument as ``test_leapfrog_retraces_its_path``, with |amp| added to
    the velocity and acceleration bounds.
    """
    potential = DiscHaloPotential()

    def accel(height, step):
        return potential.acceleration(height) + amp * np.sin(freq * step * dt + phase)

    zf = np.array(z, dtype=float)
    vf = np.array(v, dtype=float)
    pull = accel(zf, 0)
    for step in range(n_steps):
        vf += pull * dt / 2
        zf += vf * dt
        pull = accel(zf, step + 1)
        vf += pull * dt / 2

    back_z, back_v = trace_back_changing(zf, vf, accel, dt, n_steps)

    omega = np.sqrt(
        2 * np.pi * G * potential.surface_density / potential.scale_height
        + 4 * np.pi * G * potential.halo_density
    )
    duration = n_steps * dt
    v_max = 2 * (np.hypot(omega * z, v) + abs(amp) * duration)
    z_max = abs(z) + v_max * duration
    a_max = omega**2 * z_max + abs(amp)
    added = (EPS / 2) * (
        2 * v_max + 12 * a_max * dt + omega * (z_max + v_max * dt)
    ) + np.finfo(float).tiny
    limit = 2 * n_steps * added * np.exp(omega * duration)
    assert np.hypot(omega * (back_z - z), back_v - v) <= limit


@fixed_inputs
@given(mass=arrays(float, 21, elements=st.floats(0.0, 100.0)))
def test_disc_acceleration_obeys_newtons_third_law_and_gauss(mass):
    """Self-gravity exerts zero net force and jumps by 4πGΣ across the disc.

    Each cumulative mass sums at most n terms, so each acceleration is off by at
    most 2 n EPS (2πG M). Multiplying by mass and summing over n layers gives
    4 n EPS (2πG M²) for Newton's third law, and subtracting the two ends gives
    4 n EPS (2πG M) for Gauss's law. The smallest normal number covers products
    too small to hold full precision.
    """
    a = disc_acceleration(mass)
    total = mass.sum()
    n = mass.size
    unit = 2 * np.pi * G
    tiny = np.finfo(float).tiny
    assert abs(np.sum(mass * a)) <= 4 * n * EPS * unit * total**2 + tiny
    expected_jump = unit * (2 * total - mass[0] - mass[-1])
    assert abs((a[0] - a[-1]) - expected_jump) <= 4 * n * EPS * unit * total + tiny


@fixed_inputs
@given(exponents=arrays(int, 21, elements=st.integers(0, 10)))
def test_disc_acceleration_reflection_is_exact(exponents):
    """Reversing the mass array negates and reverses the disc acceleration.

    Integer power-of-two masses sum exactly in IEEE 754 floats, so reversing the
    sums produces identical values with opposite sign.
    """
    mass = 2.0**exponents
    np.testing.assert_array_equal(
        disc_acceleration(mass[::-1]), -disc_acceleration(mass)[::-1]
    )


@fixed_inputs
@given(
    ra=arrays(float, 10, elements=st.floats(0.0, 360.0)),
    dec=arrays(float, 10, elements=st.floats(-90.0, 90.0)),
    parallax=arrays(float, 10, elements=st.floats(0.2, 5.0)),
    pmra=arrays(float, 10, elements=st.floats(-50.0, 50.0)),
    pmdec=arrays(float, 10, elements=st.floats(-50.0, 50.0)),
    radial_velocity=arrays(float, 10, elements=st.floats(-200.0, 200.0)),
)
def test_vertical_velocity_matches_galactocentric_motion(
    ra, dec, parallax, pmra, pmdec, radial_velocity
):
    """The two independent vertical-velocity calculations agree.

    ``vertical_velocity`` projects directly onto the normal to the plane, while
    ``galactocentric_motion`` builds the full 3D velocity and rotates it by
    ``PLANE_AXES``. Both share the same normal, so they differ only
    by rounding, bounded by 20 * EPS times the total speed scale.
    """
    direct = vertical_velocity(ra, dec, parallax, pmra, pmdec, radial_velocity)
    via_3d = galactocentric_motion(ra, dec, parallax, pmra, pmdec, radial_velocity)[
        "v_z"
    ]
    speed = (
        np.abs(radial_velocity)
        + MAS_PER_YEAR_TO_KMS / parallax * np.hypot(pmra, pmdec)
        + SUN_VERTICAL_VELOCITY_KMS
    )
    assert np.all(np.abs(direct - via_3d) <= 20 * EPS * speed)


@pytest.mark.parametrize("free_sides", [False, True])
@fixed_inputs
@given(
    counts=arrays(int, 20, elements=st.integers(5, 500)),
    offset=st.floats(-200.0, 200.0).filter(
        lambda x: min(abs(np.arange(-475.0, 476.0, 50.0) - x)) > 1.0
    ),
    shift=st.floats(-500.0, 500.0),
)
def test_count_fit_is_invariant_under_height_shift(free_sides, counts, offset, shift):
    """Shifting bins and assumed mid-plane together leaves the count fit unchanged.

    Offsets are kept at least 1 pc from every bin midpoint so the side test
    ``middle > offset`` cannot flip under rounding. The solver stops at a
    relative step below 1e-12, so fitted coefficients, expectations and deviance
    agree to 1e-7 relative / absolute (1e-6 for deviance).
    """
    edges = np.arange(-500.0, 501.0, 50.0)
    low, high = edges[:-1], edges[1:]
    base = fit_symmetric(low, high, counts, offset=offset, free_sides=free_sides)
    shifted = fit_symmetric(
        low + shift,
        high + shift,
        counts,
        offset=offset + shift,
        free_sides=free_sides,
    )
    np.testing.assert_allclose(
        shifted.coefficients, base.coefficients, rtol=1e-7, atol=1e-7
    )
    np.testing.assert_allclose(
        shifted.expected, base.expected, rtol=1e-7, atol=1e-7 * counts.max()
    )
    assert abs(shifted.deviance - base.deviance) <= 1e-6 * max(1.0, base.deviance)


@fixed_inputs
@given(
    data=st.data(),
    power=st.integers(-50, 50),
)
def test_jeans_strength_weight_scaling_and_reflection(data, power):
    """Scaling weights by 2^p keeps ``jeans_strength`` fixed and scales error.

    Each weight is the number of stars that an entry stands for, so multiplying
    all weights by 2^p leaves the fitted strength bit-identical and divides its
    sampling error by sqrt(2^p). Because ``_residuals`` uses direct weighted
    sums and ``DiscHaloPotential.acceleration`` is odd, reflecting (z, v) ->
    (-z, -v) matches the opposite side bit-for-bit. For both sides together,
    reflection only swaps the order in which the two halves are concatenated,
    so the difference is bounded by summation rounding across all stars.
    """
    potential = DiscHaloPotential()
    height, half_width = 400.0, 200.0
    south_star = st.tuples(
        st.integers(-550, -250), st.integers(-80, 80), st.integers(0, 8)
    )
    north_star = st.tuples(
        st.integers(250, 550), st.integers(-80, 80), st.integers(0, 8)
    )
    rows = [(-500, 4, 1), (-400, -3, 2), (-300, 2, 0)]
    rows += [(300, -2, 0), (400, 3, 2), (500, -4, 1)]
    rows += data.draw(st.lists(south_star, max_size=15))
    rows += data.draw(st.lists(north_star, max_size=15))
    z, v, exponents = np.array(rows, dtype=float).T
    weights = 2.0**exponents

    base = jeans_strength(z, v, potential, height, half_width, weights=weights)
    scaled = jeans_strength(
        z, v, potential, height, half_width, weights=weights * 2.0**power
    )
    assert scaled[0] == base[0]
    expected_error = base[1] * 2.0 ** (-power / 2)
    if power % 2 == 0:
        assert scaled[1] == expected_error
    else:
        # sqrt(2) rounds by at most half an EPS, so allow a few rounding steps.
        assert abs(scaled[1] - expected_error) <= 4 * EPS * expected_error

    north = jeans_strength(
        z, v, potential, height, half_width, sides=(1,), weights=weights
    )
    reflected_south = jeans_strength(
        -z, -v, potential, height, half_width, sides=(-1,), weights=weights
    )
    assert reflected_south == north

    both = jeans_strength(
        z, v, potential, height, half_width, sides=(-1, 1), weights=weights
    )
    reflected_both = jeans_strength(
        -z, -v, potential, height, half_width, sides=(-1, 1), weights=weights
    )
    limit = 4 * len(z) * EPS * max(1.0, abs(both[0]), abs(both[1]))
    assert abs(reflected_both[0] - both[0]) <= limit
    assert abs(reflected_both[1] - both[1]) <= 2 * limit


@fixed_inputs
@given(
    intercept=st.floats(-1.0, 1.0),
    slope=st.floats(-2.0, 2.0),
    m_low=st.floats(-2.0, 1.0),
    span=st.floats(0.0, 2.0),
    gap=st.floats(0.0, 0.5),
    metallicity=arrays(float, 30, elements=st.floats(-3.0, 3.0)),
    alpha=arrays(float, 30, elements=st.floats(-3.0, 3.0)),
)
def test_dividing_line_masks_are_disjoint(
    intercept, slope, m_low, span, gap, metallicity, alpha
):
    """High-α and low-α masks never overlap and exclude the gap."""
    line = DividingLine(intercept, slope, (m_low, m_low + span))
    high, low = line.split(metallicity, alpha, gap=gap)
    assert not np.any(high & low)
    outside_gap = np.abs(alpha - line.alpha(metallicity)) > gap / 2
    np.testing.assert_array_equal(high | low, outside_gap)


@fixed_inputs
@given(
    f=arrays(float, (3, 21), elements=st.floats(1e-6, 1.0)),
    other=arrays(float, (3, 21), elements=st.floats(1e-6, 1.0)),
    power=st.integers(-100, 100),
)
def test_scale_of_the_density_does_not_matter_for_losses(f, other, power):
    """Multiplying densities by a power of two leaves loss fits unchanged.

    Powers of two change only the binary exponent, so no rounding differs and
    the two answers must match identically.
    """
    velocities = 2.0 * np.arange(-10, 11)
    scale = 2.0**power
    # Keep densities non-constant and the two populations non-proportional.
    f[1, 10] = 2.0
    other[1, 9] = 2.0
    np.testing.assert_array_equal(
        least_absolute([f * scale], velocities, 2.0),
        least_absolute([f], velocities, 2.0),
    )
    np.testing.assert_array_equal(
        least_squares_free_density(f * scale, velocities, 2.0),
        least_squares_free_density(f, velocities, 2.0),
    )
    np.testing.assert_array_equal(
        abundance_least_squares(f * scale, other * scale, velocities, 2.0),
        abundance_least_squares(f, other, velocities, 2.0),
    )


@fixed_inputs
@given(
    f=arrays(float, (3, 21), elements=st.floats(1e-6, 1.0)),
    other=arrays(float, (3, 21), elements=st.floats(1e-6, 1.0)),
    length_power=st.integers(-10, 10),
    velocity_power=st.integers(-10, 10),
)
def test_dimensional_scaling_of_losses(f, other, length_power, velocity_power):
    """Scaling lengths by 2^p and velocities by 2^q scales loss fits by 2^(2q - p).

    Powers of two change only the binary exponent, so no rounding differs and
    the two answers must match identically.
    """
    base_v = 2.0 * np.arange(-10, 11)
    v_scaled = base_v * 2.0**velocity_power
    dz_scaled = 2.0 * 2.0**length_power
    expected_scale = 2.0 ** (2 * velocity_power - length_power)
    # Keep densities non-constant and the two populations non-proportional.
    f[1, 10] = 2.0
    other[1, 9] = 2.0
    np.testing.assert_array_equal(
        least_absolute([f], v_scaled, dz_scaled),
        least_absolute([f], base_v, 2.0) * expected_scale,
    )
    np.testing.assert_array_equal(
        least_squares_free_density(f, v_scaled, dz_scaled),
        least_squares_free_density(f, base_v, 2.0) * expected_scale,
    )
    np.testing.assert_array_equal(
        abundance_least_squares(f, other, v_scaled, dz_scaled),
        abundance_least_squares(f, other, base_v, 2.0) * expected_scale,
    )


@fixed_inputs
@given(exponents=arrays(int, (3, 21), elements=st.integers(0, 10)))
def test_reflection_reverses_least_absolute(exponents):
    """Swapping (z, v) for (-z, -v) reverses ``least_absolute`` exactly.

    Every density is a power of two and the grid steps are whole numbers, so
    gradients and weights fit in floats without rounding error. Exact 50/50
    weight ties are averaged symmetrically, so reflection negates the result.
    """
    f, velocities = 2.0**exponents, np.arange(-10.0, 11.0)
    f[1, 10] = 2048.0
    reflected = least_absolute([f[::-1, ::-1]], velocities, 2.0)
    np.testing.assert_array_equal(reflected, -least_absolute([f], velocities, 2.0))


@fixed_inputs
@given(
    poor=arrays(float, (3, 21), elements=st.floats(1e-6, 1.0)),
    rich=arrays(float, (3, 21), elements=st.floats(1e-6, 1.0)),
    sel_exp=arrays(int, 3, elements=st.integers(-20, 20)),
)
def test_abundance_ignores_power_of_two_height_selection(poor, rich, sel_exp):
    """Shared height-dependent selection cancels exactly in mean abundance.

    Multiplying both populations at each height by the same power of two leaves
    their ratio and the binary significands unchanged, so no rounding differs
    and the two answers must match identically.
    """
    velocities = 2.0 * np.arange(-10, 11)
    poor[1, 10] = 2.0
    rich[1, 9] = 2.0
    selection = (2.0**sel_exp)[:, None]
    np.testing.assert_array_equal(
        abundance_least_squares(poor * selection, rich * selection, velocities, 2.0),
        abundance_least_squares(poor, rich, velocities, 2.0),
    )


@fixed_inputs
@given(
    coeffs=arrays(
        float,
        8,
        elements=st.floats(-5.0, 5.0, allow_nan=False, allow_infinity=False),
    )
)
def test_shapley_efficiency_dummy_and_symmetry(coeffs):
    """Exact Shapley values close to v(C) - v(∅) and give zero to a dummy cause.

    For 3 active causes plus 1 dummy, at most 8 terms bounded by 5 are added
    with rational weights in [0, 1]. Each subset value has magnitude at most
    40, so floating-point cancellation across the 16 evaluations is at most
    64 * 40 * EPS ≈ 5.7e-13. We use 1e-11 (still tight by a factor of ~20).
    """

    def game(active: frozenset[str]) -> float:
        mask = (
            (1 if "a" in active else 0)
            | (2 if "b" in active else 0)
            | (4 if "c" in active else 0)
        )
        return float(coeffs[mask])

    res = shapley_budget(("a", "b", "c", "dummy"), game)
    assert res.closure_error <= 1e-11
    assert abs(res.shapley[3]) <= 1e-11
    np.testing.assert_allclose(res.interactions, res.interactions.T, atol=1e-11)


@fixed_inputs
@given(
    acc=arrays(
        float,
        4,
        elements=st.one_of(
            st.just(0.0),
            st.floats(-2.0, -1e-10, allow_nan=False, allow_infinity=False),
            st.floats(1e-10, 2.0, allow_nan=False, allow_infinity=False),
        ),
    ),
    scale=st.integers(-10, 10),
)
def test_density_conversions_linearity_and_reflection(acc, scale):
    """Surface and slab density conversions scale linearly and flip sign.

    Non-zero inputs have magnitude at least 1e-10, so scaling by 2**(-10) stays
    well above DBL_MIN (~2.225e-308). Multiplying by a power of two therefore
    preserves significands identically, and sign reversal and power-of-two
    scaling incur zero rounding error.
    """
    heights = np.array([200.0, 400.0, 800.0, 1200.0])
    factor = 2.0**scale
    np.testing.assert_array_equal(
        effective_surface_density(-acc), -effective_surface_density(acc)
    )
    np.testing.assert_array_equal(
        effective_surface_density(acc * factor),
        effective_surface_density(acc) * factor,
    )
    np.testing.assert_array_equal(
        mean_slab_density(-acc, heights), -mean_slab_density(acc, heights)
    )


@fixed_inputs
@given(
    mu0=arrays(
        float,
        2,
        elements=st.floats(-1.0, 1.0, allow_nan=False, allow_infinity=False),
    ),
    diag=arrays(
        float,
        2,
        elements=st.floats(0.1, 2.0, allow_nan=False, allow_infinity=False),
    ),
)
def test_template_fit_reduces_to_prior_for_zero_templates(mu0, diag):
    """With zero templates, the posterior equals the prior exactly.

    With diagonal prior covariance, inverting twice introduces at most a few
    ULPs; with entries in [0.1, 2.0] and condition number <= 20, the rounding
    error is at most 100 * EPS ≈ 2.2e-14 (we allow 1e-12).
    """
    prior_cov = np.diag(diag)
    res = fit_template_cause_budget(
        ("a", "b"),
        np.array([0.3, -0.4]),
        np.eye(2),
        np.zeros((2, 2)),
        mu0,
        prior_cov,
    )
    np.testing.assert_allclose(res.posterior_mean, mu0, atol=1e-12)
    np.testing.assert_allclose(res.posterior_cov, prior_cov, atol=1e-12)
    np.testing.assert_allclose(res.posterior_cov, res.posterior_cov.T, atol=1e-12)
    assert np.all(np.linalg.eigvalsh(res.posterior_cov) > 0.0)
