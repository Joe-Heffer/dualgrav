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

from dualgrav.dynamics import leapfrog
from dualgrav.estimators import ESTIMATORS, jeans_from_stars, pointwise
from dualgrav.kinematics import vertical_velocity
from dualgrav.mock import MeasurementErrors, Stars, observe
from dualgrav.potentials import DiscHaloPotential
from dualgrav.sample import galactic_position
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
    _, height = galactic_position(seen["parallax"], seen["b"])
    # Tens of roundings on distances of up to a few thousand pc.
    np.testing.assert_allclose(height, z, rtol=0, atol=1e-9)

    columns = ("ra", "dec", "parallax", "pmra", "pmdec", "radial_velocity")
    velocity = vertical_velocity(*(seen[name] for name in columns))
    # The two Galactic axes are published to 5 decimals of a degree, so their
    # four angles leave them up to this far from a right angle, in radians. That
    # share of the speed towards the Galactic centre, below 242 km/s, leaks in.
    # Rounding is far smaller.
    leak = 4 * np.radians(0.5e-5)
    np.testing.assert_allclose(velocity, v_kms, rtol=0, atol=242 * leak)
