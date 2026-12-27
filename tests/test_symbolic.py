"""Computer algebra checks of the theory.

Each test derives a formula from docs/project/theory.md, or from the study design,
for the continuous equations. Each also gives the same check a false version of the
claim, which must fail. docs/methods/claims.md lists the claims and what is assumed.

These tests say nothing about the finite differences in the package, except where
one is named.
"""

import numpy as np
import pytest
import sympy as sp

from dualgrav.potentials import DiscHaloPotential
from dualgrav.units import KMS_TO_PC_PER_MYR, G

z, v, t, w = sp.symbols("z v t w", real=True)
s = sp.symbols("sigma", positive=True)


def is_zero(expression):
    return sp.simplify(expression) == 0


def gaussian_mean(expression, variable, width):
    """Average over a centred Gaussian."""
    weight = sp.exp(-(variable**2) / (2 * width**2)) / (width * sp.sqrt(2 * sp.pi))
    return sp.integrate(sp.expand(expression) * weight, (variable, -sp.oo, sp.oo))


# Fields shared by the Jeans tests: density, mean velocity, variance, acceleration.
nu, u, variance, a = (sp.Function(name)(z, t) for name in ("nu", "u", "S", "a"))


def flow_derivatives():
    """Return ∂ν/∂t and ∂u/∂t from the continuity and momentum equations."""
    nu_t = -sp.diff(nu * u, z)
    u_t = (a * nu - sp.diff(nu * (variance + u**2), z) - u * nu_t) / nu
    return nu_t, u_t


def test_boltzmann_equation_gives_the_moment_equations():
    """Multiplying by v^k leaves a term that integrates to zero over velocity.

    That term is ∂(a v^k f)/∂v, which needs v^k f to vanish at high velocity. What
    remains is continuity for k = 0 and momentum for k = 1.
    """
    f, field = sp.Function("f")(z, v, t), sp.Function("a")(z, t)

    def remainder(k, source):
        boltzmann = sp.diff(f, t) + v * sp.diff(f, z) + field * sp.diff(f, v)
        moments = sp.diff(v**k * f, t) + sp.diff(v ** (k + 1) * f, z) - source
        return v**k * boltzmann - moments - sp.diff(field * v**k * f, v)

    assert is_zero(remainder(0, 0))
    assert is_zero(remainder(1, field * f))
    assert not is_zero(remainder(1, -field * f))


def test_jeans_central_error():
    nu_t, u_t = flow_derivatives()
    error = sp.diff(nu * variance, z) / nu - a
    assert is_zero(error - (-u_t - u * sp.diff(u, z)))
    assert not is_zero(error - (-u_t - u * nu_t / nu))  # the raw form's error


def test_tilt_term_for_exponential_profiles():
    """The radial part of the vertical Jeans equation, for a steady and even disc."""
    radius, h_density, h_cross = sp.symbols("R h_nu h_C", positive=True)
    density, cross = sp.exp(-radius / h_density), sp.exp(-radius / h_cross)
    term = sp.diff(radius * density * cross, radius) / (radius * density)
    assert is_zero(term - cross * (1 / radius - 1 / h_density - 1 / h_cross))
    assert not is_zero(term - cross * (-1 / h_density - 1 / h_cross))  # flat geometry


def test_jeans_raw_error():
    nu_t, u_t = flow_derivatives()
    error = sp.diff(nu * (variance + u**2), z) / nu - a
    assert is_zero(error - (-u_t - u * nu_t / nu))
    assert not is_zero(error - (-u_t - u * sp.diff(u, z)))  # the central form's error


def test_least_squares_error_for_a_gaussian():
    """The error is -∂u/∂t, even if the density and dispersion are changing.

    Substituting the Boltzmann equation into the fit leaves an error of
    Σ (∂f/∂t)(∂f/∂v)/f ÷ Σ (∂f/∂v)²/f.
    """
    n0, n_t, s_t, u_t, q = sp.symbols("n0 n_t s_t u_t q", real=True)
    # ln f near one time, with u = u_t t there. Then q = v - u is v at t = 0.
    width = s + s_t * t
    log_f = sp.log((n0 + n_t * t) / width) - (v - u_t * t) ** 2 / (2 * width**2)
    rate, slope = (sp.diff(log_f, x).subs(t, 0).subs(v, q) for x in (t, v))
    error = gaussian_mean(rate * slope, q, s) / gaussian_mean(slope**2, q, s)
    assert is_zero(error + u_t)
    assert not is_zero(error - u_t)


def test_least_squares_error_needs_more_than_a_moving_mean():
    """For a skewed distribution, the error is not -∂u/∂t in general.

    The shape is f ∝ exp(-q²/2) (1 + k H), where H = q³ - 3q leaves the mean and
    dispersion alone. The skewness k grows at the rate k_t. The error is worked out
    to second order in k with the mean held still, so -∂u/∂t is zero.
    """
    q, k, k_t = sp.symbols("q k k_t", real=True)
    skew = q**3 - 3 * q
    shape = 1 + k * skew
    slope = sp.diff(shape, q) - q * shape
    inverse = 1 - k * skew + k**2 * skew**2
    top = gaussian_mean(k_t * skew * slope * inverse, q, 1)
    bottom = gaussian_mean(slope**2 * inverse, q, 1)
    error = sp.series(top / bottom, k, 0, 3).removeO()
    assert is_zero(error.coeff(k, 0))
    assert not is_zero(error)


# Rigid motion. The equilibrium f_eq(x, w) is even in w, and x = z - Z, w = v - dZ/dt.
x, omega, Z, Z_t, Z_tt = sp.symbols("x omega Z Z_t Z_tt", real=True)
f_eq = sp.Function("F")(x, w**2)


def rigid_rate(z_tt):
    """Return ∂f/∂t at fixed z and v, by the chain rule."""
    return -Z_t * sp.diff(f_eq, x) - z_tt * sp.diff(f_eq, w)


def test_rigid_motion_solves_the_equations():
    """A displaced disc keeps its shape if it oscillates at the halo frequency.

    The disc's own gravity moves with it. A uniform halo adds -ω² z.
    """
    disc = sp.Function("a_disc")(x)

    def boltzmann(z_tt):
        total = disc - omega**2 * (x + Z)
        moving = (
            rigid_rate(z_tt) + (w + Z_t) * sp.diff(f_eq, x) + total * sp.diff(f_eq, w)
        )
        still = w * sp.diff(f_eq, x) + (disc - omega**2 * x) * sp.diff(f_eq, w)
        return moving - still  # f_eq is steady, so `still` is zero

    assert is_zero(boltzmann(-(omega**2) * Z))
    assert not is_zero(boltzmann(-2 * omega**2 * Z))


def test_rigid_motion_needs_a_uniform_halo():
    """A cubic term in the halo's pull leaves a remainder that varies with height."""
    cubic = sp.symbols("cubic", positive=True)

    def halo(height):
        return -(omega**2) * height - cubic * height**3

    leftover = halo(x + Z) - halo(x)
    assert not is_zero(sp.diff(leftover, x))
    assert is_zero(sp.diff(leftover.subs(cubic, 0), x))


def test_rigid_motion_gives_every_population_the_same_least_squares_error():
    """The error is -d²Z/dt² for any f_eq that is even in w.

    The remainder of the integrand is odd in w, so its integral is zero.
    """

    def remainder(error):
        slope = sp.diff(f_eq, w)
        return (rigid_rate(Z_tt) - error * slope) * slope / f_eq

    def even_part(expression):
        return expression + expression.subs(w, -w)

    assert is_zero(even_part(remainder(-Z_tt)))
    assert not is_zero(even_part(remainder(Z_tt)))


def test_rigid_motion_and_the_jeans_forms():
    """The central error is -d²Z/dt². The raw one also depends on ∂(ln ν)/∂z."""
    shift = sp.Function("Z")(t)
    density = sp.Function("n")(z - shift)
    speed = sp.diff(shift, t)
    acceleration = sp.diff(speed, t)
    central = -acceleration - speed * sp.diff(speed, z)
    raw = -acceleration - speed * sp.diff(sp.log(density), t)
    assert is_zero(central + acceleration)
    assert is_zero(raw - central - speed**2 * sp.diff(sp.log(density), z))
    assert not is_zero(raw - central)


def test_populations_that_share_contours_have_equal_pointwise_estimates():
    shared, other = (sp.Function(name)(z, v, t) for name in ("Q", "P"))
    cold, hot = sp.Function("F1"), sp.Function("F2")

    def estimate(f):
        return -v * sp.diff(f, z) / sp.diff(f, v)

    assert is_zero((estimate(cold(shared)) - estimate(hot(shared))).doit())
    assert not is_zero((estimate(cold(shared)) - estimate(hot(other))).doit())


def test_shared_contours_absorb_any_change_in_acceleration():
    """A change b in acceleration is matched by one ∂Q/∂t for both populations."""
    b = sp.Function("b")(z, t)
    shared, other = (sp.Function(name)(z, v, t) for name in ("Q", "P"))

    def needed_rate(name, contour):
        """Return the extra ∂Q/∂t that keeps the Boltzmann equation true."""
        label = sp.Symbol("c")
        steepness = sp.Function(name)(label).diff(label).subs(label, contour)
        extra_f_rate = -b * sp.diff(sp.Function(name)(contour), v)
        return (extra_f_rate / steepness).doit()

    assert is_zero(needed_rate("F1", shared) - needed_rate("F2", shared))
    assert not is_zero(needed_rate("F1", shared) - needed_rate("F2", other))


def test_shared_contours_give_a_shared_pointwise_error():
    """The estimate minus the true acceleration is (∂Q/∂t)/(∂Q/∂v), for any F."""
    contour = sp.Function("Q")(z, v, t)
    f = sp.Function("F")(contour)
    true = -(sp.diff(f, t) + v * sp.diff(f, z)) / sp.diff(f, v)
    error = (-v * sp.diff(f, z) / sp.diff(f, v) - true).doit()
    expected = sp.diff(contour, t) / sp.diff(contour, v)
    assert is_zero(error - expected)
    assert not is_zero(error + expected)


def test_joint_test_can_pass_when_no_acceleration_fits():
    """A Gaussian with a mean velocity cannot be steady if its density varies.

    With only zero rates allowed, b ∂f/∂v = 0 forces b = 0, so the test passes.
    The acceleration that a steady state needs varies with velocity, so none fits.
    """
    drift, b = sp.symbols("drift b", nonzero=True)
    f = sp.Function("n", positive=True)(z) * sp.exp(-((v - drift) ** 2) / 2)
    assert not is_zero(b * sp.diff(f, v))
    needed = -v * sp.diff(f, z) / sp.diff(f, v)
    assert not is_zero(sp.diff(needed, v))
    assert is_zero(sp.diff(needed.subs(drift, 0), v))  # without drift, one fits


def test_linked_populations_can_pass_when_each_alone_fails():
    """Rates (h ∂f1/∂v, -h ∂f2/∂v) allow any b for one population, but not both."""
    b, h = sp.symbols("b h", real=True)
    slope_1, slope_2 = sp.symbols("slope_1 slope_2", nonzero=True)
    first = (b - h) * slope_1
    second = (b + h) * slope_2
    assert sp.solve(first, h) == [b]
    assert sp.solve(second, h) == [-b]
    assert sp.solve([first, second], [b, h], dict=True) == [{b: 0, h: 0}]
    same_sign = (b - h) * slope_2
    assert sp.solve([first, same_sign], [b, h], dict=True) == [{b: h}]


def test_shared_acceleration_looks_like_another_steady_state():
    """At the start of a shared acceleration, every dispersion gives one answer."""
    start = sp.symbols("start", real=True)
    f = sp.exp(-((v - start * t) ** 2) / (2 * s**2))
    offset = (sp.diff(f, t) / sp.diff(f, v)).subs(t, 0)
    assert is_zero(offset + start)
    assert is_zero(sp.diff(offset, s))
    assert not is_zero(offset)


def test_selection_error():
    """An unmodelled fraction R = S_true/S_model adds S ∂(ln R)/∂z exactly.

    This is for the central Jeans form, where S is the variance of velocity.
    """
    kept = sp.Function("R")(z)
    seen = sp.diff(nu * kept * variance, z) / (nu * kept)
    added = seen - sp.diff(nu * variance, z) / nu
    assert is_zero(added - variance * sp.diff(sp.log(kept), z))
    assert not is_zero(added + variance * sp.diff(sp.log(kept), z))


def test_shared_fit_is_a_weighted_average_of_two_populations():
    """The squared loss sums (g_k + a s_k)² over points and populations."""
    slopes = sp.symbols("s1 s2", positive=True)
    terms = sp.symbols("g1 g2", real=True)
    trial = sp.symbols("trial", real=True)
    loss = sum((g + trial * k) ** 2 for g, k in zip(terms, slopes, strict=True))
    (best,) = sp.solve(sp.diff(loss, trial), trial)
    singles = [-g / k for g, k in zip(terms, slopes, strict=True)]
    weights = [k**2 / sum(q**2 for q in slopes) for k in slopes]
    assert is_zero(sum(weights) - 1)
    average = sum(m * one for m, one in zip(weights, singles, strict=True))
    assert is_zero(best - average)
    assert not is_zero(best - sum(singles) / 2)


def test_shared_fit_beats_both_populations_only_if_errors_have_opposite_signs():
    weight_1, weight_2, small, gap = sp.symbols("p1 p2 e d", positive=True)

    def excess(error_1, error_2):
        return (weight_1 * error_1 + weight_2 * error_2) / (weight_1 + weight_2)

    # Same sign: the average exceeds the smaller error by a positive amount.
    assert sp.simplify(excess(small + gap, small) - small).is_positive
    # Opposite signs: it can be zero.
    assert is_zero(excess(small / weight_1, -small / weight_2))


@pytest.mark.parametrize(
    ("weighted", "expected"), [(False, 0.90), (True, 0.81)], ids=["plain", "over_f"]
)
def test_quoted_weights_of_the_cold_population(weighted, expected):
    """Weights quoted for model 4 in docs/study/comparisons.md, to two figures."""
    f = sp.exp(-(v**2) / (2 * s**2)) / (s * sp.sqrt(2 * sp.pi))
    integrand = sp.simplify(sp.diff(f, v) ** 2 / (f if weighted else 1))
    weight = sp.integrate(integrand, (v, -sp.oo, sp.oo))
    cold, hot = (weight.subs(s, value) for value in (12, 25))
    assert round(float(cold / (cold + hot)), 2) == expected


def test_quoted_combination_that_removes_shared_selection():
    """The 1.30 and -0.30 in docs/study/false-signals.md."""
    m_cold, m_hot = sp.symbols("m_cold m_hot")
    solution = sp.solve([m_cold + m_hot - 1, 12**2 * m_cold + 25**2 * m_hot])
    assert round(float(solution[m_cold]), 2) == 1.30
    assert round(float(solution[m_hot]), 2) == -0.30


@pytest.mark.parametrize(("sigma_kms", "expected"), [(12, 0.015), (25, 0.064)])
def test_quoted_selection_error(sigma_kms, expected):
    """A 10% per kpc gradient, in docs/study/false-signals.md, in km/s/Myr."""
    error = (sigma_kms * KMS_TO_PC_PER_MYR) ** 2 * 0.1 / 1000 / KMS_TO_PC_PER_MYR
    assert round(error, 3) == expected


def test_disc_and_halo_potential_satisfies_poisson():
    """The disc and halo follow from their densities, and match the package."""
    grav, surface, scale, halo = sp.symbols("G Sigma h rho", positive=True)
    pull = (
        -2 * sp.pi * grav * surface * sp.tanh(z / scale) - 4 * sp.pi * grav * halo * z
    )
    disc = surface / (2 * scale) * (1 - sp.tanh(z / scale) ** 2)

    def poisson(density):
        return sp.diff(pull, z) + 4 * sp.pi * grav * density

    assert is_zero(poisson(disc + halo))
    assert not is_zero(poisson(2 * disc + halo))
    antiderivative = surface / 2 * sp.tanh(z / scale)
    assert is_zero(sp.diff(antiderivative, z) - disc)
    total = sp.limit(antiderivative, z, sp.oo) - sp.limit(antiderivative, z, -sp.oo)
    assert is_zero(total - surface)

    model = DiscHaloPotential()
    values = {
        grav: G,
        surface: model.surface_density,
        scale: model.scale_height,
        halo: model.halo_density,
    }
    heights = np.linspace(-3000, 3000, 13)
    exact = sp.lambdify(z, pull.subs(values), "numpy")(heights)
    np.testing.assert_allclose(model.acceleration(heights), exact, rtol=1e-12)
