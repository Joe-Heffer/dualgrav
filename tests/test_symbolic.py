"""Computer algebra checks of the theory.

Each test derives a formula from docs/project/theory.md, or from the study design,
for the continuous equations. Each also gives the same check a false version of the
claim, which must fail. docs/methods/claims.md lists the claims and what is assumed.
The tests named test_quoted_... check the arithmetic of figures given in the docs.

These tests say nothing about the finite differences in the package, except where
one is named.
"""

import numpy as np
import pytest
import sympy as sp

from dualgrav.populations import COLD_SIGMA_KMS, HOT_SIGMA_KMS
from dualgrav.potentials import DiscHaloPotential
from dualgrav.units import KMS_TO_PC_PER_MYR, G

z, v, t, w = sp.symbols("z v t w", real=True)
s = sp.symbols("sigma", positive=True)


def is_zero(expression):
    return sp.simplify(expression) == 0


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
    remains is continuity for k = 0 and momentum for k = 1. The field must not depend
    on v. This checks the integrand only. Moving the derivatives outside the integral
    is assumed.
    """
    f, field = sp.Function("f")(z, v, t), sp.Function("a")(z, t)

    def remainder(k, source):
        boltzmann = sp.diff(f, t) + v * sp.diff(f, z) + field * sp.diff(f, v)
        moments = sp.diff(v**k * f, t) + sp.diff(v ** (k + 1) * f, z) - source
        return v**k * boltzmann - moments - sp.diff(field * v**k * f, v)

    assert is_zero(remainder(0, 0))
    assert not is_zero(remainder(0, f))  # stars being born
    assert is_zero(remainder(1, field * f))
    assert not is_zero(remainder(1, -field * f))


def test_jeans_central_error():
    nu_t, u_t = flow_derivatives()
    error = sp.diff(nu * variance, z) / nu - a
    assert is_zero(error - (-u_t - u * sp.diff(u, z)))
    assert not is_zero(error - (-u_t - u * nu_t / nu))  # the raw form's error


def test_boltzmann_equation_gives_the_cylindrical_jeans_equation():
    """The vertical Jeans equation for a steady disc, the same all the way round.

    Multiplying the Boltzmann equation by v_z leaves terms that are derivatives with
    respect to velocity. They integrate to zero if f vanishes at high velocity.
    """
    radius = sp.symbols("R", positive=True)
    v_r, v_phi, v_z = sp.symbols("v_R v_phi v_z", real=True)
    f = sp.Function("f")(radius, z, v_r, v_phi, v_z)
    pull_r, pull_z = (sp.Function(name)(radius, z) for name in ("a_R", "a_z"))
    rate_r = pull_r + v_phi**2 / radius
    rate_phi = -v_r * v_phi / radius
    boltzmann = (
        v_r * sp.diff(f, radius)
        + v_z * sp.diff(f, z)
        + rate_r * sp.diff(f, v_r)
        + rate_phi * sp.diff(f, v_phi)
        + pull_z * sp.diff(f, v_z)
    )
    vanishing = (
        sp.diff(rate_r * v_z * f, v_r)
        + sp.diff(rate_phi * v_z * f, v_phi)
        + sp.diff(pull_z * v_z * f, v_z)
    )
    vertical = sp.diff(v_z**2 * f, z) - pull_z * f
    round_disc = sp.diff(radius * v_r * v_z * f, radius) / radius
    flat = sp.diff(v_r * v_z * f, radius)
    assert is_zero(v_z * boltzmann - vanishing - vertical - round_disc)
    assert not is_zero(v_z * boltzmann - vanishing - vertical - flat)


def test_error_from_leaving_out_tilt():
    """The estimate minus the acceleration in the cylindrical Jeans equation.

    The equation holds ⟨v_R v_z⟩ and ⟨v_z²⟩. They equal the covariance C and the
    variance only if there is no mean radial or vertical velocity.
    """
    radius, h_density, h_cross = sp.symbols("R h_nu h_C", positive=True)
    density = sp.Function("n", positive=True)(z) * sp.exp(-radius / h_density)
    cross = sp.Function("C0")(z) * sp.exp(-radius / h_cross)
    spread = sp.Function("S")(radius, z)

    def error(flow_r, flow_z):
        vertical = sp.diff(density * (spread + flow_z**2), z) / density
        product = cross + flow_r * flow_z
        radial = sp.diff(radius * density * product, radius) / (radius * density)
        return sp.diff(density * spread, z) / density - (vertical + radial)

    expected = -cross * (1 / radius - 1 / h_density - 1 / h_cross)
    assert is_zero(error(0, 0) - expected)
    assert not is_zero(error(0, 0) + expected)
    flow_r, flow_z = sp.symbols("u_R u_z", positive=True)
    assert not is_zero(error(flow_r, flow_z) - expected)


def test_full_3d_cylindrical_jeans_error_and_asymmetric_drift():
    """Full 3D cylindrical vertical Jeans error, including advection and azimuth.

    Checks the Boltzmann integrand for both continuity and vertical momentum in
    non-axisymmetric cylindrical coordinates, the resulting jeans_central error,
    and the quoted 0.03 km/s/Myr asymmetric-drift difference.
    """
    radius, phi = sp.symbols("R phi", positive=True)
    v_r, v_phi, v_z = sp.symbols("v_R v_phi v_z", real=True)
    f = sp.Function("f")(radius, phi, z, v_r, v_phi, v_z, t)
    pull_r, pull_phi, pull_z = (
        sp.Function(name)(radius, phi, z, t) for name in ("a_R", "a_phi", "a_z")
    )
    rate_r = pull_r + v_phi**2 / radius
    rate_phi = pull_phi - v_r * v_phi / radius
    boltzmann = (
        sp.diff(f, t)
        + v_r * sp.diff(f, radius)
        + (v_phi / radius) * sp.diff(f, phi)
        + v_z * sp.diff(f, z)
        + rate_r * sp.diff(f, v_r)
        + rate_phi * sp.diff(f, v_phi)
        + pull_z * sp.diff(f, v_z)
    )

    def velocity_divergence(weight):
        return (
            sp.diff(rate_r * weight * f, v_r)
            + sp.diff(rate_phi * weight * f, v_phi)
            + sp.diff(pull_z * weight * f, v_z)
        )

    continuity_integrand = (
        sp.diff(f, t)
        + sp.diff(radius * v_r * f, radius) / radius
        + sp.diff(v_phi * f, phi) / radius
        + sp.diff(v_z * f, z)
    )
    momentum_integrand = (
        sp.diff(v_z * f, t)
        + sp.diff(radius * v_r * v_z * f, radius) / radius
        + sp.diff(v_phi * v_z * f, phi) / radius
        + sp.diff(v_z**2 * f, z)
        - pull_z * f
    )
    assert is_zero(boltzmann - velocity_divergence(1) - continuity_integrand)
    assert is_zero(v_z * boltzmann - velocity_divergence(v_z) - momentum_integrand)
    assert not is_zero(
        v_z * boltzmann
        - velocity_divergence(v_z)
        - (momentum_integrand - sp.diff(v_phi * v_z * f, phi) / radius)
    )

    # Subtract u_z times continuity from vertical momentum to get the error.
    n, u_r, u_phi, u_z, s_zz, s_rz, s_pz = (
        sp.Function(name)(radius, phi, z, t)
        for name in ("nu3", "u_R", "u_phi", "u_z", "S_zz", "S_Rz", "S_pz")
    )
    continuity = (
        sp.diff(n, t)
        + sp.diff(radius * n * u_r, radius) / radius
        + sp.diff(n * u_phi, phi) / radius
        + sp.diff(n * u_z, z)
    )
    momentum = (
        sp.diff(n * u_z, t)
        + sp.diff(radius * n * (s_rz + u_r * u_z), radius) / radius
        + sp.diff(n * (s_pz + u_phi * u_z), phi) / radius
        + sp.diff(n * (s_zz + u_z**2), z)
        - n * pull_z
    )
    jeans_error = sp.diff(n * s_zz, z) / n - pull_z
    expected = (
        -sp.diff(u_z, t)
        - u_z * sp.diff(u_z, z)
        - u_r * sp.diff(u_z, radius)
        - (u_phi / radius) * sp.diff(u_z, phi)
        - sp.diff(radius * n * s_rz, radius) / (radius * n)
        - sp.diff(n * s_pz, phi) / (radius * n)
    )
    assert is_zero((momentum - u_z * continuity) / n - (jeans_error - expected))
    assert not is_zero(
        (momentum - u_z * continuity) / n
        - (jeans_error - (expected + (u_phi / radius) * sp.diff(u_z, phi)))
    )

    # Quoted arithmetic: 1 km/s per kpc azimuthal gradient with Δu_φ = 30 km/s.
    delta_error = 30.0 * (1.0 / 1000.0) * KMS_TO_PC_PER_MYR
    assert round(delta_error, 2) == 0.03
    assert round(delta_error * 2, 2) != 0.03


def test_jeans_raw_error():
    nu_t, u_t = flow_derivatives()
    error = sp.diff(nu * (variance + u**2), z) / nu - a
    assert is_zero(error - (-u_t - u * nu_t / nu))
    assert not is_zero(error - (-u_t - u * sp.diff(u, z)))  # the central form's error


def test_least_squares_error_for_any_distribution():
    """The error is Σ w (∂f/∂t)(∂f/∂v) ÷ Σ w (∂f/∂v)², for any weights w.

    The sums here have three velocities. The rates come from the Boltzmann equation,
    with an acceleration that is the same at every velocity.
    """
    speeds = sp.symbols("v1:4", real=True)
    slopes_z = sp.symbols("fz1:4", real=True)
    slopes_v = sp.symbols("fv1:4", real=True, nonzero=True)
    weights = sp.symbols("w1:4", positive=True)
    true, trial = sp.symbols("true trial", real=True)
    points = list(zip(speeds, slopes_z, slopes_v, weights, strict=True))
    loss = sum(m * (y * fz + trial * fv) ** 2 for y, fz, fv, m in points)
    (best,) = sp.solve(sp.diff(loss, trial), trial)
    assert sp.diff(loss, trial, 2).is_positive  # so this is the minimum
    top = sum(m * (-y * fz - true * fv) * fv for y, fz, fv, m in points)
    bottom = sum(m * fv**2 for _, _, fv, m in points)
    assert is_zero(best - true - top / bottom)
    assert not is_zero(best - true + top / bottom)


def test_least_squares_error_for_a_gaussian():
    """The error is -∂u/∂t for any rate of change of a Gaussian, with weight 1/f.

    The rate r(v) is not specified, so f need not stay Gaussian. By the quotient rule,
    ∂u/∂t = ∫ (v - u) r dv / ν. The integrands of the two sides are compared. Weights
    are exactly 1/f at every velocity, and the integral covers all velocities.
    """
    number = sp.symbols("nu", positive=True)
    mean = sp.symbols("u", real=True)
    rate = sp.Function("r")(v)
    f = number * sp.exp(-((v - mean) ** 2) / (2 * s**2)) / (s * sp.sqrt(2 * sp.pi))
    slope = sp.diff(f, v)

    def error_integrand(weight):
        square = sp.simplify((slope**2 * weight).subs(v, w + mean))
        return rate * slope * weight / sp.integrate(square, (w, -sp.oo, sp.oo))

    mean_rate_integrand = (v - mean) * rate / number
    assert is_zero(error_integrand(1 / f) + mean_rate_integrand)
    assert not is_zero(error_integrand(1 / f) - mean_rate_integrand)
    assert not is_zero(error_integrand(1) + mean_rate_integrand)  # equal weights


def test_least_squares_error_needs_more_than_a_moving_mean():
    """For a skewed distribution, the error is not -∂u/∂t in general.

    Let X follow a gamma distribution of shape k. The velocity is -ln X, shifted and
    scaled to have a mean of u and a variance of 1. Its density is positive at every
    velocity, and k sets the skewness. Changing k alone leaves an error although
    ∂u/∂t is zero. Changing u alone does not break the formula.
    """
    k, order = sp.symbols("k c", positive=True)
    mean, big_x, log_x = sp.symbols("u X L", real=True)
    scale = sp.sqrt(sp.polygamma(1, k))
    minus_log = scale * (v - mean) - sp.polygamma(0, k)  # this is -ln X
    log_f = sp.log(scale) - k * minus_log - sp.exp(-minus_log) - sp.loggamma(k)

    def at_k_1(expression):
        """Write in terms of X and L = ln X, at k = 1 and u = 0."""
        inside = expression.subs(sp.exp(-minus_log), big_x)
        speed = (sp.polygamma(0, k) - log_x) / scale
        return sp.expand(inside.subs(v, mean + speed).subs({k: 1, mean: 0}).doit())

    def average(expression):
        """Average over X, using the mean of X^m (ln X)^n for a gamma distribution."""
        terms = sp.Poly(expression, big_x, log_x).terms()
        return sum(
            factor * sp.diff(sp.gamma(order), order, n).subs(order, 1 + m)
            for (m, n), factor in terms
        )

    assert is_zero(average(at_k_1(v)))
    assert is_zero(average(at_k_1(v**2)) - 1)
    slope = at_k_1(sp.diff(log_f, v))

    def error(parameter):
        """Return the error when this parameter grows at a rate of one."""
        rate = at_k_1(sp.diff(log_f, parameter))
        assert is_zero(average(rate))  # no stars are gained or lost
        return average(sp.expand(rate * slope)) / average(sp.expand(slope**2))

    assert is_zero(error(mean) + 1)
    assert abs(float(error(k))) > 0.01


# Rigid motion. The equilibrium f_eq(x, w) is even in w, and x = z - Z, w = v - dZ/dt.
x, omega, Z, Z_t, Z_tt = sp.symbols("x omega Z Z_t Z_tt", real=True)
f_eq = sp.Function("F")(x, w**2)


def rigid_rate(z_tt):
    """Return ∂f/∂t at fixed z and v, by the chain rule."""
    return -Z_t * sp.diff(f_eq, x) - z_tt * sp.diff(f_eq, w)


def test_pull_of_a_displaced_disc_moves_with_it():
    """Poisson's equation gives a_disc(z - Z), for any density profile.

    M(x) is the mass below x. It rises from zero to the total mass. Poisson's equation
    alone allows an extra pull that is the same at every height. Equal and opposite
    pulls far above and far below the disc rule it out.
    """
    grav, total = sp.symbols("G m", positive=True)
    extra = sp.symbols("extra", real=True)
    below = sp.Function("M")

    def pull(mass_below):
        return 2 * sp.pi * grav * (total - 2 * mass_below) + extra

    density = sp.diff(below(z - Z), z)

    def poisson(field):
        return sp.diff(field, z) + 4 * sp.pi * grav * density

    assert is_zero(poisson(pull(below(z - Z))))
    assert not is_zero(poisson(pull(below(z))))  # a pull that stays behind
    assert sp.solve(pull(total) + pull(0), extra) == [0]


def test_rigid_motion_starts_as_a_uniform_kick():
    """Z = (V0/ω) sin ωt starts at the plane with velocity V0."""
    kick, frequency = sp.symbols("V0 omega", positive=True)

    def follows(centre):
        speed = sp.diff(centre, t)
        return (
            is_zero(sp.diff(speed, t) + frequency**2 * centre)
            and is_zero(centre.subs(t, 0))
            and is_zero(speed.subs(t, 0) - kick)
        )

    assert follows(kick / frequency * sp.sin(frequency * t))
    assert not follows(kick / frequency * sp.cos(frequency * t))


def test_rigid_motion_solves_the_equations():
    """A displaced disc keeps its shape if it oscillates at the halo frequency.

    The disc's own gravity moves with it, as checked above. A uniform halo adds -ω² z.
    This shows that rigid motion is a solution, and not that it is the only one.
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
    """The central error is -d²Z/dt² for both populations. The raw errors differ.

    Before the kick, each population has ∂P/∂x = a_0 ν, where P is ν times the variance.
    Afterwards ν and P move with the disc, and the mean velocity is dZ/dt everywhere.
    """
    shift = sp.Function("Z")(t)
    speed, acceleration = sp.diff(shift, t), sp.diff(shift, t, 2)
    before = sp.Function("a_0")(z - shift)
    true = before + acceleration

    def errors(name):
        """Return the density, and the central and raw errors."""
        pressure = sp.Function(name)(z - shift)
        density = sp.diff(pressure, z) / before
        raw = sp.diff(pressure + density * speed**2, z) / density
        return density, sp.diff(pressure, z) / density - true, raw - true

    (density_1, central_1, raw_1), (density_2, central_2, raw_2) = map(
        errors, ("P1", "P2")
    )
    for density, central, raw in (
        (density_1, central_1, raw_1),
        (density_2, central_2, raw_2),
    ):
        assert is_zero(central + acceleration)
        assert not is_zero(central - acceleration)
        # The general formula for the raw form, with ∂u/∂t = d²Z/dt².
        assert is_zero(raw + acceleration + speed * sp.diff(sp.log(density), t))
        assert not is_zero(raw + acceleration - speed * sp.diff(sp.log(density), t))

    gap = speed**2 * sp.diff(sp.log(density_1) - sp.log(density_2), z)
    assert is_zero(raw_1 - raw_2 - gap)
    assert not is_zero(raw_1 - raw_2 + gap)
    assert not is_zero(raw_1 - raw_2)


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


def test_extra_populations_do_not_help_if_contours_are_shared():
    """One population fixes h = ∂Q/∂t, and the others then add no condition.

    A change b is hidden if some allowed h has b ∂f/∂v = F'(Q) h for every population.
    If F1' is not zero, the first population needs h = b ∂Q/∂v. So b is hidden exactly
    when b ∂Q/∂v is allowed, whatever the other populations are.
    """
    b, h = sp.Function("b")(z, t), sp.Symbol("h")
    shared, other = (sp.Function(name)(z, v, t) for name in ("Q", "P"))

    def condition(shape, contour):
        label = sp.Symbol("c")
        steepness = shape(label).diff(label).subs(label, contour).doit()
        return (b * sp.diff(shape(contour), v)).doit() - steepness * h

    first, second = sp.Function("F1"), sp.Function("F2")
    (needed,) = sp.solve(condition(first, shared), h)
    assert is_zero(needed - b * sp.diff(shared, v))
    assert is_zero(condition(second, shared).subs(h, needed))
    assert not is_zero(condition(second, other).subs(h, needed))
    # A population with F' = 0 allows any h, so it cannot stand in for the others.
    assert is_zero(condition(lambda _: sp.Integer(1), shared))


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
    """Isothermal populations that start to accelerate look steady in another field.

    Each is steady in the potential Φ until an extra acceleration, the same for all,
    is added. At that moment the mean velocity is still zero. The snapshot then fits
    a steady state in Φ for every dispersion, and misses the extra acceleration.
    """
    start = sp.symbols("start", real=True, nonzero=True)
    phi = sp.Function("Phi")(z)
    f = sp.exp(-((v - start * t) ** 2 / 2 + phi) / s**2)
    apparent = -sp.diff(phi, z)

    def remainder(field, rate):
        """Return the Boltzmann equation's remainder at the start."""
        return (rate + v * sp.diff(f, z) + field * sp.diff(f, v)).subs(t, 0)

    assert is_zero(remainder(apparent + start, sp.diff(f, t)))  # what happens
    assert not is_zero(remainder(apparent - start, sp.diff(f, t)))
    assert is_zero(remainder(apparent, 0))  # what a steady-state fit sees
    assert not is_zero(remainder(apparent + start, 0))


def test_selection_error():
    """An unmodelled fraction R = S_true/S_model adds S ∂(ln R)/∂z exactly.

    This is for the central Jeans form, where S is the variance of velocity.
    """
    true, model = (sp.Function(name, positive=True)(z) for name in ("St", "Sm"))
    kept = true / model
    seen = sp.diff(nu * kept * variance, z) / (nu * kept)
    added = seen - sp.diff(nu * variance, z) / nu
    assert is_zero(added - variance * sp.diff(sp.log(kept), z))
    assert not is_zero(added + variance * sp.diff(sp.log(kept), z))


def test_shared_fit_is_a_weighted_average_of_two_populations():
    """The loss sums c (g + a s)² over two populations, each at two velocities.

    Here g = v ∂f/∂z, s = ∂f/∂v, and c is a positive weight for each point.
    """
    trial = sp.symbols("trial", real=True)
    populations = [
        [
            (
                sp.Symbol(f"c{k}{j}", positive=True),
                sp.Symbol(f"g{k}{j}", real=True),
                sp.Symbol(f"s{k}{j}", real=True, nonzero=True),
            )
            for j in (1, 2)
        ]
        for k in (1, 2)
    ]

    def fit(points):
        loss = sum(c * (g + trial * slope) ** 2 for c, g, slope in points)
        (best,) = sp.solve(sp.diff(loss, trial), trial)
        return best

    shared = fit(populations[0] + populations[1])
    singles = [fit(points) for points in populations]
    strengths = [sum(c * slope**2 for c, _, slope in points) for points in populations]
    average = sum(d * one for d, one in zip(strengths, singles, strict=True))
    assert is_zero(shared - average / sum(strengths))
    assert not is_zero(shared - sum(singles) / 2)


def test_shared_fit_beats_both_populations_only_if_errors_have_opposite_signs():
    weight_1, weight_2, small, gap = sp.symbols("p1 p2 e d", positive=True)

    def excess(error_1, error_2):
        return (weight_1 * error_1 + weight_2 * error_2) / (weight_1 + weight_2)

    # Same sign: the average exceeds the smaller error by a positive amount.
    assert sp.simplify(excess(small + gap, small) - small).is_positive
    # Opposite signs: it can be zero.
    assert is_zero(excess(small / weight_1, -small / weight_2))


@pytest.mark.parametrize(
    ("weighted", "expected", "wrong"),
    [(False, 0.90, 0.81), (True, 0.81, 0.90)],
    ids=["plain", "over_f"],
)
def test_quoted_weights_of_the_cold_population(weighted, expected, wrong):
    """Weights quoted for model 4 in docs/study/comparisons.md, to two figures.

    The false version is the weight quoted for the other loss.
    """
    f = sp.exp(-(v**2) / (2 * s**2)) / (s * sp.sqrt(2 * sp.pi))
    integrand = sp.simplify(sp.diff(f, v) ** 2 / (f if weighted else 1))
    weight = sp.integrate(integrand, (v, -sp.oo, sp.oo))
    cold, hot = (weight.subs(s, value) for value in (12, 25))
    share = round(float(cold / (cold + hot)), 2)
    assert share == expected
    assert share != wrong


def test_velocity_test_is_zero_in_a_steady_state():
    """What is left after integrating by parts is a sum of derivatives.

    K(z) g(v) times the steady Boltzmann equation is -(v g K' + a g' K) f plus terms
    that integrate to zero, because K vanishes at the edges of the window and f
    vanishes at high velocity. So the two sums give the same a for every g.
    """
    f, field = sp.Function("f")(z, v), sp.Function("a")(z)
    kernel, g = sp.Function("K")(z), sp.Function("g")(v)
    steady = v * sp.diff(f, z) + field * sp.diff(f, v)
    edges = sp.diff(kernel * g * v * f, z) + sp.diff(kernel * g * field * f, v)
    sums = v * g * sp.diff(kernel, z) + field * sp.diff(g, v) * kernel
    assert is_zero(kernel * g * steady - edges + sums * f)
    assert not is_zero(kernel * g * steady - edges - sums * f)


def test_quoted_share_of_the_slow_stars():
    """The slow part has 1/(2√2), or 35%, of the Jeans estimate."""
    slow = v * sp.exp(-(v**2) / (2 * s**2))
    gaussian = sp.exp(-(v**2) / (2 * s**2)) / (sp.sqrt(2 * sp.pi) * s)
    share = sp.integrate(sp.diff(slow, v) * gaussian, (v, -sp.oo, sp.oo))
    assert is_zero(share - 1 / (2 * sp.sqrt(2)))
    assert not is_zero(share - sp.Rational(1, 2))
    assert round(100 * float(share)) == 35


def test_deep_potential_loss_is_concave_between_pointwise_estimates():
    """So its minimum is at a pointwise estimate, and is never an average."""
    gap, scale = sp.symbols("x k", positive=True)
    bend = sp.diff(sp.asinh(scale * gap), gap, 2)
    expected = -(scale**3) * gap / (1 + scale**2 * gap**2) ** sp.Rational(3, 2)
    assert is_zero(bend - expected)  # negative for every x > 0
    assert not (sp.diff(gap**2, gap, 2) < 0)  # a squared loss is not concave


@pytest.mark.parametrize("logarithmic", [False, True])
def test_quoted_share_of_cold_stars_that_decides_the_joint_fit(logarithmic):
    """For a small α the cold answer wins above σ_cold/σ_hot = 0.48 cold per hot star.

    Each population pulls with weight ∫ f |∂f/∂v| dv, or ∫ |∂f/∂v| dv for ln f.
    """
    number = sp.symbols("n", positive=True)
    f = number * sp.exp(-(v**2) / (2 * s**2)) / (sp.sqrt(2 * sp.pi) * s)
    integrand = -sp.diff(f, v) * (1 if logarithmic else f)
    pull = 2 * sp.integrate(integrand, (v, 0, sp.oo))
    power = 1 if logarithmic else 2
    assert is_zero(sp.diff(pull / (number / s) ** power, s))
    assert is_zero(sp.diff(pull / (number / s) ** power, number))
    assert not is_zero(sp.diff(pull / (number / s**2) ** power, s))
    assert round(COLD_SIGMA_KMS / HOT_SIGMA_KMS, 2) == 0.48


def test_quoted_combination_that_removes_shared_selection():
    """The 1.30 and -0.30 in docs/study/false-signals.md.

    The false version has a selection error that grows as σ and not σ².
    """

    def combination(power):
        m_cold, m_hot = sp.symbols("m_cold m_hot")
        solution = sp.solve(
            [m_cold + m_hot - 1, 12**power * m_cold + 25**power * m_hot]
        )
        return tuple(round(float(solution[m]), 2) for m in (m_cold, m_hot))

    assert combination(2) == (1.30, -0.30)
    assert combination(1) != (1.30, -0.30)


@pytest.mark.parametrize(("sigma_kms", "expected"), [(12, 0.015), (25, 0.064)])
def test_quoted_selection_error(sigma_kms, expected):
    """A 10% per kpc gradient, in docs/study/false-signals.md, in km/s/Myr.

    The false version leaves out the conversion from km/s to pc/Myr.
    """

    def error(conversion):
        return (sigma_kms * conversion) ** 2 * 0.1 / 1000 / conversion

    assert round(error(KMS_TO_PC_PER_MYR), 3) == expected
    assert round(error(1), 3) != expected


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

    disc_part = sp.log(sp.cosh(z / scale)) * scale * surface
    potential = 2 * sp.pi * grav * (disc_part + halo * z**2)
    assert is_zero(potential.subs(z, 0))
    assert is_zero((sp.diff(potential, z) + pull).rewrite(sp.exp))
    assert not is_zero((sp.diff(potential, z) - pull).rewrite(sp.exp))

    model = DiscHaloPotential()
    values = {
        grav: G,
        surface: model.surface_density,
        scale: model.scale_height,
        halo: model.halo_density,
    }
    heights = np.linspace(-3000, 3000, 13)
    for formula, computed in (
        (pull, model.acceleration(heights)),
        (potential, model.potential(heights)),
    ):
        exact = sp.lambdify(z, formula.subs(values), "numpy")(heights)
        np.testing.assert_allclose(computed, exact, rtol=1e-12)


def test_halo_density_error_from_acceleration_and_visible_matter():
    """An error in the pull, or in the visible matter, is read as halo density.

    The false versions leave out half of the pull of a slab, and the matter that
    lies above the height.
    """
    grav, surface, scale, halo = sp.symbols("G Sigma h rho", positive=True)
    extra, more = sp.symbols("Delta_a delta_Sigma", real=True)
    enclosed = sp.tanh(z / scale)

    def pull(visible, density):
        return -2 * sp.pi * grav * visible * enclosed - 4 * sp.pi * grav * density * z

    # The density that explains a pull with the visible matter held at Σ.
    inferred = sp.symbols("rho_fit", real=True)

    def fitted(measured, assumed):
        return sp.solve(sp.Eq(pull(assumed, inferred), measured), inferred)[0]

    from_pull = fitted(pull(surface, halo) + extra, surface) - halo
    assert is_zero(from_pull + extra / (4 * sp.pi * grav * z))
    assert not is_zero(from_pull + extra / (2 * sp.pi * grav * z))
    from_visible = fitted(pull(surface, halo), surface + more) - halo
    assert is_zero(from_visible + more * enclosed / (2 * z))
    assert not is_zero(from_visible + more / (2 * z))


def test_moments_of_a_breathing_mode_in_a_uniform_halo():
    """The start used by Banik et al. (2017), from their equation for f₁.

    Their section 2.2 gives ⟨v²⟩ and ⟨z²⟩ with the opposite signs, which are the
    false version here. The terms are zero at γ = π/2, the case that they simulate.
    """
    omega, epsilon = sp.symbols("omega epsilon", positive=True)
    energy = sp.symbols("E", positive=True)
    theta, gamma = sp.symbols("theta gamma", real=True)
    f0 = omega / (2 * sp.pi * s**2) * sp.exp(-energy / s**2)
    f1 = epsilon * energy * sp.diff(f0, energy) * sp.cos(2 * theta - gamma)
    height = sp.sqrt(2 * energy) / omega * sp.cos(theta)
    speed = -sp.sqrt(2 * energy) * sp.sin(theta)

    def mean(quantity):
        # An area dz dv is dE dθ / ω.
        inner = sp.expand(sp.expand_trig((f0 + f1) * quantity / omega))
        return sp.integrate(
            sp.integrate(inner, (theta, 0, 2 * sp.pi)), (energy, 0, sp.oo)
        )

    swing = epsilon * sp.cos(gamma)
    assert is_zero(mean(speed**2) - s**2 * (1 + swing))
    assert is_zero(mean(height**2) - s**2 / omega**2 * (1 - swing))
    assert is_zero(mean(height * speed) - epsilon * s**2 * sp.sin(gamma) / omega)
    assert not is_zero(mean(speed**2) - s**2 * (1 - swing))
    assert not is_zero(mean(height**2) - s**2 / omega**2 * (1 + swing))


def test_kuijken_gilmore_from_frequencies_matches_li_widrow():
    """Li and Widrow (2021) Eq. (10) and (14) match Kuijken-Gilmore form.

    The false version omits the √(1 + z²/D²) factor in the disc force.
    """
    w1, w2, d_scale, grav = sp.symbols("w1 w2 D G", positive=True)
    psi = w1**2 * d_scale * (sp.sqrt(z**2 + d_scale**2) - d_scale) + w2**2 * z**2 / 2
    pull = -sp.diff(psi, z)
    expected = -(w1**2 / sp.sqrt(1 + z**2 / d_scale**2) + w2**2) * z
    wrong = -(w1**2 + w2**2) * z
    assert is_zero(pull - expected)
    assert not is_zero(pull - wrong)

    sigma = w1**2 * d_scale / (2 * sp.pi * grav)
    rho = w2**2 / (4 * sp.pi * grav)
    kg_psi = (
        2 * sp.pi * grav * (sigma * (sp.sqrt(z**2 + d_scale**2) - d_scale) + rho * z**2)
    )
    assert is_zero(kg_psi - psi)


def test_parity_of_false_acceleration():
    """For even f(z, v) and odd b(z), b ∂f/∂v is even under (z, v) -> (-z, -v).

    The false version takes a constant (even) b, which produces an odd field.
    """
    h_scale = sp.symbols("h", positive=True)
    f = sp.exp(-((z / h_scale) ** 2) - (v / s) ** 2)
    b_odd = z
    b_even = sp.Integer(1)

    target_odd = b_odd * sp.diff(f, v)
    target_even = b_even * sp.diff(f, v)
    inverted_odd = target_odd.subs({z: -z, v: -v})
    inverted_even = target_even.subs({z: -z, v: -v})

    assert is_zero(inverted_odd - target_odd)
    assert not is_zero(inverted_odd + target_odd)
    assert is_zero(inverted_even + target_even)


def test_linked_maxwellian_mode_uniqueness():
    """A linked mode (c₁ b ∂f₁/∂v, c₂ b ∂f₂/∂v) misses (b ∂f₁/∂v, b ∂f₂/∂v) if c₁ ≠ c₂.

    With c₁ = c₂ (contrasting false version), the null space contains b ≠ 0.
    """
    s1, s2 = sp.symbols("s1 s2", positive=True)
    alpha, b = sp.symbols("alpha b", real=True)
    c1, c2 = sp.symbols("c1 c2", real=True)
    df1 = sp.diff(sp.exp(-(v**2) / (2 * s1**2)), v)
    df2 = sp.diff(sp.exp(-(v**2) / (2 * s2**2)), v)

    eq1 = (b - alpha * c1) * df1
    eq2 = (b - alpha * c2) * df2
    sol_unequal = sp.solve(
        [eq1.subs({c1: 1, c2: 2}), eq2.subs({c1: 1, c2: 2})], [b, alpha], dict=True
    )
    sol_equal = sp.solve(
        [eq1.subs({c1: 1, c2: 1}), eq2.subs({c1: 1, c2: 1})], [b, alpha], dict=True
    )

    assert sol_unequal == [{b: 0, alpha: 0}]
    assert sol_equal == [{b: alpha}]


def test_shapley_closure_and_interaction_two_and_three_causes():
    """Shapley values sum to v(C) - v(∅) and Grabisch-Roubens gives I_12 = b_12.

    Checked on a general three-cause polynomial game with all pairwise terms
    and a three-way interaction. The false version drops the interaction weight
    from φ_1, which breaks efficiency.
    """
    b0, b1, b2, b3, b12, b13, b23, b123 = sp.symbols(
        "b0 b1 b2 b3 b12 b13 b23 b123", real=True
    )

    def v(mask):
        x1 = 1 if (mask & 1) else 0
        x2 = 1 if (mask & 2) else 0
        x3 = 1 if (mask & 4) else 0
        return (
            b0
            + b1 * x1
            + b2 * x2
            + b3 * x3
            + b12 * x1 * x2
            + b13 * x1 * x3
            + b23 * x2 * x3
            + b123 * x1 * x2 * x3
        )

    def phi(i):
        bit = 1 << i
        total = 0
        for mask in range(8):
            if mask & bit:
                continue
            s = mask.bit_count()
            weight = sp.Rational(sp.factorial(s) * sp.factorial(2 - s), sp.factorial(3))
            total += weight * (v(mask | bit) - v(mask))
        return total

    total_change = v(7) - v(0)
    shapley_sum = phi(0) + phi(1) + phi(2)
    false_sum = (v(1) - v(0)) + phi(1) + phi(2)
    assert is_zero(shapley_sum - total_change)
    assert not is_zero(false_sum - total_change)

    i_12 = sp.Rational(1, 2) * (v(3) - v(1) - v(2) + v(0)) + sp.Rational(1, 2) * (
        v(7) - v(5) - v(6) + v(4)
    )
    assert is_zero(i_12.subs(b123, 0) - b12)
    assert not is_zero(i_12 - b12)


def test_density_law_and_isothermal_mixture_bias():
    """Verify density-law replacement bias and steady two-component mixture.

    Replacing ∂ln ν/∂z adds σ²(∂ln ν_assumed/∂z - ∂ln ν_true/∂z). A steady
    mixture of two isothermal components has zero full-Jeans error, whereas
    dropping ∂σ²_mix/∂z produces an error of -∂σ²_mix/∂z.
    """
    s1, s2, acc = sp.symbols("s1 s2 a", positive=True)
    p1 = sp.symbols("p1", positive=True)
    p2 = 1 - p1
    dln_assumed, dln_true = sp.symbols("g_a g_t", real=True)

    # Replacing density slope adds σ² (g_a - g_t).
    est_law = s1**2 * dln_assumed
    est_true = s1**2 * dln_true
    assert is_zero((est_law - est_true) - s1**2 * (dln_assumed - dln_true))
    assert not is_zero((est_law - est_true) - s1 * (dln_assumed - dln_true))

    # Steady two-component isothermal mixture.
    dln1 = acc / s1**2
    dln2 = acc / s2**2
    dln_mix = p1 * dln1 + p2 * dln2
    var_mix = p1 * s1**2 + p2 * s2**2
    dvar_mix = (s1**2 - s2**2) * p1 * p2 * (dln1 - dln2)
    full_jeans = var_mix * dln_mix + dvar_mix
    isothermal_jeans = var_mix * dln_mix
    assert is_zero(full_jeans - acc)
    assert not is_zero(isothermal_jeans - acc)
    assert is_zero((isothermal_jeans - acc) + dvar_mix)


def test_rotation_curve_density_and_acceleration_shift():
    """Check Oort relation 2(B² - A²) = 2(v_c/R)(dv_c/dR) and density shift.

    Confirms the sign: when slope_error = (dv_c/dR)_true - (dv_c/dR)_assumed
    is negative, δρ_est = -(2 v_c / R) slope_error / (4π G) is positive, and
    its magnitude for Δs = -2.9 km/s/kpc at v_c = 229 km/s, R = 8.122 kpc is
    about 0.003 M⊙/pc³.
    """
    v_c, radius, slope = sp.symbols("v_c R s", real=True)
    oort_a = sp.Rational(1, 2) * (v_c / radius - slope)
    oort_b = -sp.Rational(1, 2) * (v_c / radius + slope)
    assert is_zero(2 * (oort_b**2 - oort_a**2) - 2 * v_c * slope / radius)
    assert not is_zero(2 * (oort_b**2 - oort_a**2) + 2 * v_c * slope / radius)

    v_int = 229.0 * KMS_TO_PC_PER_MYR
    s_int = -2.9 * KMS_TO_PC_PER_MYR / 1000.0
    delta_rho = -(2.0 * v_int * s_int / 8122.0) / (4.0 * np.pi * G)
    assert 0.0029 < delta_rho < 0.0032
    assert not (delta_rho < 0.0)


def test_grabisch_roubens_pairwise_interaction_four_causes():
    """Verify Grabisch and Roubens (1999) Eq. (15) pairwise weights and recursion.

    For n = 4 causes, weights are t!(4 - t - 2)!/3! = (1/3, 1/6, 1/6, 1/3) for
    subsets T of size 0, 1, 1, 2 inside {3, 4}. The index satisfies
    I_12 = b12 + (b123 + b124)/2 + b1234/3 (independent of baseline b0 and
    unrelated terms) and the recursive axiom I_12(v) = φ_1(v_with_2) - φ_1(v_without_2).
    The false version replaces Shapley weights with uniform Banzhaf weights (1/4),
    which breaks both identities.
    """
    b0, b1, b2, b3, b4 = sp.symbols("b0 b1 b2 b3 b4", real=True)
    b12, b13, b14, b23, b24, b34 = sp.symbols("b12 b13 b14 b23 b24 b34", real=True)
    b123, b124, b134, b234, b1234 = sp.symbols("b123 b124 b134 b234 b1234", real=True)

    def v(mask):
        x1 = 1 if (mask & 1) else 0
        x2 = 1 if (mask & 2) else 0
        x3 = 1 if (mask & 4) else 0
        x4 = 1 if (mask & 8) else 0
        return (
            b0
            + b1 * x1
            + b2 * x2
            + b3 * x3
            + b4 * x4
            + b12 * x1 * x2
            + b13 * x1 * x3
            + b14 * x1 * x4
            + b23 * x2 * x3
            + b24 * x2 * x4
            + b34 * x3 * x4
            + b123 * x1 * x2 * x3
            + b124 * x1 * x2 * x4
            + b134 * x1 * x3 * x4
            + b234 * x2 * x3 * x4
            + b1234 * x1 * x2 * x3 * x4
        )

    rest_masks = (0, 4, 8, 12)
    weights = [
        sp.Rational(sp.factorial(m.bit_count()) * sp.factorial(2 - m.bit_count()), 6)
        for m in rest_masks
    ]
    assert weights == [
        sp.Rational(1, 3),
        sp.Rational(1, 6),
        sp.Rational(1, 6),
        sp.Rational(1, 3),
    ]
    assert sum(weights) == 1

    i_12 = sum(
        w * (v(m | 3) - v(m | 1) - v(m | 2) + v(m))
        for w, m in zip(weights, rest_masks, strict=True)
    )
    i_12_banzhaf = sum(
        sp.Rational(1, 4) * (v(m | 3) - v(m | 1) - v(m | 2) + v(m)) for m in rest_masks
    )

    expected = b12 + sp.Rational(1, 2) * (b123 + b124) + sp.Rational(1, 3) * b1234
    assert is_zero(i_12 - expected)
    assert not is_zero(i_12_banzhaf - expected)

    # Recursive axiom: I_12(v) = φ_1(v_with_2) - φ_1(v_without_2) on {1, 3, 4}.
    def phi_1_three(with_two):
        flag2 = 2 if with_two else 0
        total = 0
        for m in rest_masks:
            s = m.bit_count()
            w = sp.Rational(sp.factorial(s) * sp.factorial(2 - s), sp.factorial(3))
            total += w * (v(m | flag2 | 1) - v(m | flag2))
        return total

    recursive = phi_1_three(True) - phi_1_three(False)
    assert is_zero(i_12 - recursive)
    assert not is_zero(i_12_banzhaf - recursive)
