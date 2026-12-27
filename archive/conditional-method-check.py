"""Does fitting only p(v|z), with the tracer density left free, help the project?

Companion to dual-species-diagnostic-checks.py (same potential, units, kicks).
The potential is fixed, there is no noise except in part 1, and motion is 1D.

Joint fit (density known):     v d(ln f)/dz + a d(ln f)/dv = 0,          solve a
Conditional fit (density free): v d(ln p)/dz + v N + a d(ln p)/dv = 0,   solve a, N
Both are least squares weighted by f. In 1D, a(z) and N(z) are free functions,
so a pointwise fit gives the same optimum as a fit to the whole column.
A population is a mix of isothermal parts with variances s^2 (1 +/- eps), equal numbers.

Parts: 1. statistical error on the potential from p(v|z) alone
       2. conditional against joint fit after a kick
       3. two populations that share one selection function, solved for a and dlnS/dz
Errors are RMS in km/s/Myr at one height. In the steady case the conditional fit should give
zero: the small values left (up to 0.02) are grid error and shrink with DZ.
Run: python conditional-method-check.py (numpy only, under a minute)
"""
import numpy as np

C = 1.0227
G = 4.30091e-3 * C**2
SURF, H, RHO = 53.0, 250.0, 0.0084
DZ, DT, T_OUT, T_MAX = 1.0, 0.125, 4.0, 1000.0
VEL = np.linspace(-240, 240, 3201)
WIN = [(4, 100), (100, 300), (300, 600), (600, 1000)]
T = np.arange(0, int(T_MAX/T_OUT)+1)*T_OUT
acc = lambda z: -2*np.pi*G*SURF*np.tanh(z/H) - 4*np.pi*G*RHO*z
phi = lambda z: 2*np.pi*G*SURF*H*np.log(np.cosh(z/H)) + 2*np.pi*G*RHO*z*z
rms = lambda x: np.sqrt(np.mean(np.square(x)))


def energies(kick, z0, amp=5.0):
    """Energy before the kick for each (time, z0-DZ/z0/z0+DZ, v)."""
    z, w = [a.copy() for a in np.meshgrid(z0+DZ*np.array([-1., 0, 1]), VEL, indexing='ij')]
    out, every = [], int(T_OUT/DT)
    for i in range(int(T_MAX/DT)+1):
        if i % every == 0:
            u = {'none': 0*z, 'uniform': 1+0*z, 'breathing': np.tanh(z/500)}[kick]*amp*C
            out.append((w-u)**2/2 + phi(z))
        w -= acc(z)*DT/2; z -= w*DT; w -= acc(z)*DT/2
    return np.array(out)


def population(E, parts):
    """parts: list of (sigma in km/s, share of stars)."""
    g = np.linspace(-8000, 8000, 16001)
    f = 0
    for s, share in parts:
        s = s*C
        f = f + share*np.exp(-E/s**2)/(np.exp(-phi(g)/s**2).sum()*(g[1]-g[0])*np.sqrt(2*np.pi)*s)
    return f


def spread(sig, eps):
    return [(sig, 1.)] if eps == 0 else [(sig*np.sqrt(1-eps), .5), (sig*np.sqrt(1+eps), .5)]


def fits(f, z0, dlnS=0.):
    """Errors of joint and conditional fits. dlnS: unmodelled gradient per pc."""
    m = f[:, 1]
    g = np.gradient(m, VEL, axis=-1)/m                         # d ln f/dv
    lz = (f[:, 2]-f[:, 0])/(2*DZ)/m + dlnS                     # d ln f/dz as observed
    joint = -(m*g*VEL*lz).sum(-1)/(m*g*g).sum(-1)
    n = f.sum(-1); lnp_z = lz - ((n[:, 2]-n[:, 0])/(2*DZ)/n[:, 1] + dlnS)[:, None]
    x, y = VEL[None]+0*m, -VEL*lnp_z                           # unknowns N (x) and a (g)
    S = lambda p, q: (m*p*q).sum(-1)
    det = S(x, x)*S(g, g) - S(x, g)**2
    cond = (S(x, x)*S(g, y) - S(x, g)*S(x, y))/det
    return (joint-acc(z0))/C, (cond-acc(z0))/C


def part1():
    print('[1] error on (potential difference)/sigma^2 from p(v|z) alone, DF known')
    for eps in (.1, .3):
        kappa = 1+eps**2
        print(f'  spread {eps:.0%}: fourth-moment ratio kappa-1 = {kappa-1:.3f}, standard excess kurtosis'
              f' = {3*(kappa-1):.3f}; error for 1e4, 1e5, 1e6 stars: '
              + ', '.join(f'{np.sqrt(2/N)/eps**2:.3f}' for N in (1e4, 1e5, 1e6)))


def part2():
    pops = [('12, single sigma', spread(12, 0)), ('25, single sigma', spread(25, 0)),
            ('12, spread 10%', spread(12, .1)), ('25, spread 10%', spread(25, .1)),
            ('12, spread 30%', spread(12, .3)), ('25, spread 30%', spread(25, .3)),
            ('12 + 25 combined', [(12, .5), (25, .5)])]
    for z0 in (400., 800.):
        for kick in ('none', 'uniform', 'breathing'):
            E = energies(kick, z0)
            print(f'\n[2] {kick}, z={z0:.0f} pc, true a {-acc(z0)/C:.2f}. joint -> conditional, by time window')
            for name, parts in pops:
                if kick == 'none' and 'single' in name:
                    print(f'  {name:18s} singular: no unique answer'); continue
                j, c = fits(population(E, parts), z0)
                js, cs = fits(population(E, parts), z0, dlnS=1e-4)
                assert np.allclose(c, cs, atol=1e-6)           # spatial selection drops out
                print(f'  {name:18s} ' + '  '.join(
                    f'{lo}-{hi}: {rms(j[t]):.3f} -> {rms(c[t]):.3f}'
                    for lo, hi in WIN for t in [(T >= lo) & (T < hi)]))


def part3():
    s1, s2 = 12.**2, 25.**2
    print(f'\n[3] shared selection: a = {s2/(s2-s1):.2f} a_cold - {s1/(s2-s1):.2f} a_hot')
    for z0 in (400., 800.):
        for kick in ('none', 'uniform', 'breathing'):
            E = energies(kick, z0)
            for g in (0., 1e-4, 3e-4):
                c, h = (fits(population(E, spread(s, 0)), z0, g)[0] for s in (12, 25))
                a = (s2*c-s1*h)/(s2-s1)
                print(f'  {kick:9s} z={z0:.0f} gradient {g*1e5:.0f}%/kpc  hot / solved: ' + '  '.join(
                    f'{lo}-{hi}: {rms(h[t]):.3f} / {rms(a[t]):.3f}'
                    for lo, hi in WIN for t in [(T >= lo) & (T < hi)]))


if __name__ == '__main__':
    part1(); part2(); part3()
