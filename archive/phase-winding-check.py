"""How far should a phase spiral wind in cold and hot populations?

Uses the potential of dual-species-toy-simulation.py. Test particles only:
no self-gravity, one dimension. Winding is the spread in vertical frequency
multiplied by time, in turns.

Run: python phase-winding-check.py     (needs numpy only)
"""
import numpy as np

C = 1.0227                      # km/s to pc/Myr
G = 4.30091e-3 * C**2           # pc^3 / Msun / Myr^2
SURF, H, RHO_DM = 53.0, 250.0, 0.0084


def phi(z):
    return 2*np.pi*G*SURF*H*np.log(np.cosh(z/H)) + 2*np.pi*G*RHO_DM*z*z


def period(zmax, n=4000):
    """Vertical period in Myr. z = zmax sin(t) removes the turning-point singularity."""
    t = (np.arange(n) + 0.5)/n * np.pi/2
    z = zmax*np.sin(t)
    return 4*np.sum(zmax*np.cos(t)/np.sqrt(2*(phi(zmax) - phi(z)))) * np.pi/2/n


zgrid = np.linspace(2, 4000, 2000)
omega = np.array([2*np.pi/period(a) for a in zgrid])
energy = phi(zgrid)
g = np.linspace(-6000, 6000, 24001)
rng = np.random.default_rng(1)

for sigma in (8.6, 12, 18, 25, 35):
    s = sigma*C
    cdf = np.cumsum(np.exp(-phi(g)/s**2))
    z = np.interp(rng.random(400_000), cdf/cdf[-1], g)
    v = rng.normal(0, s, 400_000)
    o = np.interp(v*v/2 + phi(z), energy, omega)
    lo, mid, hi = np.percentile(o, [16, 50, 84])
    turns = [(hi - lo)*T/(2*np.pi) for T in (500, 800)]
    print(f'{sigma} km/s: spread in z {z.std():.0f} pc, median period {2*np.pi/mid:.0f} Myr, '
          f'turns after 500 Myr {turns[0]:.2f}, after 800 Myr {turns[1]:.2f}')
