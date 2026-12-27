"""Does self-gravity change how steady-state errors decay in the toy model?

One vertical dimension. The disc is made of the cold (12 km/s) and hot (25 km/s)
populations in equilibrium with their own gravity and a fixed halo.
  fixed    gravity frozen at equilibrium (as in dual-species-toy-simulation.py)
  live     perturbed density attracts through sgn(z) exp(-2 pi |z| / L), the exact
           vertical force of a ripple of horizontal wavelength L. L = inf is an
           infinite plane sheet.
  shear    as live, but L shrinks as differential rotation winds an m = 1 ripple.
           The force is also cut by exp(-(k A)^2) for epicycles of size A kpc.
           This cut is a crude stand-in for horizontal motion. No gas or live halo.
Particles supply the force history. Errors then come from exact orbits traced
back to the kick, so they have no direct particle noise.
Fitted winding time: slope of angle phase against frequency, as in Asano & Antoja.

Run: python self-gravity-decay-check.py [N]        all cases, about 12 min at N = 400000
     python self-gravity-decay-check.py [N] equal  errors at equal fitted winding time
Needs numpy and numba. N is mirrored particles per population, half of them drawn.
"""
import sys
import numpy as np
from numba import njit, prange

C = 1.0227
G = 4.30091e-3*C**2
SURF, RHO = 53.0, 0.0084
SIG, FRAC = np.array([12., 25.]), np.array([0.6, 0.4])   # surface density shares
ZM, DG = 6000., 10.
g = np.arange(-ZM, ZM + DG/2, DG)
DT, TMAX, N = 1.0, 1500, int(sys.argv[1]) if len(sys.argv) > 1 else 1_000_000
TO = np.arange(5, TMAX, 5)
WIN = [(0, 100), (100, 300), (300, 600), (600, 900), (900, 1200), (1200, 1500)]
VEL = np.linspace(-130, 130, 1301)*C

# ---- self-consistent equilibrium
phi = 2*np.pi*G*SURF*250*np.log(np.cosh(g/250)) + 2*np.pi*G*RHO*g*g
for _ in range(300):
    comp = np.array([np.exp(-phi/(s*C)**2) for s in SIG])
    comp *= (SURF*FRAC/(comp.sum(1)*DG))[:, None]
    rho = comp.sum(0)
    cum = np.cumsum(rho)*DG - rho*DG/2
    a0 = -2*np.pi*G*(2*cum - SURF) - 4*np.pi*G*RHO*g
    new = -np.concatenate([[0], np.cumsum((a0[1:] + a0[:-1])/2*DG)])
    phi = 0.5*phi + 0.5*(new - new[len(g)//2])
AMID = float(np.interp(400, g, a0))


@njit(parallel=True, fastmath=True)
def push(z, v, a, dt):
    for i in prange(z.size):
        x = min(max((z[i] + ZM)/DG, 0.), a.size - 1.001); j = int(x)
        v[i] += dt*(a[j] + (x - j)*(a[j+1] - a[j]))


@njit
def deposit(z, w, n):
    d = np.zeros(n)
    for i in range(z.size):
        x = (z[i] + ZM)/DG
        if 0 <= x < n - 1:
            j = int(x); d[j] += w[i]*(1 - x + j); d[j+1] += w[i]*(x - j)
    return d/DG


# ---- frequency and angle in the equilibrium potential
zt = np.linspace(1, 3500, 1500)
tt = (np.arange(1000) + .5)/1000*np.pi/2
def ph(x): return np.interp(np.abs(x), g[g >= 0], phi[g >= 0])
ET = ph(zt)
OM = np.array([2*np.pi/(4*np.sum(z*np.cos(tt)/np.sqrt(2*(ph(z) - ph(z*np.sin(tt)))))*np.pi/2/1000) for z in zt])
OM = np.interp(zt, zt[10:], OM[10:])


def fitted_time(z, v, m):
    """Phase of <exp(i m angle)> against frequency; harmonic angle is adequate."""
    E = v*v/2 + ph(z)
    o = np.interp(E, ET, OM); zm = np.interp(E, ET, zt)
    th = np.arctan2(-v/np.sqrt(2*E), np.clip(z/zm, -1, 1))*-1
    edges = np.quantile(o, np.linspace(.02, .9, 41)); k = np.digitize(o, edges)
    c = np.array([np.exp(-1j*m*th[k == i]).mean() for i in range(1, 41)])
    om = np.array([o[k == i].mean() for i in range(1, 41)])
    ts = np.arange(-100, 1600, 2.)
    s = np.abs(np.exp(-1j*np.outer(ts, m*om)) @ (c/np.abs(c)))
    return ts[s.argmax()], s.max()/40


KY, SHEAR = 1/8000, 30*C*1e-3        # m = 1 at 8 kpc; 2A = 30 km/s/kpc


def kick(z, kind):
    return 5*C*(np.ones_like(z) if kind == 'uniform' else np.tanh(z/500)) if kind != 'none' else 0*z


def run(kind, L):
    rng = np.random.default_rng(1); zs, vs, ws = [], [], []
    for s, f in zip(SIG, FRAC):
        c = np.cumsum(np.exp(-phi/(s*C)**2)); c /= c[-1]
        z = np.interp((np.arange(N//2) + rng.random(N//2))/(N//2), c, g + DG/2); v = rng.normal(0, s*C, N//2)
        zs += [z, -z]; vs += [v, -v]; ws += [np.full(N, SURF*f/N)]
    z, v, w = map(np.concatenate, (zs, vs, ws))
    v += kick(z, kind)
    if L is not None:
        d = g[:, None] - g[None, :]
        kernel = lambda k: -2*np.pi*G*np.sign(d)*np.exp(-k*np.abs(d))*DG
        shear = isinstance(L, tuple)
        if not shear: K = kernel(2*np.pi/L)
        r0 = deposit(z, w, g.size)
    hist, tf = np.empty((TMAX + 1, g.size)), {}
    for i in range(TMAX + 1):
        if L is not None and shear and i % 5 == 0:
            k = KY*np.hypot(1, SHEAR*i)              # per pc
            K = kernel(k)*np.exp(-(k*1000*L[1])**2)
        a = a0 if L is None else a0 + K @ (deposit(z, w, g.size) - r0)
        hist[i] = a
        if i: push(z, v, a, DT/2)
        if i % 50 == 0 and i and kind != 'none':
            tf[i] = fitted_time(z, v, 1 if kind == 'uniform' else 2)
        push(z, v, a, DT/2); z += v*DT
    return hist, tf


@njit(parallel=True, fastmath=True)
def back(z, v, start, hist):
    for i in prange(z.size):
        x, u = z[i], v[i]
        for n in range(start[i], -1, -1):
            for half in range(2):
                if (n == start[i] and half == 0) or (n == 0 and half == 1): continue
                y = min(max((x + ZM)/DG, 0.), hist.shape[1] - 1.001); j = int(y)
                u -= DT/2*(hist[n, j] + (y - j)*(hist[n, j+1] - hist[n, j]))
            if n: x -= u*DT
        z[i], v[i] = x, u


def errors(kind, hist):
    """Weighted least-squares steady-state error, [population, time, side] in km/s/Myr."""
    H = np.array([-400., 400.]); dz = 2.
    Z, T, D, V = [q.ravel().copy() for q in np.meshgrid(H, TO, [-dz, 0, dz], VEL, indexing='ij')]
    z = Z + D; v = V.copy(); back(z, v, T.astype(np.int64), hist)
    E = (v - kick(z, kind))**2/2 + np.interp(z, g, phi)
    sh = (2, TO.size, 3, VEL.size); out = []
    true = np.array([[np.interp(h, g, hist[t]) for t in TO] for h in H])
    for s, f in zip(SIG, FRAC):
        F = np.exp(-E/(s*C)**2).reshape(sh); mid = F[:, :, 1]
        fv = np.gradient(mid, VEL, axis=-1); flow = VEL*(F[:, :, 2] - F[:, :, 0])/(2*dz)
        wt = 1/np.maximum(mid, 1e-12*mid.max())
        out.append(((-(wt*flow*fv).sum(-1)/(wt*fv**2).sum(-1)) - true).T/C)
    return np.array(out)


CASES = (None, 2500., 5000., 10000., np.inf, ('shear', 0.), ('shear', 0.5), ('shear', 0.95))
rms = lambda x: np.sqrt(np.mean(x**2))


def equal_winding():
    """Uniform kick: errors in windows of fitted winding time and of true time."""
    S = 100/abs(AMID/C)
    for L in (None, ('shear', 0.5), ('shear', 0.7), ('shear', 0.95)):
        hist, tf = run('uniform', L); e = errors('uniform', hist)
        lag = np.median([k - a for k, (a, b) in tf.items() if k >= 900])
        print(f'\n{L}: lag {lag:.0f} Myr')
        for lo, hi in ((100, 300), (300, 600), (600, 900)):
            for name, off in (('fitted', lag), ('true', 0)):
                t = (TO >= lo + off) & (TO < hi + off); c, h = e[0][t, 1], e[1][t, 1]
                D = rms(c - h)*S
                print(f'  {name} {lo}-{hi}: cold {rms(c)*S:.1f} hot {rms(h)*S:.1f} '
                      f'diff {D:.1f} need {D/18**.5:.2f}')
        sys.stdout.flush()


if __name__ == '__main__':
    if 'equal' in sys.argv:
        equal_winding(); sys.exit()
    print(f'true acceleration at 400 pc {AMID/C:.2f} km/s/Myr; median period '
          f'{2*np.pi/np.interp(400, zt, OM):.0f} Myr at zmax 400 pc')
    S = 100/abs(AMID/C)
    for kind in ('none', 'uniform', 'breathing'):
        for L in CASES:
            if kind == 'none' and L not in (None, np.inf, ('shear', 0.)): continue
            hist, tf = run(kind, L); e = errors(kind, hist)
            name = 'fixed' if L is None else f'shear A={L[1]} kpc' if isinstance(L, tuple) else f'live L={L/1000:g} kpc'
            print(f'\n{kind}, {name}. Errors in % of true. need = precision per population for 3 sigma')
            for lo, hi in WIN:
                t = (TO >= lo) & (TO < hi); c, h = e[0][t], e[1][t]
                sym = lambda x: (x[:, 1] - x[:, 0])/2
                D = rms((c - h)[:, 1])*S
                print(f'{lo:5d}-{hi:<5d} cold {rms(c[:,1])*S:5.1f} hot {rms(h[:,1])*S:5.1f} diff {D:5.1f} need {D/3/2**.5:4.2f}'
                      f' | odd part: cold {rms(sym(c))*S:5.1f} hot {rms(sym(h))*S:5.1f}')
            if tf: print('  fitted time (coherence): ' + ', '.join(f'{k}:{a:.0f}({b:.2f})' for k, (a, b) in tf.items() if k % 100 == 0))
            sys.stdout.flush()
