"""Do abundance contours carry a different steady-state error from star counts?

1D toy model with the same potential and kicks as dual-species-toy-simulation.py.
Cold (12 km/s) and hot (25 km/s) stars are mixed in equal total numbers. They
have different abundances, so the mean abundance Y(z, v) has a gradient.

At each phase-space point, a steady state gives a = -v (dY/dz) / (dY/dv), and
the same formula holds for the density f. If every tracer starts as a function
of the same energy and feels the same field, Y and f have the same contours
at all later times, so the pointwise estimates must be identical.

Run: python abundance-contour-check.py     (needs numpy only)
"""
import numpy as np

C = 1.0227
G = 4.30091e-3 * C**2
SURF, H, RHO_DM = 53.0, 250.0, 0.0084
DZ, DT, T_OUT = 2.0, 0.25, 4.0
VEL = np.linspace(-120, 120, 1201)
WINDOWS = [(0, 100), (100, 300), (300, 600)]


def acc(z):
    return -2*np.pi*G*SURF*np.tanh(z/H) - 4*np.pi*G*RHO_DM*z


def phi(z):
    return 2*np.pi*G*SURF*H*np.log(np.cosh(z/H)) + 2*np.pi*G*RHO_DM*z*z


def snapshots(kick, z0):
    """Pre-kick energy at each (time, z-DZ/z/z+DZ, v)."""
    z, w = [a.copy() for a in np.meshgrid(z0 + DZ*np.array([-1, 0, 1]), VEL,
                                          indexing='ij')]
    out, times = [], []
    for i in range(int(600/DT) + 1):
        if i and i % int(T_OUT/DT) == 0:
            k = 5*C*(np.ones_like(z) if kick == 'uniform' else np.tanh(z/500))
            if kick == 'none':
                k = 0*z
            out.append((w - k)**2/2 + phi(z))
            times.append(i*DT)
        w -= acc(z)*DT/2
        z -= w*DT
        w -= acc(z)*DT/2
    return np.array(times), np.array(out)


def f0(e, sigma):
    s = sigma*C
    g = np.linspace(-8000, 8000, 40001)
    norm = np.exp(-phi(g)/s**2).sum()*(g[1]-g[0])*np.sqrt(2*np.pi)*s
    return np.exp(-e/s**2)/norm


def grads(q):
    return (VEL*(q[:, 2] - q[:, 0])/(2*DZ), np.gradient(q[:, 1], VEL, axis=-1))


def lsq(q, w):
    flow, qv = grads(q)
    return -(w*flow*qv).sum(-1)/(w*qv**2).sum(-1)


def rms(x):
    return np.sqrt(np.mean(x**2))


for kick in ('none', 'uniform', 'breathing'):
    for z0 in (400., 800.):
        t, e = snapshots(kick, z0)
        fc, fh = f0(e, 12), f0(e, 25)
        tot = fc + fh
        y = fc/tot                      # mean abundance: cold = 1, hot = 0
        true = acc(z0)
        # pointwise estimates, only where all gradients are well resolved
        r = {}
        for n, q in (('cold', fc), ('hot', fh), ('abundance', y)):
            flow, qv = grads(q)
            r[n] = (-flow/qv, np.abs(qv)/np.abs(qv).max(-1, keepdims=True))
        ok = np.all([v[1] > 0.05 for v in r.values()], axis=0)
        gap = max(np.median(np.abs(r[n][0]-r['hot'][0])[ok]) for n in ('cold', 'abundance'))/C
        err = np.median(np.abs(r['hot'][0]-true)[ok])/C
        print(f'\n{kick}, z={z0:.0f} pc: true a {true/C:.2f}. Pointwise: median '
              f'|error| {err:.3f}, median gap between tracers {gap:.4f} km/s/Myr')
        est = {'cold': lsq(fc, 1/np.maximum(fc[:, 1], 1e-12*fc.max())),
               'hot': lsq(fh, 1/np.maximum(fh[:, 1], 1e-12*fh.max())),
               'abundance': lsq(y, tot[:, 1])}
        er = {k: (v - true)/C for k, v in est.items()}
        for lo, hi in WINDOWS:
            m = (t >= lo) & (t < hi)
            print(f'  {lo}-{hi} Myr RMS error: ' + ', '.join(
                f'{k} {rms(v[m]):.3f}' for k, v in er.items()) +
                f"; abundance minus hot {rms((er['abundance']-er['hot'])[m]):.3f}")
