"""Which stellar population gives the smallest acceleration error?

Companion to dual-species-diagnostic-checks.py: same 1D potential and kicks.
Every population starts as f = exp(-E/sigma^2), so one backwards integration
of the phase-space grid gives the initial energy E(z, v, t) for all of them.

Checks: 1. disequilibrium error against sigma, for local and whole-region fits
        2. size of the velocity-dependence signal (model 8) against sigma
        3. best sigma once selection, tilt and sampling errors are added
        4. strength of the published FIRE-2 correlations, given 16 volumes

Whole-region fits use |z| <= 1500 pc and the correct disc scale height.
"counts" uses star counts; "abund" uses mean abundance rising as sqrt(E).
If abundance is linear in E, its fit is identical to the counts fit.
Run: python baseline-population-check.py   (numpy only). Errors in km/s/Myr.
"""
import math
import numpy as np

C = 1.0227
G = 4.30091e-3 * C**2
SURF, H, RHO = 53.0, 250.0, 0.0084
DZ, DT, T_OUT, T_MAX = 2.0, 0.5, 4.0, 1000.0
SIG = np.array([8, 12, 16, 20, 25, 30, 35, 45.])
ZS = np.arange(-1500., 1501., 50.)
VEL = np.linspace(-240, 240, 1201)
WIN = [(4, 100), (100, 300), (300, 600), (600, 1000)]
HTS = [400., 800., 1200.]
METHODS = ['LSQ', 'Jeans', 'abs', 'glob counts', 'glob abund', 'vel signal']


def acc(z):
    return -2*np.pi*G*SURF*np.tanh(z/H) - 4*np.pi*G*RHO*z


def phi(z):
    return 2*np.pi*G*SURF*H*np.log(np.cosh(z/H)) + 2*np.pi*G*RHO*z*z


def kick_v(z, kick):
    return {'none': 0*z, 'uniform': 5*C + 0*z,
            'breathing': 5*C*np.tanh(z/500)}[kick]


def snapshot(E):
    """Errors [method, sigma, height] at one time."""
    mid = E[:, 1]
    Ez = (E[:, 2] - E[:, 0])/(2*DZ)
    Ev = np.gradient(mid, VEL, axis=1)
    true = acc(ZS)
    ih = [int(np.argmin(abs(ZS - h))) for h in HTS]
    basis = np.array([np.tanh(ZS/H), ZS/1000])
    out = np.zeros((len(METHODS), len(SIG), len(HTS)))
    for k, sig in enumerate(SIG):
        s2 = (sig*C)**2
        f = np.exp(-E/s2)
        w = f[:, 1]
        num, den = -(w*VEL*Ez*Ev).sum(1), (w*Ev**2).sum(1)
        a = num/den
        out[0, k] = (a - true)[ih]
        p = (f*VEL**2).sum(-1)
        out[1, k] = ((p[:, 2] - p[:, 0])/(2*DZ)/w.sum(1) - true)[ih]
        for n, j in enumerate(ih):               # weighted median
            ev = np.where(abs(Ev[j]) < 1e-9, 1e-9, Ev[j])
            r, q = -VEL*Ez[j]/ev, w[j]*abs(ev)
            o = np.argsort(r)
            cw = np.cumsum(q[o])
            out[2, k, n] = r[o][np.searchsorted(cw, cw[-1]/2)] - true[j]
        for m, ww in ((3, w), (4, w/np.maximum(mid, 1e-6))):
            nn, dd = -(ww*VEL*Ez*Ev).sum(1), (ww*Ev**2).sum(1)
            par = np.linalg.solve((basis*dd) @ basis.T, basis @ nn)
            out[m, k] = (par @ basis - true)[ih]
        res = (w*(VEL*Ez + a[:, None]*Ev)**2).sum(1)/den
        out[5, k] = np.sqrt(res)[ih]
    return out/C


def run(kick):
    z0 = (ZS[:, None] + DZ*np.array([-1, 0, 1]))[..., None]
    z, v = [x.copy() for x in np.broadcast_arrays(z0, VEL)]
    T, R = [], []
    for i in range(int(T_MAX/DT) + 1):
        if i and i % int(T_OUT/DT) == 0:
            R.append(snapshot((v - kick_v(z, kick))**2/2 + phi(z)))
            T.append(i*DT)
        v -= acc(z)*DT/2
        z -= v*DT
        v -= acc(z)*DT/2
    return np.array(T), np.array(R)


def rms(x):
    return np.sqrt(np.mean(x**2, axis=0))


def nu(z, sig):
    """Density at z per star, 1/pc."""
    g = np.linspace(-8000, 8000, 16001)
    s2 = (sig*C)**2
    return np.exp(-phi(z)/s2)/np.exp(-phi(g)/s2).sum()


def other_errors(z, sel, tilt, N, width=200., ratio=1.8):
    """Illustrative error terms for each sigma.
    sel: unmodelled selection gradient per kpc. tilt: fraction of the tilt term
    left uncorrected, with the velocity ellipsoid pointing at the Galactic
    centre, sigma_R = ratio*sigma_z, density scale length 3 kpc, sigma^2 scale
    length 7 kpc, R = 8 kpc. N: stars in the whole column, per population."""
    s2 = (SIG*C)**2
    e_sel = s2*sel/1000/C
    e_tilt = tilt*(ratio**2 - 1)*s2*(z/8000)*abs(1/8000 - 1/3000 - 1/7000)/C
    n = N*width*np.array([nu(z, s) for s in SIG])
    return e_sel, e_tilt, s2*np.sqrt(12/n)/width/C


def row(x):
    return ' '.join(f'{y:7.3f}' for y in x)


if __name__ == '__main__':
    print('sigma', row(SIG), '| true a', row(-acc(np.array(HTS))/C))
    T, R0 = run('none')
    print('steady state, largest error', abs(R0).max(axis=(0, 2, 3)))
    store = {}
    for kick in ('uniform', 'breathing'):
        T, R = run(kick)
        store[kick] = {w: rms(R[(T >= w[0]) & (T < w[1])]) for w in WIN}
        for m, name in enumerate(METHODS):
            print(f'\n[{2 if m == 5 else 1}] {kick}: {name}')
            for n, h in enumerate(HTS):
                for w in WIN:
                    print(f'{h:5.0f} {w[0]:4d}-{w[1]:4d}', row(store[kick][w][m, :, n]))
    print('\n[3] other terms at each sigma (sel 10%/kpc, full tilt, 1e6 stars)')
    for h in HTS:
        for lab, e in zip(('sel', 'tilt', 'noise'), other_errors(h, .1, 1, 1e6)):
            print(f'{h:5.0f} {lab:6s}', row(e))
    cases = {'none': (0, 0, 1e12), 'optimistic': (.05, .1, 1e6),
             'middle': (.1, .3, 1e6), 'pessimistic': (.2, 1, 1e5)}
    print('\nbest sigma [error there / error at 25 / at 45], local LSQ')
    for kick in store:
        for h_i, h in enumerate(HTS):
            for w in WIN:
                s = f'{kick:9s} {h:5.0f} {w[0]:4d}-{w[1]:4d} '
                for lab, c in cases.items():
                    d = store[kick][w][0, :, h_i]
                    tot = np.sqrt(d**2 + sum(e**2 for e in other_errors(h, *c)))
                    b = tot.argmin()
                    s += f'| {lab} {SIG[b]:.0f} [{tot[b]:.3f}/{tot[4]:.3f}/{tot[7]:.3f}] '
                print(s)
    print('\n[4] FIRE-2 correlations, 16 volumes: two-sided p and 95% range (Fisher z)')
    for name, r in (('old-star fraction', .56), ('surface density', -.49)):
        zf, se = math.atanh(r), 1/math.sqrt(13)
        print(f'{name}: r={r}, p={math.erfc(abs(zf)/se/math.sqrt(2)):.3f}, '
              f'{math.tanh(zf-1.96*se):.2f} to {math.tanh(zf+1.96*se):.2f}')
