"""Noise-free checks on the 1D dual-species toy model.

Companion to dual-species-toy-simulation.py, with the same potential and kicks.
A collisionless distribution function is constant along orbits, so f(z, v, t)
is found exactly by integrating a phase-space grid backwards to the kick.
There is no particle noise and no trained flow.

Checks: 1. errors and correlations for cold, hot and combined samples
        2. three ways of solving the steady-state Boltzmann equation
        3. whether the difference predicts errors across height in one snapshot
        4. false acceleration from an unmodelled selection gradient
        5. false acceleration from smoothing a steady-state distribution
        6. a sigma-squared fit across four populations

Run: python dual-species-diagnostic-checks.py     (needs numpy only)
Errors are in km/s/Myr, which equals mm/s/yr.
"""
import numpy as np

C = 1.0227                      # km/s to pc/Myr
G = 4.30091e-3 * C**2           # pc^3 / Msun / Myr^2
SURF, H, RHO_DM = 53.0, 250.0, 0.0084   # Msun/pc^2, pc, Msun/pc^3
DZ, DT, T_OUT, T_MAX = 2.0, 0.25, 2.0, 600.0
WINDOWS = [(0, 100), (100, 300), (300, 600)]
TIMES = np.arange(1, int(T_MAX / T_OUT)) * T_OUT
VEL = np.linspace(-240, 240, 2401)      # one velocity grid for all populations


def acc(z):
    return -2*np.pi*G*SURF*np.tanh(z/H) - 4*np.pi*G*RHO_DM*z


def phi(z):
    return 2*np.pi*G*SURF*H*np.log(np.cosh(z/H)) + 2*np.pi*G*RHO_DM*z*z


def kick_velocity(z, kick, amp=5.0):
    """Kick in pc/Myr. amp is in km/s."""
    if kick == 'uniform':
        return amp * C * np.ones_like(z)
    if kick == 'breathing':
        return amp * C * np.tanh(z / 500)
    return np.zeros_like(z)


def distribution(sigma, kick, heights, amp=5.0):
    """f at [time, height, (z-DZ, z, z+DZ), velocity], unit total number."""
    s = sigma * C
    g = np.linspace(-8000, 8000, 40001)
    norm = np.exp(-phi(g)/s**2).sum() * (g[1]-g[0]) * np.sqrt(2*np.pi) * s
    z0 = (np.asarray(heights, float)[:, None] + DZ*np.array([-1, 0, 1])).ravel()
    z, w = [a.copy() for a in np.meshgrid(z0, VEL, indexing='ij')]
    every, out = int(T_OUT/DT), []
    for i in range(int(T_MAX/DT) + 1):
        if i % every == 0:
            e = (w - kick_velocity(z, kick, amp))**2/2 + phi(z)
            out.append(np.exp(-e/s**2) / norm)
        w -= acc(z)*DT/2
        z -= w*DT
        w -= acc(z)*DT/2
    return np.array(out).reshape(len(out), len(heights), 3, -1)


def errors(f, heights):
    """Steady-state acceleration error by four estimators, [time, height]."""
    mid = f[1:-1, :, 1]
    fv = np.gradient(mid, VEL, axis=-1)
    flow = VEL * (f[1:-1, :, 2] - f[1:-1, :, 0]) / (2*DZ)
    true = acc(np.asarray(heights, float))[None]
    u = (f[:, :, 1]*VEL).sum(-1) / f[:, :, 1].sum(-1)
    res = {'-du/dt': -(u[2:] - u[:-2]) / (2*T_OUT)}
    w = 1/np.maximum(mid, 1e-12*mid.max())
    res['weighted LSQ'] = -(w*flow*fv).sum(-1)/(w*fv**2).sum(-1) - true
    res['plain LSQ'] = -(flow*fv).sum(-1)/(fv**2).sum(-1) - true
    # absolute-value loss averaged over f: a weighted median of -flow/fv
    r = -flow/np.where(np.abs(fv) < 1e-300, 1e-300, fv)
    wt = mid*np.abs(fv)
    order = np.argsort(r, -1)
    r = np.take_along_axis(r, order, -1)
    cw = np.cumsum(np.take_along_axis(wt, order, -1), -1)
    j = (cw < cw[..., -1:]/2).sum(-1)
    res['absolute'] = np.take_along_axis(r, j[..., None], -1)[..., 0] - true
    return {k: v/C for k, v in res.items()}


def rms(x):
    return np.sqrt(np.mean(np.square(x)))


def corr(a, b):
    return np.corrcoef(a, b)[0, 1]


def window(lo, hi):
    return (TIMES >= lo) & (TIMES < hi)


def check_time_series(kick, amp=5.0):
    zs = [400., 800.]
    fc, fh = (distribution(s, kick, zs, amp) for s in (12, 25))
    c, h, m = (errors(f, zs) for f in (fc, fh, 0.5*(fc + fh)))
    print(f'\n[1, 2] {kick} kick, {amp} km/s. D = cold minus hot; '
          'combined = equal total numbers')
    for iz, z in enumerate(zs):
        for lo, hi in WINDOWS:
            t = window(lo, hi)
            a, b, k = (q['weighted LSQ'][t, iz] for q in (c, h, m))
            d = a - b
            ind = a.std()/np.hypot(a.std(), b.std())
            print(f'z={z:.0f} {lo}-{hi} Myr: RMS cold {rms(a):.3f} hot {rms(b):.3f}'
                  f' combined {rms(k):.3f} D {rms(d):.3f} | corr D,cold {corr(d,a):.2f}'
                  f' (independent {ind:.2f}) D,hot {corr(d,b):.2f}'
                  f' D,combined {corr(d,k):.2f}')
            if amp == 5.0:
                print('      hot RMS by estimator: ' + ', '.join(
                    f'{n} {rms(v[t, iz]):.3f}' for n, v in h.items()))


def check_spatial(kick):
    zs = np.arange(-1000., 1001., 50.)
    c, h = (errors(distribution(s, kick, zs), zs)['weighted LSQ'] for s in (12, 25))
    d = np.abs(c - h)
    print(f'\n[3] {kick}: correlation of error sizes across height, median over snapshots')
    for lo, hi in WINDOWS:
        i = np.where(window(lo, hi))[0]
        print(f'{lo}-{hi} Myr: |D| with |cold| {np.median([corr(d[j], abs(c[j])) for j in i]):.2f}'
              f', |D| with |hot| {np.median([corr(d[j], abs(h[j])) for j in i]):.2f}')


def check_selection():
    print('\n[4] false acceleration from a 10% per kpc unmodelled selection gradient')
    for s in (12, 25):
        print(f'sigma {s}: {(s*C)**2*1e-4/C:.3f}')


def check_smoothing():
    print('\n[5] bias from Gaussian smoothing of a steady state (stand-in for a flow)')
    g = np.arange(-6000., 6000., DZ)
    for hz, hv in ((50, 2), (100, 4), (50, 0), (0, 2)):
        for sigma in (12, 25):
            s = sigma*C
            n = np.exp(-phi(g)/s**2)
            if hz:
                k = np.exp(-.5*(np.arange(-500, 501, DZ)/hz)**2)
                n = np.convolve(n, k/k.sum(), 'same')
            a = (s*s + (hv*C)**2)*np.gradient(np.log(np.maximum(n, 1e-300)), g)
            b = [100*(np.interp(z, g, a)/acc(z) - 1) for z in (400., 800.)]
            print(f'{hz} pc, {hv} km/s, sigma {sigma}: {b[0]:+.1f}% at 400 pc, {b[1]:+.1f}% at 800 pc')


def check_sigma_fit(kick):
    """Fit a_i = a0 + g sigma_i^2. Selection gives this form exactly."""
    sig = np.array([12., 18., 25., 35.])
    e = np.array([errors(distribution(s, kick, [400.]), [400.])['weighted LSQ'][:, 0]
                  for s in sig])
    x = (sig*C)**2/C                       # false acceleration per unit d ln S/dz
    A = np.column_stack([np.ones(4), x])
    print(f'\n[6] {kick}: sigma^2 fit, populations 12, 18, 25, 35 km/s, z=400 pc')
    for grad in (0., 1e-4):
        y = e + grad*x[:, None]
        a0, g = np.linalg.lstsq(A, y, rcond=None)[0]
        for lo, hi in WINDOWS:
            t = window(lo, hi)
            print(f'selection {grad*1e5:.0f}%/kpc, {lo}-{hi} Myr: RMS a0 {rms(a0[t]):.3f}, '
                  f'25 km/s {rms(y[2, t]):.3f}, 35 km/s {rms(y[3, t]):.3f}; '
                  f'fitted gradient {g[t].mean()*1e5:.1f} +/- {g[t].std()*1e5:.1f} %/kpc')


if __name__ == '__main__':
    for k in ('none', 'uniform', 'breathing'):
        if k == 'none':
            f = distribution(12, k, [400.])
            print('steady-state check, largest error:',
                  max(np.abs(v).max() for v in errors(f, [400.]).values()))
            continue
        check_time_series(k)
        check_spatial(k)
        check_sigma_fit(k)
    check_time_series('breathing', amp=3.0)   # 6 km/s/kpc near the plane
    check_selection()
    check_smoothing()
