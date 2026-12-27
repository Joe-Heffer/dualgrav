"""Do Li and Widrow's (2021) cold and hot subsamples disagree in acceleration?

Uses the published central values (arXiv:2101.07080v2, Table 3) and their potential
  psi(z) = w1^2 D (sqrt(z^2+D^2) - D) + w2^2 z^2 / 2     (their Eq. 10)
The scatter treats the quoted errors as independent and symmetric. The real errors are
correlated, so it is only a rough guide. Run: python li-widrow-force-check.py (numpy only)
"""
import numpy as np
G = 4.30091e-6                       # kpc (km/s)^2 / Msun
U = 1.0227e-3                        # (km/s)^2/kpc to km/s/Myr
FIT = {'cold': ((61.7, 3.85), (.17, .04), (35.8, 1.65)),   # w1, D, w2: value, error
       'hot': ((53.3, 2.5), (.70, .10), (17.1, 8.95)),
       'full': ((52.8, 1.35), (.36, .065), (31.4, 2.95))}
force = lambda z, w1, D, w2: U*(w1**2*D*z/np.hypot(z, D) + w2**2*z)
rho0 = lambda w1, D, w2: (w1**2 + w2**2)/(4*np.pi*G)*1e-9
rng = np.random.default_rng(0)
c0 = {k: [p[0] for p in v] for k, v in FIT.items()}
mc = {k: [np.abs(rng.normal(p[0], p[1], 100000)) for p in v] for k, v in FIT.items()}
for k in FIT:
    print(f'{k}: midplane density {rho0(*c0[k]):.4f} Msun/pc^3')
print('height pc | cold | hot | full  (km/s/Myr) | cold/hot - 1 | rough error')
for z in (.1, .2, .3, .4, .6, .8, 1., 1.2, 1.4):
    a = {k: force(z, *c0[k]) for k in FIT}
    r = force(z, *mc['cold'])/force(z, *mc['hot'])
    print(f"{z*1000:5.0f} | {a['cold']:.3f} | {a['hot']:.3f} | {a['full']:.3f} | "
          f"{100*(a['cold']/a['hot']-1):+.0f}% | {100*r.std():.0f}%")
