"""False acceleration from uncorrected Gaia DR4 radial velocity errors.

Errors were read by pixel position from Figure 6 of arXiv:2612.05093, for
3500 < Teff <= 6500 K: median and 16th-84th percentiles, good to about 10%.
A steady isothermal population of dispersion s with error e(z) has, from Jeans,
    a_est - a = e^2 a/s^2 - d(e^2)/dz
The second term is the same for every population with the same stars at each height,
so it cancels in a difference: false difference / a = e^2 (1/s1^2 - 1/s2^2).
e^2 is the mean square, from a log-normal with the plotted percentiles. The line of
sight is vertical, which is the worst case; elsewhere multiply e^2 by sin^2(b).
Proper motion and distance errors are not included. Extinction is ignored.
Run: python dr4-velocity-error-check.py (numpy only)
"""
import numpy as np
MAG = np.array([10, 11, 12, 12.5, 13, 13.5, 14, 14.5, 15, 15.5])
MED = np.array([.23, .37, .75, 1.16, 1.71, 2.7, 4.0, 6.5, 9.1, 12.6])
P16 = np.array([.17, .27, .53, .85, 1.24, 1.9, 3.0, 4.5, 6.5, 10.0])
P84 = np.array([.59, .64, 1.15, 1.87, 2.61, 3.9, 6.4, 9.4, 12.8, 17.4])
MS = MED**2*np.exp(2*(np.log(P84/P16)/2)**2)            # mean square error
ms = lambda m: np.exp(np.interp(m, MAG, np.log(MS)))
PAIRS = [(12, 25), (16, 21), (19, 37)]
A = {400: 1.54, 800: 1.83}                              # toy model, km/s/Myr
U = 1.0227e-3
print('mag | median | rms | sigma^2 up: 12, 25 km/s | false difference by pair, % of a')
for m in (10, 11, 12, 12.5, 13, 13.5, 14, 14.5, 15, 15.5):
    e2 = ms(m)
    print(f'{m:4} | {np.interp(m, MAG, MED):5.2f} | {e2**.5:5.2f} | {100*e2/144:5.1f} {100*e2/625:5.1f} | '
          + ' '.join(f'{100*e2*(1/p**2-1/q**2):5.2f}' for p, q in PAIRS))
fine = np.linspace(10, 15.5, 5501)
print('\nfaintest magnitude for a false difference below 0.8% / 0.4% / 0.1% of a')
for left, name in ((1, 'uncorrected'), (.1, 'errors squared corrected to 10%')):
    for p, q in PAIRS:
        d = 100*left*ms(fine)*(1/p**2-1/q**2)
        print(f'  {name}, {p} and {q}: ' + ' '.join(f'{fine[d < t].max():.1f}' if (d < t).any() else '<10' for t in (.8, .4, .1)))
print('\nerror in one population, straight up, by absolute G_RVS magnitude M (% of a)')
for M in (-0.4, 2.5, 4.0):
    for z in (400., 800.):
        m = M+5*np.log10(z/10); a = A[int(z)]/U         # (km/s)^2/kpc
        g = (ms(M+5*np.log10((z+20)/10))-ms(M+5*np.log10((z-20)/10)))/.04 if m > 10.2 else 0
        print(f'  M={M} z={z:.0f} pc, mag {m:.1f}: ' + ', '.join(
            f'{s} km/s {100*(ms(m)/s**2-g/a):+.2f}' for s in (12, 25)) + ('  (brighter than table)' if m < 10 else ''))
