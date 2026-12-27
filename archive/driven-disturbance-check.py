"""Noise-free check: continuing spiral-like forcing in the 1D dual-species toy.

Same potential as dual-species-toy-simulation.py, plus a vertical force
    -eps * 2 pi G SURF tanh(z/H) * ramp(t) * cos(w t + phase)
which mimics stars drifting through spiral arms (w = m |Omega - Omega_p|).
The force is identical for both populations unless a reduction factor is set.
f is found exactly by integrating orbits back to t=0, before the slow ramp.
Omitted: self-gravity, horizontal motion and gradients. Needs numpy only.
Errors in km/s/Myr, against the TOTAL instantaneous acceleration.
"""
import numpy as np
C = 1.0227; G = 4.30091e-3*C*C
SURF, H, RHO = 53., 250., .0084
DZ, DT, TEND, RAMP = 2., .5, 2000., 1000.
V = np.linspace(-240, 240, 1201)
PH = np.arange(24)*2*np.pi/24
ZS = np.array([400., 800.])
D = 2*np.pi*G*SURF
acc = lambda z: -D*np.tanh(z/H) - 4*np.pi*G*RHO*z
phi = lambda z: D*H*np.log(np.cosh(z/H)) + 2*np.pi*G*RHO*z*z
ramp = lambda t: np.sin(np.pi/2*np.clip(t/RAMP, 0, 1))**2


def initial_energy(period, eps, tend=TEND, dt=DT):
    """Energy before forcing, at [phase, height, (z-DZ, z, z+DZ), velocity]."""
    w0 = 2*np.pi/period
    p, z, _, v = np.meshgrid(PH, ZS, [0, 1, 2], V, indexing='ij')
    z = z + DZ*np.array([-1, 0, 1])[None, None, :, None]; v = v.copy()
    a = lambda z, t: acc(z) - eps*D*np.tanh(z/H)*ramp(t)*np.cos(w0*(t-tend)+p)
    t = tend
    for _ in range(int(tend/dt)):
        v -= a(z, t)*dt/2; z -= v*dt; t -= dt; v -= a(z, t)*dt/2
    return v*v/2 + phi(z)


def estimate(E, sigma, eps):
    f = np.exp(-(E - 0)/(sigma*C)**2)
    m = f[:, :, 1]; fv = np.gradient(m, V, axis=-1)
    fl = V*(f[:, :, 2]-f[:, :, 0])/(2*DZ)
    w = 1/np.maximum(m, 1e-12*m.max())
    true = acc(ZS)[None] - eps*D*np.tanh(ZS/H)[None]*np.cos(PH)[:, None]
    err = (-(w*fl*fv).sum(-1)/(w*fv**2).sum(-1) - true)/C
    u = (m*V).sum(-1)/m.sum(-1)/C
    with np.errstate(all='ignore'):
        point = -fl/fv/C
    return err, u, point


rms = lambda x: np.sqrt(np.mean(x**2, 0))
def report(label, c, h):
    d = c[0]-h[0]
    for i, z in enumerate(ZS):
        print(f'{label} z={z:.0f}: u amp cold {rms(c[1])[i]*2**.5:.2f} hot {rms(h[1])[i]*2**.5:.2f} km/s'
              f' | RMS err cold {rms(c[0])[i]:.3f} hot {rms(h[0])[i]:.3f} D {rms(d)[i]:.3f}'
              f' | corr cold,hot {np.corrcoef(c[0][:,i],h[0][:,i])[0,1]:+.2f}'
              f' D,hot {np.corrcoef(d[:,i],h[0][:,i])[0,1]:+.2f}')


if __name__ == '__main__':
    e = estimate(initial_energy(300, 0.), 25, 0.)[0]
    print('no forcing, largest error', abs(e).max())
    eps = .1
    print('spiral force amplitude at 400, 800 pc', eps*D*np.tanh(ZS/H)/C)
    for P in (100, 150, 200, 300, 600):
        E = initial_energy(P, eps)
        c, h = estimate(E, 12, eps), estimate(E, 25, eps)
        report(f'P={P}', c, h)
        k = (abs(V) > 5*C) & (abs(V) < 40*C)
        print('   largest pointwise cold-hot gap, median:', np.nanmedian(abs(c[2]-h[2])[..., k]))
        if P in (150, 300):
            report(f'P={P}, hot force halved', c, estimate(initial_energy(P, eps/2), 25, eps/2))
    for step in (.25,):
        E = initial_energy(300, eps, dt=step)
        report('P=300 dt/2', estimate(E, 12, eps), estimate(E, 25, eps))
    E = initial_energy(300, eps, tend=2600.)
    report('P=300 longer', estimate(E, 12, eps), estimate(E, 25, eps))
