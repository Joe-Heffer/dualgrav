"""Does averaging the two sides of the plane remove disequilibrium error?

Companion to dual-species-diagnostic-checks.py (same units, kicks, estimator).
Part A: fixed potential. Part B: self-gravitating disc in a uniform-density halo.
The disc in B has equal surface densities of 12 and 25 km/s stars, all kicked.
B uses particles only to find the potential; f is then traced back exactly.
Errors are RMS in km/s/Myr. "avg" is [error(+z) - error(-z)]/2.
gain = in-sample fractional RMS reduction in the averaged hot error from the
best single multiple of the averaged cold-hot difference (an optimistic limit).
Run: python north-south-averaging-checks.py     (needs numpy and gcc; about 20 min)
"""
import ctypes, os, subprocess, tempfile
import numpy as np
# Compiled loops: leapfrog step for particles, and tracing a grid backwards.
SRC = r'''
#include <math.h>
static inline double f(const double*a,double x,double g0,double dg,long n){
  double q=(x-g0)/dg; long i=(long)q; if(i<0)i=0; if(i>n-2)i=n-2;
  double w=q-i; return a[i]*(1-w)+a[i+1]*w;}
void push(double*z,double*v,long N,const double*a,double g0,double dg,long n,double dtk,double dtd){
  for(long i=0;i<N;i++){v[i]+=f(a,z[i],g0,dg,n)*dtk; z[i]+=v[i]*dtd;}}
void back(double*z,double*w,long N,const double*A,long s,double g0,double dg,long n,double dt){
  for(long i=0;i<N;i++){double x=z[i],u=w[i];
    for(long k=s;k>0;k--){u-=f(A+k*n,x,g0,dg,n)*dt/2; x-=u*dt; u-=f(A+(k-1)*n,x,g0,dg,n)*dt/2;}
    z[i]=x; w[i]=u;}}
'''
_d = tempfile.mkdtemp(); open(_d+'/k.c', 'w').write(SRC)
subprocess.run(['gcc', '-O3', '-march=native', '-shared', '-fPIC', '-o', _d+'/k.so', _d+'/k.c', '-lm'], check=True)
LIB = ctypes.CDLL(_d+'/k.so'); P = ctypes.POINTER(ctypes.c_double)
ptr = lambda x: x.ctypes.data_as(P); L = ctypes.c_long; D = ctypes.c_double
C = 1.0227; G = 4.30091e-3*C**2
SURF, H, RHO = 53.0, 250.0, 0.0084
V = np.linspace(-240, 240, 1201); DZ = 2.0; DT = 0.5; NSTEP = 1200; EVERY = 8
WIN = [(0, 100), (100, 300), (300, 600)]
OUT = np.arange(EVERY, NSTEP+1, EVERY); T = OUT*DT
SIG = (12., 25.)
rms = lambda x: np.sqrt(np.mean(np.square(x)))
g = np.linspace(-4000, 4000, 4001); dg = g[1]-g[0]

def kick(z, k):
    amp, kind = k
    u = {'uniform': 1+0*z, 'breathing': np.tanh(z/500),
         'mixed': .5+.5*np.tanh(z/500), 'none': 0*z}[kind]
    return amp*C*u

def fixed_field():
    a = -2*np.pi*G*SURF*np.tanh(g/H) - 4*np.pi*G*RHO*g
    p = 2*np.pi*G*SURF*H*np.log(np.cosh(g/H)) + 2*np.pi*G*RHO*g*g
    return a, p

def equilibrium():
    p = fixed_field()[1]
    for _ in range(300):
        r = sum(SURF/2*q/(q.sum()*dg) for q in (np.exp(-p/(s*C)**2) for s in SIG))
        cum = (np.cumsum(r)-r/2)*dg
        a = -2*np.pi*G*(2*cum-SURF) - 4*np.pi*G*RHO*g
        n = -np.cumsum(a)*dg; n -= n[len(g)//2]
        n = .5*(n+n[::-1]); p = .5*p+.5*n
    return p

def evolve(p, k, N=1_000_000):
    """Self-consistent field at every step, and the disc's median height."""
    rng = np.random.default_rng(2); zz, vv = [], []
    for s in SIG:                # mirrored pairs, so no net offset at the start
        q = np.exp(-p/(s*C)**2); c = np.cumsum(q); c /= c[-1]
        z = np.interp((np.arange(N//2)+.5)/(N//2), c, g)
        v = rng.normal(0, s*C, N//2)
        zz += [z, -z]; vv += [v, -v]
    z = np.concatenate(zz); v = np.concatenate(vv); v += kick(z, k)
    A, M = [], []
    def field(z):
        x = np.clip((z-g[0])/dg, 0, len(g)-1.001); i = x.astype(np.int64); w = x-i
        h = np.bincount(i, 1-w, len(g))+np.bincount(i+1, w, len(g))
        cum = (np.cumsum(h)-h/2)*SURF/len(z)
        A.append(-2*np.pi*G*(2*cum-SURF)-4*np.pi*G*RHO*g)
        M.append(np.interp(SURF/2, cum, g)); return A[-1]
    a = field(z)
    for _ in range(NSTEP):
        LIB.push(ptr(z), ptr(v), L(len(z)), ptr(a), D(g[0]), D(dg), L(len(g)), D(DT/2), D(DT))
        a = field(z)
        LIB.push(ptr(z), ptr(v), L(len(z)), ptr(a), D(g[0]), D(dg), L(len(g)), D(DT/2), D(0))
    return np.array(A), np.array(M)

def errors(A, p, k, z0, mid):
    """Error at mid+z0 and mid-z0: [sigma, time, side]."""
    off = np.array([z0-DZ, z0, z0+DZ, -z0-DZ, -z0, -z0+DZ])
    Z = ((mid[OUT][:, None]+off)[..., None]*np.ones(len(V))).copy(); W = Z*0+V
    A = np.ascontiguousarray(A)
    for j, n in enumerate(OUT):
        LIB.back(ptr(Z[j]), ptr(W[j]), L(Z[j].size), ptr(A), L(int(n)), D(g[0]), D(dg), L(len(g)), D(DT))
    E = (W-kick(Z, k))**2/2+np.interp(Z, g, p)
    true = np.array([[np.interp(m+o, g, A[n]) for o in (z0, -z0)] for m, n in zip(mid[OUT], OUT)])
    res, ab = [], []
    for s in SIG:
        f = np.exp(-E/(s*C)**2).reshape(len(OUT), 2, 3, -1); f /= f.max()
        m = f[:, :, 1]; fv = np.gradient(m, V, axis=-1); fl = V*(f[:, :, 2]-f[:, :, 0])/(2*DZ)
        w = 1/np.maximum(m, 1e-12*m.max())
        res.append((-(w*fl*fv).sum(-1)/(w*fv**2).sum(-1)-true)/C)
        q = -fl/np.where(np.abs(fv) < 1e-300, 1e-300, fv); o = np.argsort(q, -1)
        cw = np.cumsum(np.take_along_axis(m*np.abs(fv), o, -1), -1)
        i = (cw < cw[..., -1:]/2).sum(-1)[..., None]
        ab.append((np.take_along_axis(np.take_along_axis(q, o, -1), i, -1)[..., 0]-true)/C)
    return np.array(res), np.array(ab)

def report(name, both):
    e, ab = both
    print('\n'+name)
    odd = (e[..., 0]-e[..., 1])/2
    for lo, hi in WIN:
        t = (T >= lo) & (T < hi); c, h = odd[:, t]; d = c-h
        b = (d*h).sum()/(d*d).sum() if rms(d) > 1e-4 else 0
        print(f'{lo}-{hi}: north cold {rms(e[0,t,0]):.3f} hot {rms(e[1,t,0]):.3f}'
              f' diff {rms(e[0,t,0]-e[1,t,0]):.3f} | south hot {rms(e[1,t,1]):.3f}'
              f' | avg cold {rms(c):.3f} hot {rms(h):.3f} diff {rms(d):.3f}'
              f' | absolute loss: hot north {rms(ab[1,t,0]):.3f} avg {rms((ab[1,t,0]-ab[1,t,1])/2):.3f}'
              f' | gain {100*(1-rms(h-b*d)/max(rms(h),1e-9)):.0f}%')

if __name__ == '__main__':
    a, p = fixed_field(); A = np.broadcast_to(a, (NSTEP+1, len(g))); zero = np.zeros(NSTEP+1)
    print('PART A: fixed potential')
    for k in [(5, 'uniform'), (2.5, 'uniform'), (5, 'breathing'), (5, 'mixed')]:
        for z0 in ((400, 800) if k[0] == 5 else (400,)):
            report(f'{k} z={z0}', errors(A, p, k, z0, zero))
    print('\nPART B: self-gravity'); p = equilibrium()
    for k in [(0, 'none'), (5, 'uniform'), (5, 'breathing'), (5, 'mixed')]:
        A, M = evolve(p, k); print('\nmid-plane range pc', M.min().round(1), M.max().round(1),
              'true a at 400 pc, start', round(np.interp(400, g, A[0])/C, 3))
        report(f'{k} z=400, about the moving mid-plane', errors(A, p, k, 400, M))
        if k[1] in ('uniform', 'mixed'):
            report(f'{k} z=400, about z=0', errors(A, p, k, 400, zero))
