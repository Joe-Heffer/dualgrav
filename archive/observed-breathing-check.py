"""How large are steady-state errors when breathing is as weak as observed?

One vertical dimension, self-gravitating. The disc is the 12 + 25 km/s disc of
north-south-averaging-checks.py. Other dispersions are massless tracers in it.
All populations get the same breathing kick, amp*tanh(z/500 pc) km/s.
For each time window this prints, for each dispersion, the RMS error of the
steady-state estimate (weighted least squares, averaged over both sides) and the RMS breathing
gradient (V_north - V_south)/(2 z) that an observer would measure at height z.
Pairs: 12/25 (original), 16/21 (young/old by age), 19/37 (thin/thick by chemistry).
Run: python observed-breathing-check.py    (needs numpy and gcc; about 9 min)
The 0 km/s case gives the noise floor, up to about 0.6% at 12 km/s.
"""
import ctypes, os, subprocess, tempfile
import numpy as np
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
DISC = (12., 25.); TRACE = np.array([12., 16., 19., 21., 25., 37.])
PAIRS = [(12, 25), (16, 21), (19, 37)]
V = np.linspace(-240, 240, 1201); DZ = 2.0; DT = 0.5; NSTEP = 2000; EVERY = 16
WIN = [(0, 100), (100, 300), (300, 600), (600, 1000)]
OUT = np.arange(EVERY, NSTEP+1, EVERY); T = OUT*DT
rms = lambda x: np.sqrt(np.mean(np.square(x)))
g = np.linspace(-6000, 6000, 6001); dg = g[1]-g[0]
kick = lambda z, a: a*C*np.tanh(z/500)

def equilibrium():
    p = 2*np.pi*G*SURF*H*np.log(np.cosh(g/H)) + 2*np.pi*G*RHO*g*g
    for _ in range(300):
        r = sum(SURF/2*q/(q.sum()*dg) for q in (np.exp(-p/(s*C)**2) for s in DISC))
        a = -2*np.pi*G*(2*(np.cumsum(r)-r/2)*dg-SURF) - 4*np.pi*G*RHO*g
        n = -np.cumsum(a)*dg; n -= n[len(g)//2]
        p = .5*p+.25*(n+n[::-1])
    return p

def evolve(p, amp, N=500_000):
    rng = np.random.default_rng(2); zz, vv = [], []
    for s in DISC:
        q = np.exp(-p/(s*C)**2); c = np.cumsum(q); c /= c[-1]
        z = np.interp((np.arange(N//2)+.5)/(N//2), c, g); v = rng.normal(0, s*C, N//2)
        zz += [z, -z]; vv += [v, -v]
    z = np.concatenate(zz); v = np.concatenate(vv); v += kick(z, amp); A = []
    def field(z):
        x = np.clip((z-g[0])/dg, 0, len(g)-1.001); i = x.astype(np.int64); w = x-i
        h = np.bincount(i, 1-w, len(g))+np.bincount(i+1, w, len(g))
        A.append(-2*np.pi*G*(2*(np.cumsum(h)-h/2)*SURF/len(z)-SURF)-4*np.pi*G*RHO*g)
        return A[-1]
    a = field(z); go = lambda k, d: LIB.push(ptr(z), ptr(v), L(len(z)), ptr(a), D(g[0]), D(dg), L(len(g)), D(k), D(d))
    for _ in range(NSTEP):
        go(DT/2, DT); a = field(z); go(DT/2, 0)
    return np.array(A)

def measure(A, p, amp, z0):
    off = np.array([z0-DZ, z0, z0+DZ, -z0-DZ, -z0, -z0+DZ])
    Z = (off[None, :, None]*np.ones((len(OUT), 1, len(V)))).copy(); W = Z*0+V*C
    for j, n in enumerate(OUT):
        LIB.back(ptr(Z[j]), ptr(W[j]), L(Z[j].size), ptr(A), L(int(n)), D(g[0]), D(dg), L(len(g)), D(DT))
    E = (W-kick(Z, amp))**2/2+np.interp(Z, g, p)
    true = np.array([[np.interp(o, g, A[n]) for o in (z0, -z0)] for n in OUT]); err, grad = [], []
    for s in TRACE:
        f = np.exp(-E/(s*C)**2).reshape(len(OUT), 2, 3, -1); f /= f.max(); m = f[:, :, 1]
        fv = np.gradient(m, V*C, axis=-1); fl = V*C*(f[:, :, 2]-f[:, :, 0])/(2*DZ)
        w = 1/np.maximum(m, 1e-12*m.max())
        e = (-(w*fl*fv).sum(-1)/(w*fv**2).sum(-1)-true)/C
        u = (m*V).sum(-1)/m.sum(-1)
        err.append((e[:, 0]-e[:, 1])/2); grad.append((u[:, 0]-u[:, 1])/2/(z0/1000))
    return np.array(err), np.array(grad), np.abs(true[:, 0]).mean()/C

p = equilibrium(); ix = {int(s): i for i, s in enumerate(TRACE)}
for amp in (0, 1, 2):
    A = evolve(p, amp)
    for z0 in (400, 800):
        e, u, a = measure(A, p, amp, z0)
        print(f'\nkick {amp} km/s, z = {z0} pc, true a = {a:.2f}. errors in % of a; gradients km/s/kpc', flush=True)
        for lo, hi in WIN:
            t = (T > lo) & (T <= hi)
            print(f'{lo}-{hi}: err ' + ' '.join(f'{int(s)}:{100*rms(e[i,t])/a:.1f}' for i, s in enumerate(TRACE))
                  + ' | grad ' + ' '.join(f'{int(s)}:{rms(u[i,t]):.2f}' for i, s in enumerate(TRACE))
                  + ' | diff ' + ' '.join(f'{x}/{y}:{100*rms(e[ix[x],t]-e[ix[y],t])/a:.1f} (grad {rms(u[ix[x],t]-u[ix[y],t]):.2f})' for x, y in PAIRS))
