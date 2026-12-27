import numpy as np
# units: pc, Myr, km/s->pc/Myr 1.0227. fixed external potential: sech2 disc + constant-density halo
c=1.0227; G=4.30091e-3*c*c # pc^3/Msun/Myr^2
S,h,rd=53.,250.,0.0084
acc=lambda z:-2*np.pi*G*S*np.tanh(z/h)-4*np.pi*G*rd*z
phi=lambda z:2*np.pi*G*S*h*np.log(np.cosh(z/h))+2*np.pi*G*rd*z*z
rng=np.random.default_rng(1);N=4_000_000
g=np.linspace(-6000,6000,24001)
def pop(sig):
    s=sig*c;p=np.exp(-phi(g)/s**2);C=np.cumsum(p);C/=C[-1]
    return np.interp(rng.random(N),C,g),rng.normal(0,s,N)
bins=[(-900,-700),(-500,-300),(-100,100),(300,500),(700,900)]
def u(z,v):return np.array([v[(z>a)&(z<b)].mean() for a,b in bins])
def run(sigs,kick):
  out=[]
  for s in sigs:
    z,v=pop(s)
    if kick=='uniform': v+=5*c
    if kick=='breathing': v+=5*c*np.tanh(z/500)
    dt=.5;U=[];
    for i in range(1201):
      if i%4==0:U.append(u(z,v))
      v+=acc(z)*dt/2;z+=v*dt;v+=acc(z)*dt/2
    U=np.array(U);out.append(-(U[2:]-U[:-2])/4) # delta, pc/Myr^2
  return np.array(out)
a=np.array([acc(np.mean(b)) for b in bins])
print('true a (km/s/Myr)',a/c,'DM part',4*np.pi*G*rd*np.array([-800,-400,0,400,800])/c)
for k in ['none','uniform','breathing']:
  d=run([12,25],k)/c
  T=np.arange(1,d.shape[1]+1)*2
  print('\n',k)
  for lo,hi in [(0,100),(100,300),(300,600)]:
    m=(T>=lo)&(T<hi)
    for j in (2,3,4):
      A,B=d[0,m,j],d[1,m,j]
      print(lo,hi,'z',np.mean(bins[j]),'rmsA %.3f rmsB %.3f rmsDiff %.3f corr(A,B) %.2f corr(diff,A) %.2f slope A/diff %.2f'%(A.std(),B.std(),(A-B).std(),np.corrcoef(A,B)[0,1],np.corrcoef(A-B,A)[0,1],np.polyfit(A-B,A,1)[0]))
