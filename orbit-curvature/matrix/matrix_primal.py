"""Lower side: best mu found for the pointwise criterion with matrix weights. Usage: matrix_primal.py n g2 deg [cls=R|Rp] [local=k] [rails=0|1|2] [N=..] [parity=0|1]"""
import os; os.environ.setdefault('OMP_NUM_THREADS','4')
import sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import time,numpy as np; from matlib import *
t0=time.time(); n=int(sys.argv[1]); g2=float(sys.argv[2]); deg=int(sys.argv[3]); arg=dict(a.split('=') for a in sys.argv[4:]); cls=arg.get('cls','R'); rng=np.random.default_rng(5+n)
xc=4/g2**2 if g2<1e3 else 0.; r=Row(n,reach=int(arg.get('reach',9)),cross13=int(arg.get('c13',1))>0); vac=None
if xc: vac=Vacuum(r,rng,{1:18,2:11,3:6}[n],{1:1500,2:2600,3:2200}[n]).solve(xc)
par=int(arg.get('parity',int(xc==0)))>0; T=terms(r,deg,local=int(arg['local']) if 'local' in arg else None,parity=par); rails=int(arg.get('rails',2 if n==2 else 1)); N=int(arg.get('N',{1:800,2:1500,3:700}.get(n,350))); Np=N+int(arg.get('pool',{1:1000,2:4000,3:1200}.get(n,250)))
def data(N):
    G=r.geometry(r.fields(rng,N)); f=vac.F(G) if vac else (0,np.zeros((N,r.h)),0*G['V']); B,Z=features(r,G,T,rails,float(arg.get('soft',.15))); return G['V']+f[2],B,Z,f[1]
po=data(Np); idx=np.arange(N); c=None
for k in range(int(arg.get('rounds',3))):
    c,mu=primal(*[a[idx] for a in po],c=c,cls=cls,tol=float(arg.get('tol',1e-2)),verbose='v' in arg,rid=float(arg.get('rid',1e-10))); lo=np.linalg.eigvalsh(crit(*po,c,cls))[:,0]; new=np.setdiff1d(np.where(lo<lo[idx].min()-.003)[0],idx)
    if len(new)==0 or time.time()-t0>float(arg.get('tmax',45)): break
    idx=np.concatenate([idx,new[np.argsort(lo[new])[:int(arg.get('add',300))]]])
del po; te=data(int(arg.get('test',{1:2000,2:4000,3:1200}.get(n,300)))); e=np.linalg.eigvalsh(crit(*te,c,cls))[:,0]; bad=np.linalg.eigvalsh(crit(*te,c,cls,sgn=1))[:,0]
print(f'n={n} g^2={g2:g} class {cls} deg {deg} local {arg.get("local","-")} params {len(c)} rails {rails} | no weights {np.linalg.eigvalsh(te[0]).min():.3f} | mu fit {mu:.3f} pool {lo.min():.3f} untouched {e.min():.3f} (1e-3: {np.quantile(e,.001):.3f}) [{time.time()-t0:.0f}s]',flush=True)
if 'save' in arg: np.save(arg['save'],c)
