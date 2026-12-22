"""Upper side: trial forms Lambda = Y C Y^T + gamma P_h bound mu for EVERY matrix weight (class R) or every gradient-aware one (class Rp).
Usage: matrix_dual.py n g2 deg [cls=R|Rp] [N=..] [p=quadrature order, n=2] [it=..] [proj=0|1] [c13=0|1]. n = 2: quadrature; n > 2: fitted on one Haar sample, evaluated on a fresh one."""
import os; os.environ.setdefault('OMP_NUM_THREADS','4')
import sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import time,numpy as np; from matlib import *
t0=time.time(); n=int(sys.argv[1]); g2=float(sys.argv[2]); deg=int(sys.argv[3]); arg=dict(a.split('=') for a in sys.argv[4:]); cls=arg.get('cls','R'); rng=np.random.default_rng(50+n)
xc=4/g2**2 if g2<1e3 else 0.; r=Row(n,reach=int(arg.get('reach',9)),cross13=int(arg.get('c13',1))>0); vac=Vacuum(r,rng,{2:11,3:6}[n],{2:2600,3:2200}[n]).solve(xc) if xc else None; proj=int(arg.get('proj',int(n>2)))>0
def mk(U,w,deg=deg):
    G=r.geometry(U)
    if vac: F,gF,HF=vac.F(G); w=w*np.exp(-(F-F.min())); w/=w.sum(); return Dual(r,G,G['V']+HF,gF,w,deg,cls)
    return Dual(r,G,G['V'],None,w,deg,cls)
if n==2: D=mk(*r.quad2(int(arg.get('p',11)))); D2=lambda:[mk(*r.quad2(int(arg.get('p2',16))))]
else:
    N=int(arg.get('N',2500)); D=mk(r.haar(rng,N),np.ones(N)/N); D2=lambda:[mk(r.haar(rng,N),np.ones(N)/N) for _ in range(int(arg.get('tests',5)))]
v0=D.value(np.eye(D.K)); v,C,gam=D.minimise(rng,it=int(arg.get('it',150)),proj=proj,parity=not xc); t=np.array([d.value(C,gam=gam) for d in D2()])
print(f'n={n} g^2={g2:g} class {cls} trial degree {deg} K {D.K} gamma {gam:.3f} | start {v0:.3f} | upper bound fit {v:.4f}, fresh {t.mean():.4f}'+(f' +- {t.std()/np.sqrt(len(t)-1):.4f}' if len(t)>1 else ' (finer quadrature)')+f' [{time.time()-t0:.0f}s]',flush=True)
