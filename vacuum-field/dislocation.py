# phi(link flip), its stability on the ridge, and phi_R = min phi on {U_p=-1}. Uses agmon.py.
import numpy as np, sys
sys.path.insert(0,'.')
from agmon import *
def rep(name,q,phi,n,q0): print(f"{name}: phi energy form {phi:.4f}, length {length(q):.4f}, straight {length(q0):.4f}, V(end) {action(q[-1:])[0][0]:.3f}, it {n}",flush=True)
for L,K,it in ((2,16,300),(3,16,400),(3,32,500),(4,16,250)):
    a=np.zeros((L,)*3+(3,)); a[0,0,0,0]=np.pi; q0=straight(a,K); q,phi,n=solve(q0,q0[-1:],it=it,n0=0.05)
    rep(f"link flip L={L} K={K}",q,phi,n,q0)
    if L==3 and K==16:
        w=np.zeros(q.shape[1:-1]+(3,)); d=qm(q[-1],cj(q[-2])); w=d[...,1:]; nrm=np.sqrt((w**2).sum()); e0=q[-1].copy()
        nhat=(w[0,0,0,0]/np.linalg.norm(w[0,0,0,0])); wl=(w@nhat)/nrm; print("   ridge weights: flipped link %.3f, largest others %s, non-abelian part %.1e"%(wl[0,0,0,0],np.round(np.sort(abs(wl).ravel())[-7:-1],3),np.linalg.norm(w-(w@nhat)[...,None]*nhat)/nrm))
        MU=200.
        BALL=[0.3]
        def ridge(e):   # stay on Y=0 and inside a ball of radius BALL around the flipped configuration (local test)
            r=qm(e[0],cj(e0)); Y=(wl[...,None]*r[...,1:]).sum(axis=(0,1,2,3)); g4=np.zeros_like(r); g4[...,1:]=2*MU*wl[...,None]*Y; D=e[0]-e0; d2=(D**2).sum(); ex=max(d2-BALL[0]**2,0)
            return MU*(Y@Y)+MU*ex**2,qm(g4,e0)[None]+(4*MU*ex*D)[None]
        rg=np.random.default_rng(3); q,phi,n=solve(q,q[-1:],it=600); print(f"   reference phi {phi:.4f}")
        for eps,BALL[0] in ((0.02,0.2),(0.02,0.4),(0.05,0.8)):
            p=q.copy(); t=np.linspace(0,1,K+1).reshape(-1,1,1,1,1,1); p=p+eps*t*rg.normal(size=(1,)+q.shape[1:]); p/=np.linalg.norm(p,axis=-1,keepdims=True)
            q2,ph,n2=solve(p,None,free_end=ridge,it=700)
            print(f"   end free on the ridge, ball {BALL[0]}, distance used {np.sqrt(((q2[-1]-e0)**2).sum()):.3f}: phi {ph:.4f} (penalty {ridge(q2[-1:])[0]:.1e}), V(end) {action(q2[-1:])[0][0]:.3f}",flush=True)
MU2=400.
def onp(e):  # 1+Re U_p for plaquette (0;0,1)
    a,b,c,d=e[0,0,0,0,0],e[0,1%e.shape[1],0,0,1],e[0,0,1%e.shape[1],0,0],e[0,0,0,0,1]
    ab=qm(a,b); dc=qm(d,c); P=1+(ab*dc).sum(); g=np.zeros_like(e)
    g[0,0,0,0,0]+=qm(dc,cj(b)); g[0,1,0,0,1]+=qm(cj(a),dc); g[0,0,1,0,0]+=qm(cj(d),ab); g[0,0,0,0,1]+=qm(ab,cj(c)); return MU2*P,MU2*g
for L,K,it in ((2,16,300),(3,16,400),(3,32,500),(4,16,300)):
    for seed in ('one link','spread'):
        a=np.zeros((L,)*3+(3,))
        if seed=='one link': a[0,0,0,0]=np.pi
        else: a[0,0,0,0]=np.pi/4; a[1,0,0,1]=np.pi/4; a[0,1,0,0]=-np.pi/4; a[0,0,0,1]=-np.pi/4
        q0=straight(a,K); q,phi,n=solve(q0,None,free_end=onp,it=it,n0=0.05); P=onp(q[-1:])[0]/MU2
        rep(f"U_p=-1 L={L} K={K} start {seed} (1+cos={P:.1e})",q,phi,n,q0)
