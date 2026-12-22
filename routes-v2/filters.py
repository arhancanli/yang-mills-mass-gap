"""Quick filters for ROUTES2.md. Floating point, evidence only. python -I filters.py   (about 1 minute)
F1  Migdal-Kadanoff recursion in d = 4, factor 2, for SU(2) and U(1).
F2  Gauge-Higgs background V* with every plaquette -1: is the classical minimiser over U central?
F3  Coalescence from complete ignorance of one link in a shared-randomness heat bath.
F4  Sign of u(n)-u(2n) for the O(N) model at N = infinity on n x n tori (saddle-point equation)."""
import numpy as np
from scipy.special import iv
from scipy.optimize import brentq
np.seterr(all='ignore')
print("F1 Migdal-Kadanoff, d=4: raise to the power 4 (moved plaquettes), then coefficients to the power 4 (tiling)")
th=(np.arange(4000)+0.5)*np.pi/4000
def mk(group,b,steps=2000):
    J=60
    if group=='SU2':
        X=np.array([np.sin((n+1)*th)/np.sin(th) for n in range(J)]); w=2/np.pi*np.sin(th)**2*(np.pi/4000); d=np.arange(1,J+1)
        coef=lambda f:(X*(f*w)).sum(1)/d; syn=lambda c:(d[:,None]*c[:,None]*X).sum(0); s=np.cos(th)
    else:
        X=np.array([np.cos(n*th) for n in range(J)]); w=np.full(4000,1/4000.); d=np.where(np.arange(J)==0,1,2)
        coef=lambda f:(X*(f*w)).sum(1); syn=lambda c:(d[:,None]*c[:,None]*X).sum(0); s=np.cos(th)
    f=np.exp(b*(s-1)); out=[]
    for k in range(steps):
        g=np.maximum(f,0)**4; g/=g.max(); c=coef(g); c=(c/c[0])**4; out.append(c[1]); f=syn(c); f/=f.max()
        if c[1]<0.05: return k+1,out
    return None,out
for G,bs in (('SU2',(1,2.3,3,4,6)),('U1',(0.8,1.2,1.5,2.0))):
    for b in bs:
        k,o=mk(G,b); print(f"  {G} b={b}: c_1 < 0.05 after {k} steps; c_1 at steps 1,2,5: {[round(float(x),4) for x in o[:2]+o[4:5]]}")
def fmk(b):
    J=60; X=np.array([np.sin((n+1)*th)/np.sin(th) for n in range(J)]); w=2/np.pi*np.sin(th)**2*(np.pi/4000); d=np.arange(1,J+1); f=np.exp(b*np.cos(th)); tot=0
    for k in range(1,14):
        g=f**4; c=(X*(g*w)).sum(1)/d; tot+=6/16**k*4*np.log(c[0]); c=(c/c[0])**4; f=np.maximum((d[:,None]*c[:,None]*X).sum(0),0)
    return tot
print("  F1b SU(2), b=2.3: upper bound for (log Z)/site %.3f ; true value <= 6 b u(b) = %.3f with u = 0.6023 (Monte Carlo, 8^4). Loss per site at least %.2f"%(fmk(2.3),6*2.3*0.6023,fmk(2.3)-6*2.3*0.6023))
print("  (U(1) has a massless phase for b above about 1.01, quoted; a flow to zero there would be a false signal; none is seen in 2000 steps, Ito proves it, quoted)")
print("F2 minimise  b*sum s(U'_p) - kappa*sum s(U'_l)  on the periodic 2^4 cell, b=1 (U = V* U')")
rng=np.random.default_rng(1)
def mul(a,b):
    r=np.empty(np.broadcast(a,b).shape); r[...,0]=a[...,0]*b[...,0]-(a[...,1:]*b[...,1:]).sum(-1)
    r[...,1:]=a[...,:1]*b[...,1:]+b[...,:1]*a[...,1:]+np.cross(a[...,1:],b[...,1:]); return r
cj=lambda a:a*np.array([1,-1,-1,-1.])
sh=lambda A,m,s:np.roll(A,s,axis=m)
def staple(U,d):
    t=np.zeros(U.shape[1:])
    for n in range(4):
        if n==d: continue
        t+=mul(mul(sh(U[n],d,-1),cj(sh(U[d],n,-1))),cj(U[n]))
        t+=mul(mul(cj(sh(sh(U[n],d,-1),n,1)),cj(sh(U[d],n,1))),sh(U[n],n,1))
    return t
def energy(U,k):
    e=0
    for m in range(4):
        for n in range(m+1,4): e+=mul(mul(U[m],sh(U[n],m,-1)),cj(mul(U[n],sh(U[m],n,-1))))[...,0].sum()
    return e-k*U[...,0].sum()
par=np.indices((2,)*4).sum(0)%2
for k in (1,3,6,9,12,17):
    best=None
    for tr in range(4):
        U=rng.normal(size=(4,2,2,2,2,4)); U/=np.linalg.norm(U,axis=-1,keepdims=True)
        for it in range(150):
            for d in range(4):
                for p in (0,1):
                    h=-cj(staple(U,d)); h[...,0]+=k; h=h+0.7*(6+k)*0.3*U[d]; h/=np.linalg.norm(h,axis=-1,keepdims=True)
                    U[d]=np.where((par==p)[...,None],h,U[d])
        e=energy(U,k)
        if best is None or e<best[0]-1e-9: best=(e,U.copy())
    e,U=best; v=U[...,1:].reshape(-1,3); sv=np.linalg.svd(v,compute_uv=False)
    pl=np.mean([mul(mul(U[m],sh(U[n],m,-1)),cj(mul(U[n],sh(U[m],n,-1))))[...,0].mean() for m in range(4) for n in range(m+1,4)])
    print(f"  kappa/b={k}: E/site={e/16:.4f}  mean s(U'_p)={pl:.3f}  size of the non-central part (3 singular values)/sqrt(64)={np.round(sv/8,3)}")
print("F3 P(link coalesces | staples unknown) = exp(-6b)/w(6b), w(x)=2 I_1(x)/x")
for b in (0.01,0.05,0.1,0.3,0.77,1.3,2.2): print(f"  b={b}: {np.exp(-6*b)*3*b/iv(1,6*b):.3e}")
print("F4 N = infinity: b = G_n(0;m^2), u_n = 1 - (1/b - m_n^2)/4 ; D'/N = 4*(2 n^2 u_n) - 2(2n)^2 u_2n = 2 n^2 (m_n^2 - m_2n^2)")
def G(n,m2):
    k=2-2*np.cos(2*np.pi*np.arange(n)/n); return np.mean(1/(k[:,None]+k[None,:]+m2))
mn=1e9
for n in (2,3,4,8,16,32,64):
    row=[]
    for b in (0.05,0.1,0.2,0.3,0.5,0.8,1.5,3,10):
        a=[np.exp(brentq(lambda y:G(L,np.exp(y))-b,-40,8,xtol=1e-14,rtol=1e-14)) for L in (n,2*n)]; row.append(2*n*n*(a[0]-a[1])); mn=min(mn,row[-1])
    print("  n=%d:"%n," ".join("%.3g"%x for x in row))
print("  smallest value %.2e (rounding noise about 1e-10)"%mn)
