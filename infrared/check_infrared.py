# Sanity checks for INFRARED.md (floating point, one program, not a proof).
import numpy as np, itertools, math
from math import log, exp
def scalar_levels(w,m):
    ks=[2*np.pi*np.arange(n)/n for n in w]
    g=np.meshgrid(*ks,indexing='ij')
    s=m*m+sum(4*np.sin(k/2)**2 for k in g)
    return (2*np.arcsinh(np.sqrt(s)/2)).ravel()
def h(a,w,m,copies=1): return copies*float(-np.log1p(-np.exp(-a*scalar_levels(w,m))).sum())
def p(a,w,m,c=1): return 2*h(a,w,m,c)-h(2*a,w,m,c)
print("A. 4D lattice scalar: P(L), p(L;(4L)^3)<=27P, h<=p, and gap(4L)*L <= log 90 + 27 P(L) when t(2L;(4L)^3)>=1/90")
bad=0;n=0;tight=0
for c in (1,3,10):
  for m in (0.02,0.05,0.1,0.2,0.4,0.8,1.5):
    for L in (2,4,8):
      P=p(L,(2*L,)*3,m,c); p4=p(L,(4*L,)*3,m,c); h4=h(L,(4*L,)*3,m,c)
      E=scalar_levels((4*L,)*3,m).min(); t2=math.expm1(h(2*L,(4*L,)*3,m,c))
      n+=1; ok=p4<=27*P*(1+1e-9) and h4<=p4*(1+1e-12)
      if t2>=1/90:
        ok=ok and E*L<=log(90)+27*P; tight=max(tight,E*L/(log(90)+27*P))
      bad+=(not ok)
print("  cases",n,"violations",bad,"largest ratio lhs/rhs",round(tight,4))
print("  exchange identity p(n;2v)=2p(n;v)-2p(v;n)+p(v;2n) residual:",
      max(abs(p(n_,(2*v,4,6),.3)-2*p(n_,(v,4,6),.3)+2*p(v,(n_,4,6),.3)-p(v,(2*n_,4,6),.3)) for n_ in(2,3,5) for v in(2,4,7)))
print("B. sheet model Z = sum_mu 2^{n_mu}: uniform gap log 2, P(L) grows")
def lz(*n):
    M=max(n); return M*log(2)+log(sum(2.0**(x-M) for x in n))
for L in (2,4,8,16,32,64):
    P=2*lz(L,2*L,2*L,2*L)-lz(2*L,2*L,2*L,2*L)
    print("  L",L,"P",round(P,3),"lower bound (eps L - log 90)/27 =",round((log(2)*L-log(90))/27,3), "2L log2+log(9/4) =",round(2*L*log(2)+log(9/4),3))
print("C. kernel: k(x)=x^5 K_1(x)/(4 pi^2) bounded; r^2 Delta_M(r) decreasing")
def K1(x):
    t=np.linspace(0,25,200001); y=np.exp(-x*np.cosh(t))*np.cosh(t); return float(((y[1:]+y[:-1])/2*np.diff(t)).sum())
xs=np.linspace(.05,20,400); K=np.array([K1(x) for x in xs])
k=xs**5*K/(4*np.pi**2); print("  sup k =",round(k.max(),4),"at x =",round(xs[k.argmax()],2),"; x K_1 decreasing:",bool((np.diff(xs*K)<0).all()))
print("  s^6 G_Theta(s) for d rho_0 = M^4 M^(-1+e) dM on (0,1), e=0.1:")
Ms=np.logspace(-9,0,3000); 
for s in (1e1,1e3,1e5,1e7):
    x=Ms*s; kk=np.interp(x,xs,k,left=0,right=0); lowmask=x<.05; kk[lowmask]=x[lowmask]**4/(4*np.pi**2)
    f=kk*Ms**(-1+.1); print("   s=%.0e  %.4e"%(s,((f[1:]+f[:-1])/2*np.diff(Ms)).sum()))
print("D. running minima of phi-M log: phi concave, phi(l_k)-phi(c l_k) <= M log(1/c)")
rng=np.random.default_rng(1); v=0; cnt=0
for trial in range(200):
    lam=np.logspace(0,12,2401); Es=10**(-rng.uniform(0,13,12)); w=Es**rng.uniform(.5,4,12)
    ph=-np.log(np.exp(-np.outer(lam,Es))@w); u=np.log(lam); M=5.0; F=ph-M*u
    mn=np.minimum.accumulate(F); idx=[i for i in range(1,len(F)) if F[i]<=mn[i]]
    for i in idx[::50]:
        cnt+=1; v+=bool((ph[i]-ph[:i]>M*(u[i]-u[:i])+1e-9).any())
print("  good points",cnt,"violations",v)
print("E. charge parity: (3/4)^4 =",.75**4,"; D_0=0.575 gives P(odd) >=",round((1-exp(.575-4*log(4/3)))/2,4), "; 4 log(4/3) =",round(4*log(4/3),4))
print("F. direct integral of free fields, masses 1+1/j: every phase has gap >= 1; number of phases unbounded (by construction)")
