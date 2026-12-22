# EVIDENCE ONLY (Haar Monte Carlo): compare the bounds of cert.py on the 2^3 torus with sampled values.
import numpy as np, sys
b=float(sys.argv[1]); N=int(sys.argv[2]); rng=np.random.default_rng(7)
def mul(p,q):
    a,A=p[...,0],p[...,1:]; c,C=q[...,0],q[...,1:]
    return np.concatenate([(a*c-(A*C).sum(-1))[...,None], a[...,None]*C+c[...,None]*A+np.cross(A,C)],-1)
def inv(p): return p*np.array([1,-1,-1,-1])
acc={}; n=0
def add(k,x): acc.setdefault(k,[0.,0.]); acc[k][0]+=x.sum(); acc[k][1]+=(x*x).sum()
from math import exp
from mpmath import besseli
c0=float(2*besseli(1,b)/b)
for it in range(N//50000):
    M=50000; U=rng.normal(size=(M,2,2,2,3,4)); U/=np.linalg.norm(U,axis=-1,keepdims=True)
    L=lambda x,m: U[:,x[0]%2,x[1]%2,x[2]%2,m]
    e=np.eye(3,dtype=int)
    def loop(steps,x=(0,0,0)):          # steps: (direction, +1/-1)
        x=np.array(x); g=None
        for m,s in steps:
            if s>0: h=L(x,m); x=x+e[m]
            else: x=x-e[m]; h=inv(L(x,m))
            g=h if g is None else mul(g,h)
        return 2*g[...,0]
    S=0
    for x in np.ndindex(2,2,2):
        for m in range(3):
            for k in range(m): S=S+loop([(m,1),(k,1),(m,-1),(k,-1)],x)
    W=np.exp(b/2*S)/c0**24; n+=M
    La=loop([(0,1),(0,1)]); Lb=loop([(0,1),(0,1)],(0,1,0)); Ld=loop([(0,1),(0,1)],(0,1,1)); Ly=loop([(1,1),(1,1)]); Lyd=loop([(1,1),(1,1)],(0,0,1))
    p=loop([(0,1),(1,1),(0,-1),(1,-1)])
    t=loop([(0,1),(1,1),(0,1),(1,-1)])                                  # 4-loop of flux (1,0,0)
    bent=loop([(0,1),(1,1),(0,-1),(2,1),(1,-1),(2,-1)]) ; petrie=loop([(0,1),(1,1),(2,1),(0,-1),(1,-1),(2,-1)])
    pair=t*loop([(0,1),(0,1)],(0,0,1)); fused=2/3**.5*(La*t-0.5*loop([(0,1),(1,1),(0,-1),(1,-1)],(1,0,0)))
    h0=mul(L((0,0,0),0),L((1,0,0),0)); m_=L((0,0,0),1); h1=mul(L((0,1,0),0),L((1,1,0),0)); hh=mul(mul(m_,h1),inv(m_))
    joined=4/3**.5*(h0[...,1:]*hh[...,1:]).sum(-1)
    for k,x in dict(Z3=1,plaq_half=p/2,W_a=La*Lb,W_d=La*Ld,chi2=La**2-1,YY=(S/2)**2,bent=bent,petrie=petrie,pair=pair,joined=joined,fused=fused,Win=La*t).items(): add(k,W*x)
    for k,x in dict(G=1,GL=La**2,Gp=p**2,Ga=(La*Lb)**2,Gd=(La*Ld)**2,Gc=(La*Ly)**2,Gcd=(La*Lyd)**2,GX=(La**2-1)**2).items(): add(k,W*W*x)
    for k,x in dict(norm_bent=bent**2,norm_joined=joined**2,norm_fused=fused**2,norm_pair=pair**2).items(): add(k,x)
for k,(s,q) in acc.items(): m=s/n; print('%-12s %.5f +- %.5f'%(k,m,((q/n-m*m)/n)**.5))
