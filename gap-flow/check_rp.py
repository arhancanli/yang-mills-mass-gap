# Exact enumeration: (1) Var_2n(S) >= 2^d Var_2n(S_block) (reflection positivity), d=2 Ising, 4x4 torus, block side 2;
# (2) link identity 3 E[x.N] = b E[|N|^2-(x.N)^2] on S^3.  Floating point.
import numpy as np, math
from scipy.special import ive
n=4; N=n*n; c=np.arange(2**N,dtype=np.uint32)
s=np.array([1-2*((c>>i)&1).astype(np.int8) for i in range(N)],dtype=np.int8).reshape(n,n,-1)
h=[[s[i,j]*s[i,(j+1)%n] for j in range(n)] for i in range(n)]; v=[[s[i,j]*s[(i+1)%n,j] for j in range(n)] for i in range(n)]
S=sum(h[i][j].astype(float)+v[i][j] for i in range(n) for j in range(n))
hs={0:.5,1:1.,2:.5}   # half weight for bonds lying in the reflection planes
half=sum(hs[i]*h[i][j].astype(float) for i in (0,1,2) for j in range(n))+sum(v[i][j].astype(float) for i in (0,1) for j in range(n))
blk=sum(hs[i]*h[i][j].astype(float) for i in (0,1,2) for j in (0,1))+sum(hs[j]*v[i][j].astype(float) for i in (0,1) for j in (0,1,2))
var=lambda f,p: float(p@(f*f)-(p@f)**2)
for K in (.1,.3,.4407,.6,1.):
    p=np.exp(K*(S-S.max())); p/=p.sum(); a,b,d=var(S,p),var(half,p),var(blk,p)
    print("K=%.3f Var(S)=%.4f  2Var(half)=%.4f  4Var(block)=%.4f  ordered: %s"%(K,a,2*b,4*d,a>=2*b>=4*d))
th=np.linspace(0,math.pi,200001); w=np.sin(th)**2
for b,r in ((1.,1.),(2.3,4.),(6.,2.5)):
    q=w*np.exp(b*r*(np.cos(th)-1)); q/=q.sum(); print("link identity b=%.1f |N|=%.1f: %.8f %.8f"%(b,r,3*r*(q@np.cos(th)),b*r*r*(1-q@np.cos(th)**2)))
