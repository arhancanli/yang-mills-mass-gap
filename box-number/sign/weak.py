"""Leading weak-coupling form of log Z_n(b), SU(2) Wilson action on n^4, with the constant modes (torons):
   Z e^{-6Vb} = const * b^{-(9V-3)/2} [log b + A_n + o(1)],  A_n = 4 (j0 + o_n).
 j0 : universal, from the 12 constant modes near a central point (3 eigenvalue integral).
 o_n: finite part of the integral over abelian constant fields of the one-loop weight
      w_n(t) = prod_p [sum_mu 4 sin^2((p_mu + t_mu/n)/2)]^{-2}, divided by its |t|^{-4} coefficient.
 Floating point, not a proof."""
import numpy as np, itertools, sys
g=0.5772156649015329
def gl(a,b,m,k):
    x,w=np.polynomial.legendre.leggauss(m); e=np.linspace(a,b,k+1)
    X=np.concatenate([(e[i]+e[i+1])/2+(e[i+1]-e[i])/2*x for i in range(k)]); return X,np.concatenate([(e[i+1]-e[i])/2*w for i in range(k)])
def eig(B):
    L,wl=gl(-14,5,12,30); v,wv=gl(0,34,12,30); t,wt=gl(0,1,16,1); s=np.exp(-v); tot=0.
    S=s[:,None]; T=t[None,:]; P=S**3*(1-S)*(1-S*T)*(1-T)*wv[:,None]*wt[None,:]; q=S*(1+T+S*T); r=1+S+S*T
    for l,w in zip(np.exp(L),wl): tot+=w*l**6*np.sum(P*np.exp(-B*l*l*q-l*r))
    return tot
c=np.pi**6/eig(0.)
j=[]
for b in (1e4,1e6,1e8,1e10):
    G=c*eig(b/8); j.append(G*b**3/(2*np.pi*(8*np.pi)**3*2*np.pi**2)-np.log(b)/4+g/2)
print("j0 at b = 1e4,1e6,1e8,1e10:",np.round(j,5)); j0=j[-1]
rng=np.random.default_rng(3)
def logw(t,n):
    q=4*np.sin(t[:,:,None]/(2*n)+np.pi*np.arange(n)[None,None,:]/n)**2; q0=4*np.sin(np.pi*np.arange(n)/n)**2
    r=-2*np.log(n*n*q[:,:,0].sum(1))
    for p in itertools.product(range(n),repeat=4):
        if p==(0,0,0,0): continue
        r-=2*np.log((q[:,0,p[0]]+q[:,1,p[1]]+q[:,2,p[2]]+q[:,3,p[3]])/sum(q0[k] for k in p))
    return r
def o(n,m):
    x=rng.normal(size=(m,4)); x/=np.linalg.norm(x,axis=1)[:,None]; r=np.pi*rng.random(m)
    f=np.pi*(r**3*np.exp(logw(x*r[:,None],n))-1/r); y=np.pi*(2*rng.random((m,4))-1); k=(y**2).sum(1)>np.pi**2
    h=np.zeros(m); h[k]=np.exp(logw(y[k],n)); h*=(2*np.pi)**4/(2*np.pi**2)
    return f.mean()+h.mean()+np.log(np.pi),np.hypot(f.std(),h.std())/m**.5
A={}
for n,m in ((1,400000),(2,400000),(3,200000),(4,100000),(6,40000),(8,20000)):
    v,e=o(n,m); A[n]=4*(j0+v); print("n=%d o_n=%.4f(%.4f) A_n=%.3f(%.3f)"%(n,v,e,A[n],4*e),flush=True)
print("check, one site, b^3 Z = (log b + A_1)/(8 pi^2):",["%.4f"%((np.log(b)+A[1])/(8*np.pi**2)) for b in (1e2,1e3,1e4,1e5,1e6)],"Monte Carlo in ../check_boxnumber.log: 0.1257(25) 0.1554(10) 0.1845(10) 0.2164(35) 0.2426(10)")
print("PLANTED (logarithm with coefficient 1/(4 pi^2)), b = 1e6:",round((np.log(1e6)+A[1])/(4*np.pi**2),4))
import re,os
G={}
for l in open("wk.log") if os.path.exists("wk.log") else []:
    m=re.match(r"n=(\d+) b=(\S+) G=(\S+) err=(\S+)",l)
    if m and "PLANTED" not in l: G[int(m[1]),float(m[2])]=(float(m[3]),float(m[4]))
print("Monte Carlo (wk.log): b (G - (9V-3)/2 + 1/(log b + A_n)) = second coefficient g_n up to O(1/b)")
for (n,b),(x,e) in G.items(): print("  n=%d b=%g: %.2f(%.2f)"%(n,b,b*(x-(9*n**4-3)/2+1/(np.log(b)+A[n])),b*e))
print("b dD/db: measured, formula 45/2 + 16/(log b+A_n) - 1/(log b+A_2n), difference x b (= C_n)")
M=[(n,b,G[2*n,b][0]-16*G[n,b][0],np.hypot(G[2*n,b][1],16*G[n,b][1]),"wk") for n,b in G if (2*n,b) in G]
M+=[(2,b,b*x,b*e,"check_mc") for b,x,e in ((3.2,15.3,.2),(4.,10.4,.2),(6.,5.8,.1),(10.,3.,.05))]+[(3,b,b*x,b*e,"sign.log") for b,x,e in ((2.8,25.719,.427),(3.5,14.73,.339),(5.,7.526,.213))]
for n,b,x,e,s in M:
    f=22.5+16/(np.log(b)+A[n])-1/(np.log(b)+A[2*n]); print("  n=%d b=%-5g %.2f(%.2f)  %.2f  C=%.1f(%.1f)  %s"%(n,b,x,e,f,b*(x-f),b*e,s))
from scipy.optimize import minimize_scalar
be=11/(3*np.pi**2)
def run(n,b,c):
    x,y=b-be*np.log(n)-c,b-be*np.log(2*n)-c
    return b*(24/x-1.5/y+16/(x*(np.log(x)+A[n]))-1/(y*(np.log(y)+A[2*n])))
fit=[(n,b,x,e) for n,b,x,e,s in M if n==3 and b>=10]; c=minimize_scalar(lambda c:sum(((run(n,b,c)-x)/e)**2 for n,b,x,e in fit),bounds=(-1,3),method="bounded").x
print("MODEL: b replaced by b_n = b - 0.3715 log n - c; c = %.2f fitted at n=3, b=10 and 20 only; prediction for the other points at n=3:"%c)
for n,b,x,e,s in M:
    if n==3: print("  b=%-5g measured %.1f(%.1f)  without running %.1f  MODEL %.1f"%(b,x,e,22.5+16/(np.log(b)+A[n])-1/(np.log(b)+A[2*n]),run(n,b,c)))
print("RESULT weak done")
