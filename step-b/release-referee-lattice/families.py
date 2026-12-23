# Families of partition functions that satisfy the axioms of BoxFamily (symmetric in the 4 sides, trace formula),
# used as a test of the conclusion of large_box_058 / one_box_058 / one_box_030.
import numpy as np, itertools
from math import *
phi=lambda r:2*log1p(r)-log1p(r*r)
# --- 1. two levels: Z(n) = 1 + e^(n0 n1 n2 n3).  P(L) = phi(q^L), q = second weight on (2L)^3
lo,hi=1e-9,.9
for _ in range(200):
    m=(lo+hi)/2
    if phi(m)<0.058: lo=m
    else: hi=m
print("two-level family: P=0.058 gives q^L = %.6f, L*gap on (2L)^3 = %.4f (theorem: 0.07 or 0.01); larger boxes: gap grows with the volume"%(lo,-log(lo)))
print("   ratio true/proved for 0.07/L: %.1f"%(-log(lo)/0.07))
# --- 2. free lattice scalar, Z(n) = prod_p (m2 + sum 4 sin^2(p_mu/2))^(-1/2)
def logZ(n,m2):
    g=[4*np.sin(np.pi*np.arange(k)/k)**2 for k in n]
    s=m2+g[0][:,None,None,None]+g[1][None,:,None,None]+g[2][None,None,:,None]+g[3][None,None,None,:]
    return -0.5*np.log(s).sum()
def om(w,m2,mult=1):
    g=[4*np.sin(np.pi*np.arange(k)/k)**2 for k in w]
    s=m2+g[0][:,None,None]+g[1][None,:,None]+g[2][None,None,:]
    return np.arccosh(1+s/2).ravel()
def logS(T,w,m2,zero=True):  # log(1+t(T;w))
    o=om(w,m2)
    if not zero: o=o[o>1e-9]
    return -np.log1p(-np.exp(-T*o)).sum()
def pur(T,w,m2): return 2*logS(T,w,m2)-logS(2*T,w,m2)
m2=0.37
for n in [(3,4,5,6),(6,5,4,3)]:
    a=2*logZ(n,m2)-logZ((2*n[0],)+n[1:],m2); print("scalar check, det against spectrum:",n,a,pur(n[0],n[1:],m2))
def solve(L,P):
    lo,hi=1e-6,400.
    for _ in range(80):
        m=sqrt(lo*hi)
        if pur(L,(2*L,)*3,m)>P: lo=m
        else: hi=m
    return hi
for L,P,rate in [(1,.030,.03),(2,.04445,.01),(3,.049,.0075),(4,.052,.01),(20,.058,.01),(40,.058,.01)]:
    m2=solve(L,P); gap=om((2*L,)*3,m2).min()
    worst=0
    for s in (L,L+1,int(1.5*L)+1,2*L,3*L):
        for w in itertools.product(sorted({2*L,2*L+1,min(3*L,2*s),2*s}),repeat=3):
            if max(w)>2*s or min(w)<2*L or list(w)!=sorted(w) or w[0]*w[1]*w[2]>3e6: continue
            t=expm1(logS(s,w,m2)); worst=max(worst,t/exp(-rate*s/L))
    print("free scalar L=%d P=%.5f: L*gap = %.4f on every box, proved %.4f; max of tail/exp(-rate*s/L) = %.4f"%(L,P,L*gap,rate,worst))
# --- 3. massless fields: P must stay above the threshold (else the theorem would give a gap)
for L in (4,8,16,24):
    one=2*logS(L,(2*L,)*3,0.,False)-logS(2*L,(2*L,)*3,0.,False)
    print("massless scalar without zero mode L=%d: P=%.4f; two photon polarisations: %.4f (> 0.058 required)"%(L,one,2*one))
# --- 4. products of families add P and keep the smaller gap: the best constant for P<=0.058 over ALL families is <= 3.5104
# --- 5. gas of straight loops (YMThreshold.lean gasZ): 1+t(a;w) = (1+e^a)^(w0w1w2)
for L in (20,1000,10**6):
    V=8.0*L**3; lo,hi=-200.,0.
    f=lambda x:2*V*log1p(exp(x))-V*log1p(exp(2*x))
    for _ in range(200):
        m=(lo+hi)/2
        if f(m)<0.058: lo=m
        else: hi=m
    print("straight-loop gas L=%d: P=0.058 gives L*gap = %.3f"%(L,-lo))
# --- 6. small coupling: is the test satisfiable at L=10^6 with beta>0?  Lean bound P <= 192 beta L^4
print("P(L)<=0.058 is proved for beta <= 0.058/(192 L^4) = %.3e at L=10^6"%(0.058/192/1e24))
