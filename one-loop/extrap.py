# Continuum extrapolation of c(l,4l) and of l*dm. Fit forms: a0 + sum_{k=1..n} (a_k + b_k ln l)/l^(2k), exact solves on windows of the largest l.
import re,numpy as np
from scipy.special import k0
import mpmath as mp
mp.mp.dps=40
C={};A={};B={}
for s in open('c_l4l.log'):
    m=re.match(r'D l=(\d+) L=\d+ c=(\S+)',s)
    if m: C[int(m[1])]=float(m[2])
for s in open('masses.log'):
    m=re.match(r'M l=(\d+) .*dmA\*l=(\S+) dmB\*l=(\S+)',s)
    if m: A[int(m[1])]=float(m[2]); B[int(m[1])]=float(m[3])
def fit(D,ls,terms):
    M=mp.matrix(len(ls),len(terms)); y=mp.matrix(len(ls),1)
    for i,l in enumerate(ls):
        y[i]=mp.mpf(D[l])
        for j,(p,q) in enumerate(terms): M[i,j]=mp.log(l)**q/mp.mpf(l)**p
    return float(mp.lu_solve(M,y)[0])
T5=[(0,0),(2,0),(2,1),(4,0),(4,1)]; T7=T5+[(6,0),(6,1)]; T4=[(0,0),(2,0),(4,0),(4,1)]; T6=T4+[(6,0),(6,1)]
print("published (Snippe hep-lat/9701002, SU(2), units m = pi/l): l*dmA -> pi*(-0.0168265791(7)) =",-0.0168265791*np.pi," l*dmB -> pi*0.00006029(14) =",0.00006029*np.pi)
for name,D in (("l*dmA",A),("l*dmB",B),("sum",{l:A[l]+B[l] for l in A}),("c(l,4l)",C)):
    ls=sorted(D); print(name,"largest l:",ls[-1])
    for tn,TT in (("1/l^2 and ln, 5 terms",T5),("same, 7 terms",T7),("no ln/l^2, 4 terms",T4),("no ln/l^2, 6 terms",T6)):
        n=len(TT); ev=[l for l in ls if l%2==0]; out=[]
        for w in ([ev[-n-i:len(ev)-i] for i in (2,1,0)]): out.append(fit(D,w,TT))
        print(f"   {tn:24s} exact solves on windows of even l ending at {ev[-3]},{ev[-2]},{ev[-1]}:","  ".join(f"{x:+.6e}" for x in out))
s=np.pi*(-0.0168265791+0.00006029)
for K in (4,): print("leading winding formula -32 K^2 (l dmA + l dmB) K_0(pi K), published masses, K=4:",-32*K*K*s*k0(np.pi*K)," next terms are relatively O(e^{-(sqrt2-1) 4 pi}) =",np.exp(-(2**.5-1)*4*np.pi))

from scipy.special import k1
def F(K):                                                    # continuum log Z (winding part) of all colours, two polarisations
    r=np.arange(-6,7); n=np.array([np.hypot(x,y) for x in r for y in r if (x,y)!=(0,0)]); t=0.
    for s0,s1 in ((.5,0),(.5,.5),(0,.5)):
        for x in range(-6,7):
            for y in range(-6,7): M=2*np.pi*np.hypot(x+s0,y+s1); t+=2*np.sum(M*K/(2*np.pi*n)*k1(M*K*n))
    return t
g4=4*F(4)-F(8); print(f"Gamma_cont(4) = {g4:.8e} (winding sum); c_cont/Gamma_cont = {fit(C,sorted(C)[-5:],T5)/g4:.5f}")
c4=fit(C,[16,18,20,22,24],T5); b0=11/(24*np.pi**2); print(f"R -> 2R at weak coupling: D(2R)-D(R) = 2 b0 ln2 c_cont g^4 = {2*b0*np.log(2)*c4:+.4e} g^4, b0 = 11/(24 pi^2)")
import os
if os.path.exists('diff_K.log'):
    D={}
    for t in open('diff_K.log'):
        m=re.match(r'D l=(\d+) L=(\d+) c=(\S+) Gamma=(\S+)',t)
        if m: l,L=int(m[1]),int(m[2]); D.setdefault(L//l,{})[l]=float(m[3])
    for K in sorted(D):
        ls=sorted(D[K]); e=[fit(D[K],ls[-n:],T5) for n in (5,)]+[fit(D[K],ls[-6:-1],T5)]
        print(f"K={K}: c(l,Kl) for l={ls}: "+" ".join(f"{D[K][l]:+.3e}" for l in ls)+f" | extrapolated {e[0]:+.4e} (window one step smaller {e[1]:+.4e}) | leading winding formula {-32*K*K*s*k0(np.pi*K):+.4e}")
