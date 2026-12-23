# N = infinity O(N) model in d dimensions: check of the Lemma
#   b p' >= r * (2 tanh(w/2)/w) * y/(2 sinh y),  r = m_2T^2/m_T^2, w = omega_0(m_T), y = T w
# and of p <= sum_q log coth(T omega_q(m_2T)/2).   p = P/N, p' = V (m_T^2 - m_2T^2), V = T (2T)^(d-1)
import numpy as np
from math import pi
def spat(T,d):
    q=4*np.sin(pi*np.arange(2*T)/(2*T))**2; Q=q
    for _ in range(d-2): Q=np.add.outer(Q,q).ravel()
    return Q
def om(m2,Q): return 2*np.arcsinh(np.sqrt(m2+Q)/2)
def G(L,m2,Q): w=om(m2,Q); return np.mean(1/np.tanh(L*w/2)/(2*np.sinh(w)))
def solve(L,b,Q):
    lo,hi=1e-14,2/b+1
    for _ in range(120):
        x=(lo*hi)**.5
        if G(L,x,Q)>b: lo=x
        else: hi=x
    return x
for d,Ts,bs in ((2,(2,4,16,64,256),np.concatenate([np.geomspace(.05,3,60),[5,10,30]])),(3,(2,4,8,16),np.concatenate([np.geomspace(.05,1,50),[3,10]])),(4,(2,4,6),np.concatenate([np.geomspace(.05,1,40),[3,10]]))):
    for T in Ts:
        Q=spat(T,d); V=T*(2*T)**(d-1); f=0; prev=None; rmin=9; rat=9; ub=0; mins={.02:9,.1:9}; P=0
        for b in bs:
            m1,m2=solve(T,b,Q),solve(2*T,b,Q); pp=V*(m1-m2); w=om(m1,0.); y=T*w
            lb=m2/m1*(2*np.tanh(w/2)/w)*y/(2*np.sinh(y)); rmin=min(rmin,m2/m1); W=om(m1,Q)[1:]; ub=max(ub,m1*np.sum(T/(np.sinh(W)*np.sinh(np.minimum(T*W,300))))); rat=min(rat,b*pp/lb) if y<12 else rat
            if prev: P+=(pp+prev[1])/2*(b-prev[0])
            prev=(b,pp); u=np.sum(-np.log(np.tanh(T*om(m2,Q)/2)));
            l=np.sum(-np.log(np.tanh(T*om(m1,Q)/2)))
            for th in mins:
                if l>=th: mins[th]=min(mins[th],b*pp)
        print("d",d,"T",T,"min m2^2/m1^2 %.4f | min (b p')/(lemma) %.3f | min b p' where p>=.02: %.3f, p>=.1: %.3f | max A %.2f"%(rmin,rat,mins[.02],mins[.1],ub))
