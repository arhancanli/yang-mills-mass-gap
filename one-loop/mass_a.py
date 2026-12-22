# One-loop shift of the lowest transfer energies on (Z/l)^2 x Z^2 with twist -1: m = m0 + g^2 dm, cosh m0 = 1 + 2 sin^2(pi/2l).
# On-shell self-energy = response of W (program A) to G^1 -> G^1 + eps eps^* e^{ik(x-y)}, k = (pi/l, 0, i m0, 0); inverse propagator khat^2 - g^2 Sigma,
# so dm = -Sigma/(2 sinh m0), Sigma = 2 dW/V. Polarisations: eps along direction 1 (small torus) and along direction 3 (long). Floating point.
import numpy as np, sys, time, itertools
from prog_a import *
def m0(l): return np.arccosh(1+2*np.sin(np.pi/(2*l))**2)
def dmass(l,nu,T,S,xi=1.0):
    dims=(l,l,T,S); d=4; m=m0(l); g0,D=props(dims,xi)
    z=np.arange(T); z=np.where(z>T//2,z-T,z)
    P=(np.cos(np.pi*np.arange(l)/l)[:,None,None,None]*np.cosh(m*z)[None,None,:,None]*np.ones((l,l,T,S)))
    P=pad(P,[.5,0.,0.,0.]); N=[[None]*4 for _ in range(4)]; N[nu][nu]=P
    s=sunset([N,D[1],D[2]],d) if xi==1.0 else sunset_full(N,D,d)
    def shifted(e):
        E=[[D[0][i][j] for j in range(4)] for i in range(4)]; E[nu][nu]=E[nu][nu]+e*P; return [E,D[1],D[2]]
    q=(quartic(shifted(1.),d)-quartic(shifted(-1.),d))/2
    e=np.eye(4,dtype=int); o=np.zeros(4,int); p0=at(P,o)
    gm=-p0/12-sum(p0/12*2*(at(g0[a],o)-at(g0[a],e[nu])) for a in (1,2))
    for a,c in ((1,2),(2,1)):
        H1=view(g0[c],-e[nu])-view(g0[c],o)+view(g0[c],o)-view(g0[c],e[nu]); H2=view(g0[a],e[nu])-view(g0[a],o)+view(g0[a],o)-view(g0[a],-e[nu])
        gm+=tsum(view(P,o),H1,H2)/8
    return -2*(s+q+gm)/(2*np.sinh(m))
def sunset_full(N,D,d):                                      # full tensor propagators for colours 2,3 (gauge-parameter test)
    tot=0.; pls=list(itertools.combinations(range(d),2))
    for p in pls:
        for q in pls:
            for c,t in monos(d,*p):
                for c2,t2 in monos(d,*q):
                    if N[t[0][0]][t2[0][0]] is None: continue
                    tot+=0.5*c*c2*tsum(view(N[t[0][0]][t2[0][0]],t[0][1]-t2[0][1]),*[view(D[a][t[a][0]][t2[a][0]],t[a][1]-t2[a][1]) for a in (1,2)])
    return tot
if __name__=="__main__":
    print("gauge parameter, l=2, T=32, S=4:",[[f"nu={nu} xi={xi}: {dmass(2,nu,32,4,xi):+.10f}" for xi in (1.,.4)] for nu in (1,3)])
    print("convergence in T,S, l=2:",[(T,S,f"{dmass(2,1,T,S):+.10f} {dmass(2,3,T,S):+.10f}") for T,S in ((16,16),(24,16),(32,16),(24,24))])
    # check against the finite-temperature form of W: W(2T)-2W(T) = 2T sum_modes dE e^{-E T}, 8 modes = 2 colours x 2 signs x 2 polarisations (4 at l = 1, where pi/l = -pi/l)
    for l,S,Ts in ((2,2,(8,12,16)),(3,2,(15,18,24)),(1,1,(6,8,12)),(2,1,(8,12,16))):
        av=(dmass(l,1,20*l,S)+dmass(l,3,20*l,S))/2
        for T in Ts:
            r=(W((l,l,2*T,S))-2*W((l,l,T,S)))/((16 if l>1 else 8)*T*np.exp(-m0(l)*T)); print(f"  l={l} S={S} T={T}: from W {r:+.8f}   mean dm from the self-energy {av:+.8f}")
