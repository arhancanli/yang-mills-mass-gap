# floating point checks for TARGET.md sections 2: one-shape recursion, massless reference values, extrapolation lemma, constants for q>=2
import numpy as np, itertools, math
from fractions import Fraction
from scipy.optimize import brentq
def tau(s):
    g=(1+s)**4
    if g>=2: return float('inf')
    return brentq(lambda t:(1+t)**2/(1+t*t)-g,0,1)
print("== 1. fixed point of s -> tau^{d-1}(s)^2")
for d in (2,3,4):
    def f(s):
        t=s
        for _ in range(d-1):
            t=tau(t)
            if t==float('inf'): return 1.0
        return t*t-s
    s=brentq(f,1e-6,0.18 if d==2 else (0.06 if d==3 else 0.03)) if f(0.18 if d==2 else (0.06 if d==3 else 0.03))>0 else None
    p=2*math.log(1+s)-math.log(1+s*s)
    print(d,"s*=%.6f 1/s*=%.2f P*=%.6f 1/P*=%.2f"%(s,1/s,p,1/p))
# largest constant c with: s<=c x threshold ... table s->s'
for s0 in (0.012,0.0125):
    s=s0;seq=[s]
    for k in range(5):
        t=s
        for _ in range(3): t=tau(t)
        s=t*t; seq.append(s)
    print("4D from s=",s0,["%.3g"%x for x in seq])
print("== 2. exact models: 2h(1;4)-h(2;4) <= 4h(1;2)")
# 2D Ising via eigenvalues of transfer matrix (cross-section n periodic) ; Z(a,b)
def ising_spec(n,K):
    N=2**n; sp=np.array([[1-2*((i>>j)&1) for j in range(n)] for i in range(N)])
    V=np.exp(0.5*K*(sp*np.roll(sp,1,1)).sum(1)); T=np.exp(K*sp@sp.T)*V[:,None]*V[None,:]
    w=np.linalg.eigvalsh(T); return np.sort(np.abs(w))[::-1]
spec={}
def h(a,w): x=(w/w[0])**a; return math.log(x.sum())
worst=0; viol39=0
for K in (0.1,0.2,0.3,0.4,0.44068679,0.5,0.6):
    for L in (1,2):
        S={n:ising_spec(n,K) for n in (2*L,4*L)}
        lhs=2*h(L,S[4*L])-h(2*L,S[4*L]); rhs=4*h(L,S[2*L]); worst=max(worst,lhs/rhs); viol39+= lhs>3.0*rhs/4
        print("Ising K=%.3f L=%d  p(L;4L)=%.5f  4h(L;2L)=%.5f ratio %.4f  P(L)=%.5f"%(K,L,lhs,rhs,lhs/rhs,2*h(L,S[2*L])-h(2*L,S[2*L])))
print("worst ratio",worst,"planted constant 3 violated in",viol39,"cases")
# 4D massive lattice scalar: log Z = -1/2 sum log(m2+khat^2)
def lz(sides,m2):
    ks=[4*np.sin(np.pi*np.arange(n)/n)**2 for n in sides]
    s=ks[0][:,None,None,None]+ks[1][None,:,None,None]+ks[2][None,None,:,None]+ks[3][None,None,None,:]
    return -0.5*np.log(m2+s).sum()
w=0
for m2 in (0.01,0.1,1,4):
    for L in (1,2,4):
        for wp in ((2,2),(2,4),(4,4)):
            W=[L*x for x in wp]
            # h(1;2)=logZ-log lam1: ground energy sum of eps/2
            def e1(tr):
                ks=[4*np.sin(np.pi*np.arange(n)/n)**2 for n in tr]
                s=m2+ks[0][:,None,None]+ks[1][None,:,None]+ks[2][None,None,:]
                return -(np.arccosh(1+s/2)/2).sum()
            hh=lambda a,tr: lz([a]+list(tr),m2)-a*e1(tr)
            lhs=2*lz([L,4*L]+W,m2)-lz([2*L,4*L]+W,m2); rhs=4*hh(L,[2*L]+W); w=max(w,lhs/rhs)
print("4D scalar worst ratio lhs/rhs",w)
print("== 3. massless reference values, shape (1;2,..,2): P=2 log z(1,2..)-log z(1,1..)")
def eta(t): return math.exp(-math.pi*t/12)*np.prod([1-math.exp(-2*math.pi*n*t) for n in range(1,60)])
th=lambda t:(sum(math.exp(-math.pi*t*(n+.5)**2) for n in range(-30,30)),sum(math.exp(-math.pi*t*n*n) for n in range(-30,31)),sum((-1)**n*math.exp(-math.pi*t*n*n) for n in range(-30,31)))
zI=lambda t:sum(th(t))/(2*eta(t)); zM=lambda t:th(t)[1]/eta(t)
print("2D critical Ising P=%.4f  D=%.4f ; Majorana NS P=%.4f D=%.4f"%(2*math.log(zI(2))-math.log(zI(1)),3*math.log(zI(1)),2*math.log(zM(2))-math.log(zM(1)),3*math.log(zM(1))))
# 4D: Casimir + thermal
def lat(n): r=np.arange(-n,n+1); return np.array(np.meshgrid(r,r,r,indexing='ij')).reshape(3,-1).T
G=lat(14); G0=G[(G**2).sum(1)>0]
def cas(w,sign): # sum_{n!=0} s(n)/|n w|^4 /(2 pi^2) * V via Epstein/theta splitting
    w=np.array(w,float);V=w.prod()
    # sum = int_0^inf t dt sum' s e^{-t r^2} ; split at t0
    from scipy.integrate import quad
    def S(t):
        pr=1.0
        for x in w:
            if t*x*x>0.5: v=sum(((-1)**n if sign else 1)*math.exp(-t*(n*x)**2) for n in range(-12,13))
            else:
                v=math.sqrt(math.pi/t)/x*sum(math.exp(-(math.pi*(n+(0.5 if sign else 0))/x)**2/t) for n in range(-12,13))
            pr*=v
        return pr-1
    a=quad(lambda t:t*S(t),1e-9,1,limit=200)[0]+quad(lambda t:t*S(t),1,80,limit=200)[0]
    if not sign: pass
    return V*a/(2*math.pi**2)
def weyl(a,w):
    k=np.sqrt(((np.pi*(2*G+1)/np.array(w,float))**2).sum(1)); return -2*a*cas(w,True)+2*np.log1p(np.exp(-a*k)).sum()
def photon(a,w,g2):
    w=np.array(w,float);V=w.prod(); k=np.sqrt(((2*np.pi*G0/w)**2).sum(1))
    r=2*a*cas(w,False)-2*np.log1p(-np.exp(-a*k)).sum()
    for x in w:
        for c in (g2/2,(2*math.pi)**2/(2*g2)): r+=math.log(sum(math.exp(-a*c*n*n*x*x/V) for n in range(-60,61)))
    return r
print("crossing Weyl",weyl(1,(2,2,2)),weyl(2,(1,2,2)),"cube",weyl(1,(1,1,1)),2/3*math.log(2))
print("crossing photon g2=3",photon(1,(2,2,2),3),photon(2,(1,2,2),3), " g2=2pi cube",photon(1,(1,1,1),2*math.pi))
print("Weyl P=%.4f D=%.4f"%(2*weyl(1,(2,2,2))-weyl(1,(1,1,1)),15*weyl(1,(1,1,1))))
for g2 in (0.5,1,3,2*math.pi,12,40): print("photon g2=%.3f P=%.4f D=%.4f"%(g2,2*photon(1,(2,2,2),g2)-photon(1,(1,1,1),g2),15*photon(1,(1,1,1),g2)))
