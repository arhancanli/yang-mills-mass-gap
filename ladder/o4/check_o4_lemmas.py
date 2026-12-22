# Checks for O4.md. A: algebra of the one-square threshold; B: all later sizes; I: exact test on the 2D Ising torus; M: Monte Carlo ladder.
import numpy as np, itertools, sys, os
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from continuum import P as Pc, W as Wc, hh
rng=np.random.default_rng(1); ok=lambda c:"ok" if c else "FAILS"
def tau(u):                       # largest t in [0,1] with (1+t)^2/(1+t^2) <= (1+u)^4
    y=(1+u)**4-1; return (1-np.sqrt(np.maximum(1-y*y,0)))/y
def tofP(P): y=np.expm1(P); return (1-np.sqrt(1-y*y))/y
u=np.linspace(1e-4,.1316,4000)
print("A1 tau(u) <= 2u(1+3u) on (0,.1316]:",ok(np.all(tau(u)<=2*u*(1+3*u)+1e-14)))
print("A2 t from P=2/9: %.5f (used .1265); 4t^2(1+3t)^2 at .1265 = %.5f < .1265"%(tofP(2/9),4*.1265**2*(1+3*.1265)**2))
lo,hi=.05,.18
for _ in range(60): m=(lo+hi)/2; lo,hi=(m,hi) if tau(m)**2<m else (lo,m)
print("A3 limit of the method: t = %.5f, P = %.5f"%(lo,np.log(1+2*lo/(1+lo*lo))))
v=lambda l,u:(1+u)*(1+2*u+6*u*u)**(l-1)*np.exp((l-1)*u**4/2)-1
L=np.linspace(1,2,2001)
print("B1 v(l,u)^l <= u, u=.075: max of l log v - log u = %.2e; max v/u = %.3f; PLANTED u=.10: %.3f; t from P=.138: %.5f"%(max(L*np.log(v(L,.075))-np.log(.075)),max(v(L,.075)/.075),max(L*np.log(v(L,.10))-np.log(.10)),tofP(.138)))
# Ising torus, Kaufman's formula
def lam(K,n,half):
    k=2*np.pi*(np.arange(n)+(.5 if half else 0))/n; Ks=-.5*np.log(np.tanh(K))
    g=np.arccosh(np.maximum(np.cosh(2*K)*np.cosh(2*Ks)-np.sinh(2*K)*np.sinh(2*Ks)*np.cos(k),1))
    if not half: g[0]=2*(K-Ks)
    return g
def logZ(K,m,n):
    o,e=lam(K,n,1),lam(K,n,0); c=lambda g:np.sum(np.logaddexp(m*g/2,-m*g/2)); s=lambda g:np.sum(np.log(np.abs(-np.expm1(-m*np.abs(g))))+m*np.abs(g)/2)
    a=[c(o),s(o),c(e),s(e)]; M=max(a); sg=np.prod(np.sign(e))
    return m*n/2*np.log(2*np.sinh(2*K))+M+np.log(.5*(np.exp(a[0]-M)+np.exp(a[1]-M)+np.exp(a[2]-M)+sg*np.exp(a[3]-M)))
def e1(K,n): # log of the largest eigenvalue, from the same formula
    o,e=lam(K,n,1),lam(K,n,0); return n/2*np.log(2*np.sinh(2*K))+max(np.sum(o)/2,np.sum(np.abs(e))/2 if K>.5*np.log(1+2**.5) else np.sum(e)/2)
def brute(K,m,n):
    Z=0
    for s in itertools.product((1,-1),repeat=m*n):
        s=np.array(s).reshape(m,n); Z+=np.exp(K*np.sum(s*np.roll(s,1,0)+s*np.roll(s,1,1)))
    return np.log(Z)
print("I0 Kaufman formula against enumeration 3x4, K=.3, .5: %.1e %.1e"%tuple(logZ(K,3,4)-brute(K,3,4) for K in(.3,.5)))
Kc=.5*np.log(1+2**.5); t=lambda K,m,n:np.expm1(logZ(K,m,n)-m*e1(K,n)); viol=[0]*5; tot=0; pl=0; wo=[-1,0,0]
for K in Kc*np.array([.5,.6,.7,.8,.85,.9,.93,.95,.97,.98]):
    for T in range(2,65):
        a=t(K,T,2*T); h=np.log1p
        p4=2*logZ(K,T,4*T)-logZ(K,2*T,4*T)
        if a<1e-6: continue   # below this the rounding of log Z matters
        tot+=1; viol[0]+=p4>4*h(a)*(1+1e-9)+1e-11; pl+=p4>3*h(a)
        if a<=.1316:
            r=t(K,T,4*T)-tau(a); wo=max(wo,[r,a,T]); viol[1]+=r>1e-9; viol[2]+=t(K,2*T,4*T)>tau(a)**2+1e-9
        if a<=.075:
            for S in range(T,2*T+1): l=S/T; q=t(K,S,2*S); viol[3]+=q>v(l,a)**l+1e-11; viol[4]+=q>a*(1+1e-9)+1e-11
print("I1 %d boxes, K <= .98 Kc: violations of p(T;4T)<=4h, t(T;4T)<=tau, t(2T;4T)<=tau^2, Lemma 2 bound, monotone: %s ; PLANTED 3h in place of 4h: %d violations; largest t(T;4T)-tau %.1e at t=%.1e, T=%d (negative = no violation)"%(tot,[int(x) for x in viol],pl,*wo))
print("I2 at Kc: smallest P(T), T=2..64 = %.4f, smallest t = %.4f (must stay above 2/9 and .1265)"%(min(2*logZ(Kc,T,2*T)-logZ(Kc,2*T,2*T) for T in range(2,65)),min(t(Kc,T,2*T) for T in range(2,65))))
# Monte Carlo ladder
D={}
for l in open(os.path.join(os.path.dirname(os.path.abspath(__file__)),"mc_data.txt")):
    f=l.split()
    if f[0]=="W": D.setdefault(int(f[1][2:]),[]).append((float(f[2][2:]),float(f[3][2:]),float(f[4][4:])))
from scipy.interpolate import PchipInterpolator as Pch
def cross(b,z):                   # monotone interpolation of log(W/W0) in b
    o=np.argsort(b); f=Pch(b[o],z[o]); r=[x for x in f.roots(extrapolate=False)]
    if r: return r[0],float(f.derivative()(r[0]))
    i=np.argmin(abs(z)); return b[i]-z[i]/float(f.derivative()(b[i])),float(f.derivative()(b[i]))
def bstar(T,W0,n=400):
    d=np.array(D[T]); z=np.log(d[:,1]/W0); e=d[:,2]/d[:,1]
    if len(z)<4:                  # few points: nearest point and the slope of the T/2 curve at the same W
        q=np.array(D[T//2]); sl=cross(q[:,0],np.log(q[:,1]/W0))[1]; i=np.argmin(abs(z)); return d[i,0]-z[i]/sl,np.hypot(e[i]/sl,.1*z[i]/sl)
    o=[cross(d[:,0],z+(e*rng.normal(size=len(z)) if i else 0))[0] for i in range(n+1)]
    return o[0],np.std(o[1:])
for T in D:                       # merge runs whose couplings differ by at most .015
    q=sorted(D[T]); g=[[q[0]]]
    for x in q[1:]: (g[-1].append(x) if x[0]-g[-1][0][0]<=.015 else g.append([x]))
    D[T]=[(np.average([x[0] for x in h],weights=[x[2]**-2 for x in h]),np.average([x[1] for x in h],weights=[x[2]**-2 for x in h]),sum(x[2]**-2 for x in h)**-.5) for h in g]
c1=1/np.pi; l2=np.log(2)
print("M1 one loop c1 log 2 = %.4f; critical mean drop c1 log2/(1+D/2): D->2 %.4f, D->1 %.4f"%(c1*l2,c1*l2/2,c1*l2/1.5))
for W0,name in((.0602,"x=4, P=.249"),(.2617,"x=2, P=1.22"),(.5,"small box")):
    B={T:bstar(T,W0) for T in sorted(D) if min(abs(np.log(q[1]/W0)) for q in D[T])<.2}
    print("  level W=%.4f (%s): b* ="%(W0,name)," ".join("%d:%.4f(%.0f)"%(T,b,1e4*e) for T,(b,e) in B.items()))
    for T in B:
        if 2*T in B:
            d=B[2*T][0]-B[T][0]; e=np.hypot(B[T][1],B[2*T][1]); bm=(B[T][0]+B[2*T][0])/2
            print("    drop %3d->%3d = %.4f(%.0f)  two-loop %.4f  over critical(D->2) %.2f  over critical(D->1) %.2f | rung with 1.0 c1: %s, PLANTED 1.3 c1: %s"%(T,2*T,d,1e4*e,c1*l2*(1+1/(2*np.pi*bm)),d/(c1*l2/2),d/(c1*l2/1.5),ok(d>c1*l2-2*e),ok(d>1.3*c1*l2-2*e)))
print("M2 continuum: W(4)=%.4f P(4)=%.4f W(2)=%.4f P(2)=%.4f; P(2^(1-k/c1) x)-P(x) at x=4: k=c1/2 %.4f, k=c1 0, PLANTED k=1.3c1 %+.4f"%(Wc(4),Pc(4),Wc(2),Pc(2),Pc(4*2**.5)-Pc(4),Pc(4*2**-.3)-Pc(4)))
lo,hi=3.,6.
for _ in range(30): m=(lo+hi)/2; lo,hi=(m,hi) if Pc(m)>2/9 else (lo,m)
print("   P=2/9 at mT = %.3f; t=.075 at mT ="%lo,end=" ")
lo,hi=3.,6.
for _ in range(30): m=(lo+hi)/2; lo,hi=(m,hi) if np.expm1(hh(m,2*m))>.075 else (lo,m)
print("%.3f"%lo); X=np.linspace(1.5,8,27); print("   P decreasing in mT on [1.5,8]:",ok(np.all(np.diff([Pc(x) for x in X])<0)))
for T,b in((64,bstar(64,.0602)[0]),(128,bstar(128,.0602)[0])): print("   T=%d: 4/T = %.5f; 32 exp(pi/4-1/2) sqrt(b) e^(-pi b) = %.5f"%(T,4/T,32*np.exp(np.pi/4-.5)*np.sqrt(b)*np.exp(-np.pi*b)))
