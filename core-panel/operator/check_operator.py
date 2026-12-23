# Exact small tests for OPERATOR.md. One process, floating point.
import numpy as np, itertools, math
from fractions import Fraction as F
pi=math.pi
print("== A. count of degrees of freedom, a-anomaly in units of one real scalar (vector 62, Weyl 11/2)")
# coefficient K in a(g)=a_free-K n_v b0 x, x=g^2/16pi^2, from exact a-maximisation of SUSY gauge theories
for (CA,CR,Tchi,nv) in [(3.,4/3.,8.9,8.),(3.,4/3.,8.99,8.),(2.,.75,5.99,3.)]:
    nchi=Tchi*nv/CR; b0=3*CA-Tchi; R=1-CA/Tchi
    f=lambda r:3*(r-1)**3-(r-1)
    da=360*3/32*nchi*(f(R)-f(2/3)); xs=b0/(4*CR*Tchi)
    print("  SUSY check b0=%.2f: K = %.3f (expect 90 as b0->0)"%(b0,-da/(.5*nv*b0*xs)))
b0=22/3; c=90*3*b0/(16*pi**2)
print("  SU(2): a(g) = 186 - %.3f g^2 (leading order)"%c)
for al in (.1,.2,.3): print("   alpha=%.1f g2=%.2f b=%.2f: lost %.1f, left %.1f"%(al,4*pi*al,4/(4*pi*al),c*4*pi*al,186-c*4*pi*al))
for nm,left in (("2 photons",124),("1 photon",62),("1 scalar",1)):
    g2=(186-left)/c; print("   to exclude %-9s need g2>%.2f alpha>%.2f b<%.3f"%(nm,g2,g2/4/pi,4/g2))
print("  thermal count: 3D critical O(N), N=oo: p = 4/5 N (free units), Goldstone phase N-1: ratio IR/UV -> %.2f > 1"%(5/4))

print("== B. SU(2) with ONE Weyl fermion of isospin j: loops, fixed point, lowest fields")
CA=2.
for tj in (1,2,3,4,5):
    j=tj/2; T=j*(j+1)*(2*j+1)/3; CF=j*(j+1); t=T/2
    B0=11/3*CA-4/3*t; B1=34/3*CA**2-20/3*CA*t-4*CF*t
    B2=2857/54*CA**3+2*CF**2*t-205/9*CF*CA*t-1415/27*CA**2*t+44/9*CF*t*t+158/27*CA*t*t
    s="  j=%.1f 2T=%2d b0=%7.3f b1=%8.2f"%(j,2*T,B0,B1)
    if B0<=0: print(s," not asymptotically free"); continue
    if B1<0:
        a2=-B0/B1; r=[x.real for x in np.roots([B2,B1,B0]) if abs(x.imag)<1e-12 and x.real>0]
        a3=min(r) if r else float('nan')
        s+=" alpha*=%.4f (2 loops) %.4f (3 loops), b=4/g2=%.2f, C_F alpha*=%.2f"%(4*pi*a2,4*pi*a3,4/(16*pi**2*a2),CF*4*pi*a2)
        s+=" a_UV=%.1f loss=%.2f"%(186+5.5*(2*j+1),45*3*B0*a2)
    print(s," centre Z2" if tj%2==0 else " no centre"," chiral Z_%d"%(2*T))
# QCD check of B2
n=3;t=n/2;CF=4/3.;CA=3.
print("  check three-loop coefficient, QCD nf=3: %.3f vs %.3f"%(2857/54*27+2*CF**2*t-205/9*CF*3*t-1415/27*9*t+44/9*CF*t*t+158/27*3*t*t,2857/2-5033/18*3+325/54*9))

print("== C. torus number P=2logZ(T;2T)-logZ(2T;2T) of 2D theories against log(number of vacua) after the flow")
def eta(t): 
    q=math.exp(-2*pi*t); return math.exp(-2*pi*t/24)*np.prod([1-q**k for k in range(1,60)])
def Zm(m,t):
    p=m+1;tot=0;q=math.exp(-2*pi*t)
    for r in range(1,m):
        for s in range(1,m+1):
            ch=sum(q**(((2*p*m*k+p*r-m*s)**2)/(4*p*m))-q**(((2*p*m*k+p*r+m*s)**2)/(4*p*m)) for k in range(-12,13))
            tot+=(ch/eta(t))**2
    return tot/2
for m in (3,4,5,6,10,20,40):
    P=2*math.log(Zm(m,.5))-math.log(Zm(m,1.)); print("  minimal model m=%2d: P=%.4f log(m-1)=%.4f margin %.4f"%(m,P,math.log(m-1),P-math.log(m-1)))
c0=2*(-2*math.log(eta(.5)))-(-math.log(2)/2-2*math.log(eta(1.)))
print("  compact boson, period L: P=log L+%.4f; cos of dimension 2: margin %.4f"%(c0,c0-math.log(2)/2))
print("  two bosons, two minima per triangular cell: P_UV>=log(vacua) only for dimension <= %.3f"%(math.exp(2*c0)/math.sqrt(3)))

print("== D. exponent of the first gapped length if the infrared theory has a relevant scalar of dimension D and lattice errors are O(a^2)")
C0=3*pi**2/11
for D in (0,1,1.5,2,3): print("  D=%.1f: log X/b = C0*(1+2/(4-D)) = %.4f, C0=3 pi^2/11=%.4f"%(D,C0*(1+2/(4-D)),C0))
