# Referee 3: constants of PAPER.md version 4, recomputed from the definitions. Floating point / rationals, not proofs.
import math, itertools
from fractions import Fraction as F
from functools import lru_cache
ok=True
def ck(name,cond,val=""):
    global ok
    ok&=bool(cond); print(("ok   " if cond else "FAIL ")+name, val)
def planted(name,cond):
    global ok
    ok&=(not cond); print(("caught " if not cond else "MISSED ")+"PLANTED: "+name)
pi=math.pi; l2=math.log(2)
# 1. asymptotic freedom exponents
for N,b0,b32 in ((2,2.692,4.038),(3,1.196,1.795)):
    C0=24*pi**2/(11*2*N*N); ck(f"C_0, 3/2 C_0 for SU({N})",abs(C0-b0)<6e-4 and abs(1.5*C0-b32)<6e-4,(round(C0,6),round(1.5*C0,6)))
C0=24*pi**2/88
print("exact bar 3C_0/2 =",1.5*C0," kappa_min =",2/(3*C0)," d_min =",2/(3*C0)*l2," one-loop drop =",l2/C0)
ck("4.038 is above the exact bar (unsafe rounding of a sufficient condition)",4.038>1.5*C0,4.038-1.5*C0)
ck("0.1717 and 0.2477 are above the exact bounds (safe rounding)",0.1717>2/(3*C0)*l2 and 0.2477>2/(3*C0))
for d in (0.172,0.18): print(f"room at drop {d}: {100*(1.5/(l2/(d*C0))-1):.3f} per cent")
# 2. one box
def sig(P):  # smaller root of 2s/(1+s^2)=e^P-1
    a=math.exp(P)-1; return (1-math.sqrt(1-a*a))/a
for P,r in ((1/46,0.0109),(2**-13,5.2)):
    s=sig(P); ck(f"P={P:.6g}: 90 s={90*s:.6f}",-math.log(90*s)>=r,round(-math.log(90*s),5))
planted("threshold 1/45 also gives rate 0.0109", 90*sig(1/45)<1 and -math.log(90*sig(1/45))>=0.0109)
v=2*math.log(1+(90*sig(1/46))**2/90); ck("doubling keeps P<=1/46",v<1/46,v)
def step(u): return 2*u*(1+2*u)
u=1/90
for _ in range(3): u=step(u)
ck("three sides: factor squared <= 90",(u*90)**2<=90,(u*90)**2)
g=0.01095
ck("Lemma 3.1: k=10 below 2^-13",2431/2025*math.exp(-g*2**10)<2**-13,2431/2025*math.exp(-g*2**10))
ck("k=7 first with e^(-g 2^k)/45<=1/108",math.exp(-g*2**7)/45<=1/108<math.exp(-g*2**6)/45)
for k in (10,11): print(f"30*2401*exp(-gamma 2^{k}) =",30*2401*math.exp(-g*2**k))
ck("finite form: 2^11 enough, 2^10 not, for D<=2^-14",30*2401*math.exp(-g*2**11)<2**-14<30*2401*math.exp(-g*2**10))
# 3. q levels: K(q), the two sets of constants, and the extrapolation constant
def parts(n,m=None):
    m=m or n
    if n==0: yield []; return
    for i in range(min(n,m),0,-1):
        for r in parts(n-i,i): yield [i]+r
def K(q):
    s=0
    for p in parts(q+1):
        t=1
        for v in set(p): t*=math.comb(p.count(v)+q-1,q-1)
        s+=t
    return s
print("K =",[K(q) for q in (1,2,3,8)])
def L10A(q,B): return math.log10(3)+B*math.log10(9)+(q+1)*math.log10(2*q*(q+1))
for q in (1,2,3):
    Bt=q+K(q)-1; Bc=max(Bt,8*q)
    for nm,B in (("TRANSFER / paper v4",Bt),("COVER / paper v3",Bc)):
        print(f"q={q} {nm}: B={B} log10 A={L10A(q,B):.2f} log10 tau={-6*L10A(q,B)-(q+1)*math.log10(2*q):.2f}")
    ck(f"q={q}: B>=q+1 and the K nodes B-K+1..B start at q",Bt>=q+1 and Bt-K(q)+1==q)
    s=[F(x) for x in range(q,Bt+1)]; w=0
    for m2 in range(2*Bt+1,4*Bt+1):
        m=F(m2,2); t=0
        for j in range(len(s)):
            a=F(1)
            for i in range(len(s)):
                if i!=j: a*=(m-s[i])/(s[j]-s[i])
            t+=abs(a)
        w=max(w,t)
    ck(f"q={q}: sum|l_j(m)| <= 9^B on (B,2B]",w<=9**Bt,(f"{float(w):.3g}",f"{9.0**Bt:.3g}"))
    ck(f"q={q}: A^-3 <= 2^-q/(q+1)!",-3*L10A(q,Bt)<=-q*math.log10(2)-math.log10(math.factorial(q+1)))
    ck(f"q={q}: smaller B only weakens the test",Bt<=Bc and L10A(q,Bt)<=L10A(q,Bc))
q=2;B=q+(q+1)**(q+1)-1;L=math.log10((2*q)**(q+1)*3*(q+1)**(q+2))+B*math.log10(9)
print("Lean q=2: B =",B," log10 threshold =",-6*L-(q+1)*math.log10(2*q))
ck("q=1 test implies 1/46: P=-log(1-2X) at X=tau_1",-math.log1p(-2*10**(-6*L10A(1,2)-2*math.log10(2)))<1/46)
# 4. step lemma on an exact family: massive lattice scalar in 4D (traces symmetric in the sides); and two copies of it
def logZ(s,m2):
    t=0
    for n in itertools.product(*[range(x) for x in s]): t+=math.log(m2+sum(4*math.sin(pi*a/x)**2 for a,x in zip(n,s)))
    return -t/2
def test(q,m2,sectors,L=2):
    @lru_cache(None)
    def lz(k): return logZ(k,m2)
    Z=lambda c,w: lz(tuple(sorted((c*L,)+tuple(x*L for x in w))))
    def r(w): # r_q at time 1, transverse w
        l1=Z(1,w); f=lambda c: math.exp(Z(c,w)-c*l1)/sectors**(c-1)
        return (1-f(2))/2 if q==1 else (1-3*f(2)+2*f(3))/6
    return r
r=test(1,2.0,1,3); rho=max(r(w)*4 for w in itertools.product((1,2),repeat=3)); big=max(r((v,a,b))*4 for v in (3,4) for a in (1,2) for b in (1,2))
A1=10**L10A(1,2); print("q=1, scalar m^2=2, L=3: rho=%.3g, R on the enlarged side=%.3g, A rho=%.3g"%(rho,big,A1*rho)); ck("step lemma q=1 on this family",big<=A1*rho)
r2=test(2,8.0,2,3); r1=test(1,8.0,2,3); a2=[r2((a,a,a)) for a in (1,2)]; a1=[r1((a,a,a)) for a in (1,2)]
print("two equal sectors, m^2=8, L=3, w=1,2: r_2 =",a2," r_1 =",a1); ck("two equal sectors: r_2 small, r_1 near 1/4 (cannot pass a one-level test)",a2[1]<0.02 and 0.2<a1[1]<0.3)
planted("two equal sectors also have small r_1",a1[1]<0.02)
# 5. telescoping, crude bound
ck("8*2+4*2+2*2+2 = 30",8*2+4*2+2*2+2==30); ck("192*46 = 8832",192*46==8832)
# 6. section 8 numbers
ck("(0.515-0.3626)/0.172 < 1",(0.515-0.3626)/0.172<1,(0.515-0.3626)/0.172)
T=65536; print("Corollary, bound at T=65536:",1e-3-math.log(1.01*384*0.07375*T**4)/T)
nu=7-2-math.sqrt(5)-math.sqrt(6); lam=7-2-math.sqrt(5)-math.sqrt(16/3); ck("STEP: lambda_4(2)>0.454, nu_4(2)>0",lam>0.454 and nu>0,(lam,nu))
planted("lambda_4(9/4)>0",7-2.25-math.sqrt(1+2.25**2)-math.sqrt(8*2.25/3)>0)
for th in (4,2,0): print(f"theta={th}: bar 1+4/(4+theta) = {1+4/(4+th):.4f}")
print("text p.212, 215: e<=1/50, nu=1/50: exponent of the sum aa/zeta =",1.1-1/50-1/50)
print("RESULT", "OK" if ok else "NOT OK")
