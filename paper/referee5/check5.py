# Referee 5: own arithmetic for PAPER.md version 8 (written before opening referee1..4)
from mpmath import mp, mpf, log, exp, pi, findroot, iv
import math
mp.dps=40
phi=lambda r:2*log(1+r)-log(1+r*r)
def phinv(p):
    lo,hi=mpf(0),mpf(1)
    for _ in range(140):
        m=(lo+hi)/2
        if phi(m)<p: lo=m
        else: hi=m
    return hi
C=lambda b:(1+b)/(1-b)*((1+b*b)*log(1+b)/b-b*log(b))
F=lambda r:-log(r)-3*C(r)
print("== Main theorem constants")
for name,p in (("0.058",mpf('0.058')),("0.0594",mpf('0.0594')),("0.05949",mpf('0.05949')),("1/46",mpf(1)/46),("2^-13",mpf(2)**-13),("2^-14",mpf(2)**-14),("0.030",mpf('0.03')),("1/4097",mpf(1)/4097)):
    r=phinv(p); print(name,"r=",mp.nstr(r,8),"F=",mp.nstr(F(r),8))
lo,hi=mpf('0.05'),mpf('0.07')
for _ in range(80):
    m=(lo+hi)/2
    if F(phinv(m))>0: lo=m
    else: hi=m
print("end point p*:",mp.nstr(lo,10),"r*",mp.nstr(phinv(lo),10))
# monotonicity of C and w phi'(w) on (0,1/4], F on (0,1/4]
g=[mpf(i)/4000 for i in range(1,1001)]
wp=lambda w:2*w*(1-w)/((1+w)*(1+w*w))
print("C increasing",all(C(g[i])<C(g[i+1]) for i in range(999)),"w phi' increasing",all(wp(g[i])<wp(g[i+1]) for i in range(999)),"F decreasing",all(F(g[i])>F(g[i+1]) for i in range(999)))
print("C(0.0305)*3=",mp.nstr(3*C(mpf('0.0305')),8),"r(0.058)<=0.0299:",phinv(mpf('0.058'))<=mpf('0.0299'))
for L in (255,256,257,1000):
    z=-log(mpf('0.0299')); c=mpf('3.486')
    print("H7 L",L,"z_L",mp.nstr(z,8),"need",mp.nstr(mpf('0.01')+c*(1+mpf(1)/L),8),"rL e^(c/L)",mp.nstr(mpf('0.0299')*exp(c/L),6),"ok",z>=mpf('0.01')+c*(1+mpf(1)/L) and mpf('0.0299')*exp(c/L)<mpf('0.0305'))
print("(1-r^2)log(1/r) at 1/4:",mp.nstr((1-mpf(1)/16)*log(4),6))
print("== couplings")
C0=lambda N:12*pi**2/(11*N*N)
print("C0 SU2,SU3",mp.nstr(C0(2),7),mp.nstr(C0(3),7),"3/2:",mp.nstr(1.5*C0(2),8),mp.nstr(1.5*C0(3),7),"18pi^2/44",mp.nstr(18*pi**2/44,8))
k=2/(3*C0(2)); print("kappa>",mp.nstr(k,8),"d>",mp.nstr(k*log(2),8),"one loop",mp.nstr(log(2)/C0(2),8),"log2/.172",mp.nstr(log(2)/mpf('.172'),7),"room .172 %",mp.nstr(100*(mpf('.172')/(k*log(2))-1),4),"room .18 %",mp.nstr(100*(mpf('.18')/(k*log(2))-1),4))
print("0.91-0.3626 in units .1717:",mp.nstr((mpf('0.91')-mpf('.3626'))/mpf('.1717'),5))
print("453:",[ (n,mp.nstr(2*exp(-mpf(n)/100),8),2*exp(-mpf(n)/100)<=mpf(1)/46) for n in (452,453)], "1/46",mp.nstr(mpf(1)/46,8))
print("== Lemma 3.1")
s=phinv(mpf(1)/46); print("s(1/46)",mp.nstr(s,8),"90s",mp.nstr(90*s,8),"e^-0.01095",mp.nstr(exp(-mpf('.01095')),8),"-log(90*.01099)",mp.nstr(-log(90*mpf('.01099')),8))
ga=mpf('.01095')
print("k=6,7 P bound",[mp.nstr(exp(-ga*2**j)/45,6) for j in (6,7)],"1/108",mp.nstr(mpf(1)/108,6))
print("k=10 D",mp.nstr(mpf(2431)/2025*exp(-ga*1024),6),"2431/2025",mp.nstr(mpf(2431)/2025,6),"2^-13",mp.nstr(mpf(2)**-13,6),"1/6912",mp.nstr(mpf(1)/6912,6),"30e^-12.5",mp.nstr(30*exp(-mpf('12.5')),6))
print("e^-0.058",mp.nstr(exp(-mpf('.058')),6),"-log(1-1/48)",mp.nstr(-log(1-mpf(1)/48),6),"192*46",192*46)
print("== (b) constants")
from itertools import combinations_with_replacement as cwr
def parts(n,m=None):
    m=m or n
    if n==0: yield []; return
    for a in range(min(n,m),0,-1):
        for r in parts(n-a,a): yield [a]+r
def K(q):
    t=0
    for pa in parts(q+1):
        c=1
        for part in set(pa): c*=math.comb(q+pa.count(part)-1,pa.count(part))
        t+=c
    return t
for q in (1,2,3):
    B=q+K(q)-1; A=mpf(3)*mpf(9)**B*mpf(2*q*(q+1))**(q+1); tau=mpf(2*q)**(-(q+1))*A**-6
    print("q",q,"K",K(q),"B",B,"tau",mp.nstr(tau,4))
print("== section 8")
print("theta=pi: 4log(4/3)=",mp.nstr(4*log(mpf(4)/3),6))
th=mpf('0.0444'); 
for p in ('0.0444','0.04445','0.0445','0.04439','0.04424','0.04397','0.04412','0.02171'):
    r=phinv(mpf(p)); print("P(2)<=",p,"r",mp.nstr(r,7))
