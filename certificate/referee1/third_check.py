"""Third program for C2-C9 of CERTIFICATE.md, written from the text only (no code shared with the two author programs).
Method: midpoint rule in double precision with an explicit error bound for the integrals; the star inequality with ALL graphs A found by
brute force and B(A) minimised by brute force over the allowed choices; mpmath interval arithmetic for C2, C3, C5-C8.
usage: third_check.py ../params.json [key=value ...]"""
import sys,json,itertools,math
from fractions import Fraction as F
import numpy as np
from mpmath import iv,mpf,besseli,mp
iv.dps=40; mp.dps=40
P=json.load(open(sys.argv[1]))
for s in sys.argv[2:]:
    if '=' in s: k,v=s.split('='); P[k]=v
Q={k:F(str(v)) for k,v in P.items()}; I=lambda x: iv.mpf(x.numerator)/iv.mpf(x.denominator)
res=[]
def ck(n,ok,*v): res.append(bool(ok)); print("ok  " if ok else "FAIL",n,*v)
t,t1,lam,h,A,d,Y,b,kh,ki=[I(Q[k]) for k in("tau","tau1","lambda_hi","h","A","d","Y","b","kappa_h","kappa_i")]; T=int(P["T"])
up=lambda x: mpf(x.b)
# --- C2, for both tori L = T and L = 2T
def h4(L):
    L=iv.mpf(L); lowpsi=(1-1/L)**4*(iv.log(1+3*t**6)+iv.log(1+t**6))/6
    return 3*(iv.log(lam)/72+25*iv.log(2)/(72*L)-lowpsi)/iv.log(t1/t)
ck("C2",up(h4(T))<h.a and up(h4(2*T))<h.a, float(up(h4(T))),float(up(h4(2*T))))
pi=Y/(1+Y)
ck("C3",all((1-n*pi**2).a>=((1-pi)**(n*pi)).b for n in range(1,6)))
# C from the linear programme: exponents of (1+Y) and (1-pi) maximised over the vertices of 4 N0 + N1 <= 8, separately
C=(1+Y)*iv.mpf(max(up((1+Y)**2),up((1-pi)**(-8*(h+5*pi)))))/(1-h)**2
for L in (T,2*T):
    q=(1-1/iv.mpf(L))**2
    x=C*kh**q*iv.exp(A+d); y=C*ki**q*iv.exp(A+d)
    ck("C5 L=%d"%L,x.b<=(t*(1+Y)).a,"x C/(1+Y) =",float(up(x/(1+Y)))); ck("C6 L=%d"%L,y.b<=Y.a,"y C =",float(up(y)))
S=h+15*pi**2*(3*h+125*pi**3); ck("C7",(2*S).b<=A.a,"2S =",float(up(2*S)))
D=(16*6*iv.mpf(T)**4+6*iv.mpf(2*T)**4)*2*A*iv.exp(-d*T); ck("C8 with the constant of Theorem 1, 2e-8",D.b<=iv.mpf('2e-8').a,float(up(D)))
# --- star data at coupling interval [ba,bz]
N=100000; hh=math.pi/2/N; th=(np.arange(N)+.5)*hh; s=np.cos(th); w=np.sin(th)**2*4/math.pi*hh
def c0(x): return float(2*besseli(1,mpf(x))/mpf(x))
EPS=1e-13
def raw(x):
    c=c0(x); gh=np.sinh(x*s)/c; fi=np.cosh(x*s)/c-1; gi=np.abs(fi); chi=4*s*s-1
    # midpoint error: smooth part <= (length) hh^2/24 sup|F''|; |f_i| has one kink, that cell adds <= hh^2 sup|F'|. Crude sups for x<=1: |F''|<=60, |F'|<=20
    e=4/math.pi*(math.pi/2*hh**2/24*60+hh**2*20)+EPS
    return dict(c=c,mh=(gh@w),ch=(gh*chi)@w,nh=(gh*gh)@w,mi=gi@w,ci=(gi*chi)@w,ni=(gi*gi)@w,sh=math.sinh(x)/c,si=max(math.cosh(x)/c-1,1-1/c),e=e)
def data(ba,bz):
    a,z=raw(ba),raw(bz); e=max(a['e'],z['e'])
    # Lipschitz widening for chi_1 moments between ba and bz: |g(b)-g(bz)| <= sup |f(b)-f(bz)|, and int |chi_1| <= 1
    wd_h=max(math.sinh(bz)/a['c']-math.sinh(ba)/z['c'],0) if ba<bz else 0; wd_i=(math.cosh(bz)/a['c']-math.cosh(ba)/z['c']) if ba<bz else 0
    out=[]
    for m0,m1,c1,n2,top in ((a['mh'],z['mh'],abs(z['ch'])+wd_h,z['nh'],z['sh']),(a['mi'],z['mi'],abs(z['ci'])+wd_i,z['ni'],z['si'])):
        r=math.sqrt(n2+e-(m0-e)**2); out.append((m1+e,r,max((c1+e)/3,r/5),max(top-m0+e,m1+e)))
    return out
ED=list(itertools.combinations(range(4),2))
GR=[]        # every edge set in which no vertex has degree one
for m in range(1,64):
    a=[e for e in range(6) if m>>e&1]; dg=[sum(v in ED[e] for e in a) for v in range(4)]
    if 1 not in dg: GR.append((a,dg))
assert sorted(len(a) for a,_ in GR)==[3]*4+[4]*3+[5]*6+[6]
def B(a,dg,DD):
    m,r,sg,S=zip(*[DD[e] or (0,0,0,0) for e in range(6)]); pr=math.prod
    if len(a)==3: return min(pr(sg[e] if e==x else r[e] for e in a) for x in a)
    if len(a)==4: return min(pr(r[e] if e in x else sg[e] for e in a) for x in itertools.combinations(a,2))
    if len(a)==5:
        miss=[e for e in range(6) if e not in a][0]; lo=[v for v in ED[miss]]          # ends of the missing edge = vertices of degree 2
        hub=[e for e in a if not set(ED[e])&set(lo)][0]; val=S[hub]
        for v in lo: x,y=[e for e in a if v in ED[e]]; val*=min(r[x]*sg[y],r[y]*sg[x])
        return val
    return pr(r)
def star(DD): 
    on=[e for e in range(6) if DD[e]]
    return math.prod(DD[e][0] for e in on)+sum(math.prod(DD[e][0] for e in on if e not in a)*B(a,dg,DD) for a,dg in GR if set(a)<=set(on))
def allstar(DH,DI,KH,KI):
    worst=9; full=0
    for ty in itertools.product((0,1,2),repeat=6):     # all 728, no symmetry reduction
        if not any(ty): continue
        v=star([None if x==0 else DH if x==1 else DI for x in ty]); k=KH**ty.count(1)*KI**ty.count(2); r=k/v*(1-1e-12)
        if r<worst: worst,wt=r,ty
        if ty==(1,)*6: full=v
    return worst,wt,full
KH,KI,bb=float(Q["kappa_h"]),float(Q["kappa_i"]),float(Q["b"])
DH,DI=data(bb,bb); wr,wt,full=allstar(DH,DI,KH,KI); z=raw(bb)
ck("C4 all 728 types",wr>=1 and z['sh']<1 and z['si']<1,"smallest kappa-product/bound %.6f at type %s; full star %.8e < %.8e"%(wr,wt,full,KH**6))
print("     data half",["%.7f"%x for x in DH],"integer",["%.7f"%x for x in DI])
u=float(besseli(2,mpf(bb))/besseli(1,mpf(bb))); l6=(((np.sinh(bb*s)/z['c'])**6)@w)**(1/6)
print("     u=%.6f kappa_h/u=%.3f, L6 norm/u=%.3f, sup/u=%.3f"%(u,KH/u,l6/u,z['sh']/u))
b0=0.23; ck("C9a",math.sinh(b0)<KH-1e-9 and max(math.cosh(b0)-1,1-1/c0(b0))<KI-1e-9)
if 'noscan' not in sys.argv:
    x=b0; st=.02; n=0; mn=9; good=True          # bottom up, length adapted; consecutive intervals share their end point exactly
    while x<bb:
        y=min(x+st,bb); r=allstar(*data(x,y),KH,KI)[0]
        if r>=1: x=y; n+=1; mn=min(mn,r); st*=1.3
        else:
            st/=2
            if st<1e-6: good=False; break
    ck("C9b [0.23,b] covered",good,"%d intervals, smallest ratio %.6f, reached %.6f"%(n,mn,x))
    G=[raw(x) for x in np.linspace(.01,1.0,100)]; ok=all(y[k]>x[k] for x,y in zip(G,G[1:]) for k in("mh","nh","mi","ni","sh","si"))
    ck("quoted monotonicity in b of the six data, grid 0.01..1",ok)
    ck("I_(2j+1)/I_1 increasing (grid, j=1..6)",all(besseli(2*j+1,y)/besseli(1,y)>besseli(2*j+1,x)/besseli(1,x) for j in range(1,7) for x,y in zip([mpf(k)/10 for k in range(1,30)],[mpf(k)/10 for k in range(2,31)])))
print("RESULT","PASS" if all(res) else "REJECT")
