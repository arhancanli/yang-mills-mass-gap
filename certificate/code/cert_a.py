"""Program A. Checks the inequalities (C1)-(C8) of CERTIFICATE.md in ball arithmetic (python-flint, 200 bits).
The layer eigenvalue comes from code/z2_layer.c. usage: cert_a.py params.json [key=value ...] (overrides = planted inputs)"""
import sys,json,subprocess,os,re
from fractions import Fraction as F
from flint import arb,acb,fmpq,ctx
import itertools
ctx.prec=200
here=os.path.dirname(os.path.abspath(__file__)); P=json.load(open(sys.argv[1]))
plant=0
for s in [t for t in sys.argv[2:] if '=' in t]:
    k,v=s.split("=")
    if k=="plant": plant=int(v)
    else: P[k]=v
def A_(s): f=F(str(s)); return arb(fmpq(f.numerator,f.denominator))
b,tau,tau1,lam,h,A,d,Y,kh,ki=[A_(P[k]) for k in ("b","tau","tau1","lambda_hi","h","A","d","Y","kappa_h","kappa_i")]; T=int(P["T"])
R=[]
def ck(n,ok,val=""): R.append(bool(ok)); print(("ok   " if ok else "FAIL ")+n,val)
key="223 %s plant%d"%(P["tau1"],plant); cache=os.path.join(here,"..","out","lambda_a.json")
C=json.load(open(cache)) if os.path.exists(cache) else {}
if key not in C:
    out=subprocess.run([os.path.join(here,"..","out","z2_layer"),"2","2","3","10",str(plant),repr(float(F(P["tau1"])))],capture_output=True,text=True).stdout
    C[key]=re.search(r"lambda in \[[^,]*, ([\d.]+)\]",out)[1]; json.dump(C,open(cache,"w"))
ck("C1 lambda_max(tau1) <= lambda_hi",A_(C[key])+A_("1/1000000000")<lam,C[key])
def c0(t): return 2*t.bessel_i(arb(1))/t
one=arb(1); L=arb(T)
low=(1-1/L)**4/6*((1+3*tau**6).log()+(1+tau**6).log())
hh=3*(lam.log()/72+25*arb(2).log()/(72*L)-low)/(tau1/tau).log()
ck("C2 touching probability bound <= h",hh<h,hh.str(8))
pi=Y/(1+Y); ck("C3 1-n pi^2 >= (1-pi)^(n pi), n=1..5",all(1-n*pi**2>(1-pi)**(n*pi) for n in range(1,6)))
K=(1+Y)**2; K2=(1-pi)**(-8*(h+5*pi)); C4=(1+Y)*(K if K>K2 else K.max(K2))/(1-h)**2
# Lemma 2: data (mean m, L2 norm rho of g-m, operator bound sig, sup bound sup) for g_h=|f_h|, g_i=|f_i|; s=cos(t), weight (2/pi) sin^2 t
E6=list(itertools.combinations(range(4),2)); SUBS=[]
for r in range(3,7):
    for a in itertools.combinations(range(6),r):
        dg=[sum(v in E6[e] for e in a) for v in range(4)]
        if 1 not in dg: SUBS.append((a,dg))
def mn(l):
    r=l[0]
    for x in l[1:]: r=r.min(x)
    return r
def prod(l):
    r=arb(1)
    for x in l: r*=x
    return r
def Bd(a,dg,D):
    if len(a)==3: return mn([D[a[i]][2]*prod(D[a[j]][1] for j in range(3) if j!=i) for i in range(3)])
    if len(a)==4: return mn([prod(D[e][1] if e in c else D[e][2] for e in a) for c in itertools.combinations(a,2)])
    if len(a)==5:
        hub=[e for e in a if all(dg[v]==3 for v in E6[e])][0]; val=D[hub][3]
        for v in range(4):
            if dg[v]==2:
                x,y=[e for e in a if e!=hub and v in E6[e]]; val*=mn([D[x][1]*D[y][2],D[x][2]*D[y][1]])
        return val
    return prod(D[e][1] for e in a)
import math
CLS={}
for ty in itertools.product((0,1,2),repeat=6):      # one representative per class under permutations of the four links
    key=min(tuple(ty[E6.index(tuple(sorted((q_[a],q_[b_]))))] for a,b_ in E6) for q_ in itertools.permutations(range(4)))
    CLS.setdefault(key,0); CLS[key]+=1
def star(ba,bz):      # valid for every coupling in [ba,bz]: monotone quantities at the end points, the first moment of |f_i| chi_1 with a ball
    pi_=arb.pi(); HALF=pi_/2; tol=arb(2)**-50
    def integ(f,lo,hi): return acb.integral(lambda z,_:f(z),acb(lo),acb(hi),rel_tol=tol,abs_tol=tol).real*4/pi_
    ca,cz=c0(ba),c0(bz); up=lambda x:arb(x.upper()); dn=lambda x:arb(x.lower())
    gh=lambda b,c,w:integ(lambda z:(acb(b)*z.cos()).sinh()/acb(c)*z.sin()**2*w(z.cos()),arb(0),HALF)
    one_=lambda c:acb(1); four=lambda c:4*c*c
    mh0,mh1=dn(gh(ba,ca,one_)),up(gh(bz,cz,one_)); s0,s1=dn(gh(ba,ca,four)),up(gh(bz,cz,four))
    def fi(b,c,w):
        cut=(c.acosh()/b).acos(); F_=lambda z:((acb(b)*z.cos()).cosh()/acb(c)-1)*z.sin()**2*w(z.cos())
        return integ(F_,arb(0),cut)-integ(F_,cut,HALF)
    mi0,mi1=dn(fi(ba,ca,one_)),up(fi(bz,cz,one_))
    if ba is bz: c1i=fi(bz,cz,lambda c:4*c*c-1)
    else:       # |f_i(b)| and |f_i(bz)| differ pointwise by at most sup |f_i(b)-f_i(bz)| <= (cosh bz/ca - 1) - (cosh ba/cz - 1); int |chi_1| <= 1
        c1i=abs(fi(bz,cz,lambda c:4*c*c-1))+(bz.cosh()/ca-ba.cosh()/cz)
    n2h=(c0(2*bz)-1)/2/cz**2; n2i=(c0(2*bz)+1)/(2*cz**2)-1
    mx=lambda x,y:x.max(y)
    def dat(m0,m1,c1,n2,top): r=up((n2-m0*m0).sqrt()); return m1,r,up(mx(c1/3,r/5)),up(mx(top-m0,m1))
    DH=dat(mh0,mh1,mx(abs(s1-mh0),abs(s0-mh1)),n2h,bz.sinh()/cz); DI=dat(mi0,mi1,abs(c1i),n2i,mx(bz.cosh()/cz-1,1-1/cz))
    good=True; full=None
    for ty in CLS:
        D={e:(DH if t==1 else DI) for e,t in enumerate(ty) if t}
        if not D: continue
        tot=prod(D[e][0] for e in D)
        for a,dg in SUBS:
            if all(e in D for e in a): tot+=prod(D[e][0] for e in D if e not in a)*Bd(a,dg,D)
        good&=bool(tot<=kh**ty.count(1)*ki**ty.count(2))
        if ty==(1,)*6: full=tot
    return good and bool(bz.sinh()/cz<1 and bz.cosh()/cz-1<1),full,DH,DI
good,full,DH,DI=star(b,b)
ck("C4 sup norms <= 1 and star inequality for all 728 types",good,"full star %s < %s"%(full.str(8),(kh**6).str(8)))
# C9: the same kappa for every smaller coupling: sup norms up to b0 = 0.23, balls from b0 to b
b0=A_("23/100"); ck("C9a sup norms of f_h, f_i at 0.23 <= kappa_h, kappa_i",b0.sinh()<kh and b0.cosh()-1<ki)
if "noscan" not in sys.argv:
    prec=ctx.prec; ctx.prec=80; n=0; z=F(P["b"]); step=F(1,2000); fine=True
    while z>F(23,100) and fine:
        a=max(F(23,100),z-step)
        if star(arb(fmpq(a.numerator,a.denominator)),arb(fmpq(z.numerator,z.denominator)))[0]: n+=1; z=a; step*=2
        else: step/=2; fine=step>F(1,10**6)
    ctx.prec=prec; ck("C9b star inequality on [0.23, b]",fine,"%d intervals"%n)
q=(1-1/L)**2; x0=kh**q*(A+d).exp(); y0=ki**q*(A+d).exp()
ck("C5 x0*C <= tau*(1+Y)",x0*C4<tau*(1+Y),(x0*C4/(1+Y)).str(8)); ck("C6 zeta0*C <= Y",y0*C4<Y,(y0*C4).str(8))
S=h+15*pi**2*(3*h+125*pi**3); ck("C7 2*S <= A",2*S<A,(2*S).str(8))
D=384*A*L**4*(-d*L).exp(); ck("C8 |D(T;b)| <= 2e-8",D<A_("1/50000000"),D.str(5))
print("star data (m,rho,sig,sup) half:",[x.str(7,radius=False) for x in DH],"integer:",[x.str(7,radius=False) for x in DI],"C",C4.str(8,radius=False))
print("RESULT","PASS" if all(R) else "REJECT","b =",P["b"])
