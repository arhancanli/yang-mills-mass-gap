"""Program A. Checks the inequalities (C1)-(C8) of CERTIFICATE.md in ball arithmetic (python-flint, 200 bits).
The layer eigenvalue comes from code/z2_layer.c. usage: cert_a.py params.json [key=value ...] (overrides = planted inputs)"""
import sys,json,subprocess,os,re
from fractions import Fraction as F
from flint import arb,fmpq,ctx
ctx.prec=200
here=os.path.dirname(os.path.abspath(__file__)); P=json.load(open(sys.argv[1]))
plant=0
for s in sys.argv[2:]:
    k,v=s.split("=")
    if k=="plant": plant=int(v)
    else: P[k]=v
def A_(s): f=F(str(s)); return arb(fmpq(f.numerator,f.denominator))
b,tau,tau1,lam,h,A,d,Y=[A_(P[k]) for k in ("b","tau","tau1","lambda_hi","h","A","d","Y")]; T=int(P["T"])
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
nh=((c0(2*b)-1)/2).sqrt()/c0(b); ni=((c0(2*b)+1)/(2*c0(b)**2)-1).sqrt()
ck("C4 sup norms of f_h, f_i <= 1",b.sinh()/c0(b)<1 and b.cosh()/c0(b)-1<1)
q=(1-1/L)**2; x0=nh**q*(A+d).exp(); y0=ni**q*(A+d).exp()
ck("C5 x0*C <= tau*(1+Y)",x0*C4<tau*(1+Y),(x0*C4/(1+Y)).str(8)); ck("C6 zeta0*C <= Y",y0*C4<Y,(y0*C4).str(8))
S=h+15*pi**2*(3*h+125*pi**3); ck("C7 2*S <= A",2*S<A,(2*S).str(8))
D=384*A*L**4*(-d*L).exp(); ck("C8 |D(T;b)| <= 1/46",D<arb(1)/46,D.str(5))
print("norms ||f_h||_2 = %s ||f_i||_2 = %s C = %s"%(nh.str(8),ni.str(8),C4.str(8)))
print("RESULT","PASS" if all(R) else "REJECT","b =",P["b"])
