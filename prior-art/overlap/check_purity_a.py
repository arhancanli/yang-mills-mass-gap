# Program A. Ball arithmetic (python-flint arb, 200 bits). Re-derived from the written lemmas, no code of the draft used.
# phi(r)=2log(1+r)-log(1+r^2); C(b)=(1+b)/(1-b)[(1+b^2)log(1+b)/b - b log b]; one step s->s+1: r -> (U^3(r))^u, u=1+1/s,
# U(r)=phi^-1(2u log(1+r)-log(1+r^(2u))), phi^-1(y)=(1-q)/(1+q), q=sqrt(2e^-y-1). Needs r<=1/4 and argument<log 2.
from flint import arb, ctx
import sys
ctx.prec=200
A=arb
def up(x): return x.mid()+x.rad()
def phi(r): return 2*(1+r).log()-(1+r*r).log()
def inv(y):
    assert y<A(2).log(); q=(2*(-y).exp()-1).sqrt(); return (1-q)/(1+q)
def C(b): return (1+b)/(1-b)*((1+b*b)*(1+b).log()/b-b*b.log())
def row(L,a,R,b,cc,mL):
    a,R,b,cc,mL=[A(x) for x in (a,R,b,cc,mL)]; c=3*cc; L=A(L)
    t=[phi(R)>a, cc>C(b), b<=A(1)/4, R*(c/L).exp()<b, -R.log()>mL+c*(1+1/L)]
    return all(bool(x) for x in t), [ (phi(R)-a).str(4,radius=False),(cc-C(b)).str(4,radius=False),(b-R*(c/L).exp()).str(4,radius=False),(-R.log()-mL-c*(1+1/L)).str(4,radius=False)]
print("1. analytic rows (margins: phi(R)-a, c/3-C(b), b-Re^(c/L), -logR-mL-c(1+1/L))")
for r in [(256,".058",".0299",".0305","1.162",".01"),(64,".055",".0283",".03","1.160",".03")]: print("  L>=%d a<=%s"%r[:2],*row(*r))
print("  must fail: a<=.0590 at L>=256:",row(256,".0590",".0299",".0305","1.162",".01")[0]," b=.0301:",row(256,".058",".0299",".0301","1.162",".01")[0]," c/3=1.150:",row(256,".058",".0299",".0305","1.150",".01")[0])
def barrier(s,r):   # largest certified m*s after which the analytic barrier closes, or None
    for b in ("0.01","0.02","0.03","0.0305"):
        b=A(b); c=3*C(b)
        if r*(c/s).exp()<b:
            m=-r.log()-c*(1+1/A(s))
            if m>0: return m/s
    return None
def run(L,a,smax=20000,strong=True):
    r=up(inv(A(a))); s=L; best=None
    while s<smax:
        if not r<A(1)/4: return None
        m=barrier(s,r)
        if m is not None and (not strong or r<A("1e-4")): return s,m*L
        u=1+1/A(s)
        for _ in range(3):
            if not r<=A(1)/4: return None
            y=2*u*(1+r).log()-(1+r**(2*u)).log()
            if not y<A(2).log(): return None
            r=up(inv(y))
        r=up(r**u); s+=1
    return None
print("2. single sizes, recursion then barrier: L, a, closing size, certified gap*L")
for L,a in [(1,"0.030"),(2,"0.025"),(2,"0.040"),(2,"0.044"),(3,"0.049"),(4,"0.052")]:
    x=run(L,a); print("  ",L,a,None if x is None else (x[0],float(x[1])))
print("   must fail: L=1 a=.035",run(1,"0.035")," L=4 a=.060",run(4,"0.060"))
bad=[];mn=9;mx=0
for L in range(4,64):
    x=run(L,"0.052")
    if x is None: bad.append(L)
    else: mn=min(mn,float(x[1])); mx=max(mx,x[0])
print("3. every L=4..63 at a<=0.052: failures",bad," least gap*L %.4f, largest closing size %d"%(mn,mx))
bad=[];mn=9
for L in range(1,64):
    x=run(L,"0.030")
    if x is None: bad.append(L)
    else: mn=min(mn,float(x[1]))
print("   every L=1..63 at a<=0.030: failures",bad," least gap*L %.4f"%mn)
# continuum: L->infinity. F(R)=-log R-3C(R), decreasing; root R*, p*=phi(R*); rate mu(p)=F(phi^-1(p))
def F(R): return -R.log()-3*C(R)
lo,hi=A("0.02"),A("0.04")
for _ in range(120):
    m=((lo+hi)/2).mid()
    if F(m)>0: lo=m
    else: hi=m
print("4. continuum limit of the method: R* =",lo.str(10,radius=False)," p* = phi(R*) =",phi(lo).str(10,radius=False),
      " t* = e^(p*/2)-1 =",((phi(lo)/2).exp()-1).str(8,radius=False)," TV* = 1-e^(-p*/4) =",(1-(-phi(lo)/4).exp()).str(8,radius=False))
for p in ("0.058","0.055","0.05","0.04","0.03"): print("   p<%s : gap*R0 > %s"%(p,F(inv(A(p))).str(6,radius=False)))
print("   p<1/46 :",F(inv(1/A(46))).str(6,radius=False),"  p<2^-13 :",F(inv(A(2)**-13)).str(6,radius=False),"  p<1/4097 :",F(inv(1/A(4097))).str(6,radius=False))
print("5. total variation: -4log(1-1/70)=",(-4*(1-1/A(70)).log()).str(6,radius=False),"<= .058 ; 1-e^(-.0145)=",(1-(-A(".0145")).exp()).str(6,radius=False),
      "; -4log(1-1/200)=",(-4*(1-1/A(200)).log()).str(6,radius=False))
print("6. consequence: 30e^(-12.5)=",(30*(-A("12.5")).exp()).str(6,radius=False),"< 2^-13 =",(A(2)**-13).str(6,radius=False),"< 1/6912 =",(1/A(6912)).str(6,radius=False))
print("RESULT A OK")
