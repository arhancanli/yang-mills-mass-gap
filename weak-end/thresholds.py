"""Threshold arithmetic for CONSTANTS.md. x=log beta, y=log x. SU(2): b=11*8/(24 pi^2).
All unspecified constants set to the most favourable value unless a line says otherwise,
so every number is a LOWER bound on what the cited inequality needs."""
import math
def b_of(CA): return 11*CA/(24*math.pi**2)
def last_fail(f,lo=0.7,hi=60.,n=600000):
    """largest y in [lo,hi] where f(y)<0, i.e. inequality fails; holds for all y above"""
    last=None
    for i in range(n+1):
        y=lo+(hi-lo)*i/n
        if f(y)<0: last=y
    return last
def show(name,y):
    if y is None: print(f"{name:66s} never fails on range"); return
    x=math.exp(y); print(f"{name:66s} y>={y:7.3f}  log beta>={x:10.4g}  beta>=10^{x/math.log(10):.4g}")
print("b(SU2)=%.4f b(SU3)=%.4f"%(b_of(8),b_of(18)))
for j in (4,5,6):
    for CA,n in((8,'SU2'),(18,'SU3')):
        b=b_of(CA); lL=max(4/b,j*j); print(f"(16.6) {n} j={j}: log L >= {lL:.2f}*(c_beta+1), L>=10^{lL/math.log(10):.2f}")
print("--- literal schedule r=x^2, varpi=exp(y^2), t=beta^-1/2 varpi")
show("t<1",last_fail(lambda y:.5*math.exp(y)-y*y))
show("r>=1e5 (path cut r/1e5 at least one fine unit, p114)",math.log(math.sqrt(1e5)))
show("tails: exp(-c r/1e5)<=beta^-5/2, c=1 (p114,p185)",math.log(2.5e5))
show("p118: r^4 t/t_large<1, t_large=ghat^.98",last_fail(lambda y:.01*math.exp(y)-8*y-y*y))
show("p47: t'^3<ghat^(11/5), polynomial factor set to 1",last_fail(lambda y:.4*math.exp(y)-3*y*y))
for C in (1,2,4,8,12,20,50,100):
    show(f"p47: (1+r+varpi)^{C} g^3<ghat^(11/5), C_L=1",last_fail(lambda y:.4*math.exp(y)-C*(math.log(1+math.exp(2*y)+math.exp(y*y)) if y<25 else y*y)))
for lL in (math.log(3),16.):
    K=math.log(4*20**4*3/2*8)+4*lL
    show(f"p138: frozen links 4(20r)^4L^4, 3/2 log beta each<varpi^2/8, logL={lL:.1f}",last_fail(lambda y:2*y*y-(8*y+y+K)))
for M in (1,4,12,100):
  for cb in (0,9):
    j=4; lL=max(4/b_of(8),j*j)*(cb+1); print(f"p195 loop delay: M_pow={M} c_beta={cb}: y>={math.sqrt(j*j*M*4*lL):.1f}")
print("--- p217: sum_m (B+b m log3)^(-1.1+e+n)<1e-3 c*, c*=1")
for en in (0,.02,.05):
    b=b_of(8)*math.log(3); p=.1-en; print(f" eps+nu={en}: beta>=10^{math.log10(1e3/(b*p))/p:.1f}")
print("--- re-tuned schedule (ours): r=(5/2)log beta/mu ; varpi^2=8*4(20r)^4 L^4 (3/2)log beta ; t=g varpi")
for L in (3,math.exp(16)):
  for mu,mn in((1e-5,'cut 1e-5'),(1/25,'window 1/25'),(1,'rate 1')):
    def lv2(x,h=20): r=2.5*x/mu; return math.log(8*4*1.5*x)+4*math.log(h*r)+4*math.log(L)
    a=next(x for x in (i*.5 for i in range(8,8000)) if x>lv2(x)+2*math.log(2.5*x/mu))
    c=next(x for x in (i*.5 for i in range(8,8000)) if .4*x>1.5*lv2(x))
    print(f" L={L:9.3g} {mn:12s}: r t<1 needs beta>=10^{a/2.302585:.0f};  t^3<g^(11/5) needs beta>=10^{c/2.302585:.0f}")
print("--- best case (ours): varpi^2=12 log beta, r=2.5 log beta/log 2, L=3")
f=lambda x:x>math.log(12*x)+2*math.log(2.5/math.log(2)*x); g=lambda x:.4*x>1.5*math.log(12*x)
for n,h in(('r t<1',f),('t^3<g^(11/5)',g)):
    x=next(i*.1 for i in range(50,2000) if all(h(j*.1) for j in range(i,i+300))); print(f" {n}: beta>=10^{x/math.log(10):.1f}")
x=2.1e5/math.log(2); print(f"row 17: log beta>={x:.4g}, beta>=10^{x/math.log(10):.3g}")
for lL in (math.log(3),16): B=math.log(8)+4*lL; print(f"row 23, C=4, C_L=L^4, logL={lL:.1f}: y>={(8+math.sqrt(64+8*B))/4:.2f}")
for k in (6,20,50,94,150):
    X=k*math.log(10); v=math.log(X)**2; print(f"section 4: beta=10^{k}: t=10^{(v-X/2)/math.log(10):.1f}, t^3/cap=10^{(3*v-.4*X)/math.log(10):.1f}")
