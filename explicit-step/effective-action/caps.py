#!/usr/bin/env python3
"""Constants of Theorems 2 to 4 of EFFECTIVE.md in ball arithmetic (python-flint).  Input from flat.py: rho0, B1.  Planted wrong constants must be refused."""
from flint import arb, ctx
ctx.prec=160; ok=True
q=lambda s: arb(s); f=lambda x,n=4: arb(x).str(n,radius=False)
def need(name,c,txt='',planted=False):
    global ok; g=bool(c)!=planted; ok&=g; print(('PASS ' if g else 'FAIL ')+('(planted, refused) ' if planted else '')+name+(': '+txt if txt else ''))
def zeta(x): return 2*(-x).exp()*x.bessel_i(arb(1))/x
RHO0,B1=q('0.7062'),q('40.93')
def up(x): return arb(x.mid()+x.rad())
def data(d,r):
    X=d+4*r; Xo=d+2*r; Lam=4*(2*r).cos()-8*(X+X*X/2)-Xo**2-q(2)/3*r*(8*X+2*Xo)
    kap=lambda x: B1*d+5*RHO0*d*d+RHO0*((4*x).exp()*264*x*x+8*x*x+8*(2*x).exp()*d*x)
    x0=None
    for i in range(1,400):                      # smallest grid point with 2 rho0 d <= (1-kappa(x)) x
        x=arb(i)/10000
        if x<=r and 2*RHO0*d<=(1-kap(x))*x and kap(x)<1: x0=x; break
    if x0 is None: return None
    xs=up(2*RHO0*d/(1-kap(x0))); rho=up(RHO0/(1-kap(xs))); return X,Xo,Lam,xs,rho,kap(xs),x0
# rate m = 0.2 per block spacing: weighted flat norm, weighted transport error, one hop e^m per local factor
MU=q('0.2'); RHOM,BM=q('1.1194'),q('83.95')
def rho_w(d,r,xs):
    x=xs; k=BM*d+5*RHOM*d*d+MU.exp()*RHOM*((4*x).exp()*264*x*x+8*x*x+8*(2*x).exp()*d*x); return RHOM/(1-k) if k<1 else None
def caps(d,r,b,decay=False):
    D=data(d,r)
    if D is None: return None
    X,Xo,L,xs,rho,k,_=D
    if not L>0: return None
    e=lambda n:(n*r).exp(); N4=544*e(4); N3s=N4*xs+8*e(2)*d; G=4*r+2*Xo+8*X; v=3/(b*L)
    def step(M1):                               # new bound for M1 = sup |E eta_l| if the old one holds
        M2=v+M1*M1; M4=M2*M2+4*M2/(b*L); s=q('0.8')*r-xs-M2.sqrt()
        if not s>0: return None
        phi=(q('7.5')/r+b*G)*(-b*L*s*s/2).exp()
        return rho*(N3s*M2/2+N4*(M2*M4).sqrt()/6+(q('2.7')*(xs+M2.sqrt())+phi)/b),M2,M4,phi
    m=None
    for i in range(1,4000):                     # m with step(2m) <= m
        t=arb(i)/(4*b); o=step(2*t)
        if o is None: return None
        if o[0]<=t: m=t; break
    if m is None: return None
    _,M2,M4,phi=step(m); out={}
    gm=4*e(1)+128*e(2)*xs; ge=12*e(1); g={'m':gm if gm>ge*0 else gm,'e':ge}; n2={'m':136*e(2),'e':24*e(2)}; n3={'m':528*e(3),'e':48*e(3)}
    row={'m':q('45.52')*e(2),'e':(12*(2*e(2))**2+0).sqrt()}; f1={'m':4*e(1)+128*e(2)*xs,'e':12*e(1)}
    rw=rho_w(d,r,xs) if decay else rho
    if rw is None: return None
    h=MU.exp() if decay else arb(1); Lw=L-26*(MU.cosh()-1) if decay else L
    al={t:h*rw*g[t] for t in g}; g2={'m':arb(6).sqrt()*e(1)+128*e(2)*xs,'e':arb(12).sqrt()*e(1)}; ai={t:h*g2[t]/Lw for t in g}    # |alpha|_1 and |alpha|_inf <= |g|_2/Lambda
    E1={t:b*g[t]*m+n2[t]*b*M2/2 for t in g}
    def dr(t): return M2.sqrt()*(row[t]+al[t]*(N4*xs+8*e(2)*d))+al[t]*(N4+8*e(2))*M4.sqrt()+q('2.7')*al[t]/b
    E2={}
    for s,t in (('m','m'),('m','e'),('e','e')):
        T0=h*b*(f1[s]*m+n2[s]*M2/2)
        Ta=h*ai[s]*(n2[t]*b*m+n3[t]*b*M2/2)
        Tb=h*ai[t]*((n2[s]+N3s*al[s])*b*m+(n3[s]+N4*al[s])*b*M2/2+q('2.7')*al[s])
        Tc=h*h*b*dr(s)*dr(t)/Lw
        Td=b*phi*(20*al[s]+al[t]*(20+2*al[s]*(G+3*r)))
        E2[s+t]=(T0+Ta+Tb+Tc+Td,T0,Ta+Tb,Tc,Td)
    return dict(L=L,xs=xs,rho=rho,k=k,m=m,M2=M2,phi=phi,E1=E1,E2=E2,al=al)
print('Theorem 2 (minimiser): delta, r: convexity Lambda, kappa, |xi*| <= x*, |H*^-1| <= rho')
for d,r in (('0.001','0.04'),('0.002','0.04'),('0.005','0.04'),('0.009','0.05')):
    D=data(q(d),q(r)); need('  delta = %s, r = %s'%(d,r),D is not None and D[2]>0 and D[3]<q(r),'Lambda %s, kappa %s, x* = %s = %s delta, rho = %s'%(f(D[2]),f(D[5]),f(D[3]),f(D[3]/q(d)),f(D[4])))
need('  delta = 0.012',data(q('0.012'),q('0.05')) is not None,planted=True)
print('Theorem 4 (caps of order b^0): V regular (delta) everywhere, links t <= r.  E2 for pairs of links (m,m), (m,e), (e,e)')
for d,r,b in (('0.005','0.04','50000'),('0.005','0.04','100000'),('0.005','0.04','1000000'),('0.002','0.04','100000'),('0.002','0.04','1000000'),('0.0005','0.04','100000000')):
    c=caps(q(d),q(r),q(b)); w=caps(q(d),q(r),q(b),True)
    need('  delta = %s, b = %s'%(d,b),c is not None and w is not None,'' if c is None else 'b|E eta| <= %s, b E|eta|^2 <= %s, boundary flux %s; E1 (m,e) = %s, %s; E2 = %s, %s, %s; with decay rate 0.2: %s, %s, %s; E2(mm)/(10 b) = %s'%(f(c['m']*q(b)),f(c['M2']*q(b)),f(c['phi'],2),f(c['E1']['m'],3),f(c['E1']['e'],3),*(f(c['E2'][k][0],3) for k in ('mm','me','ee')),*(f(w['E2'][k][0],3) for k in ('mm','me','ee')),f(c['E2']['mm'][0]/10/q(b),2)))
need('  b = 5000 at delta = 0.005, r = 0.04',caps(q('0.005'),q('0.04'),q(5000)) is not None,planted=True)
print('How often the hypotheses hold: P(plaquette action >= s0) <= min_nu e^(-nu s0) zeta(b-nu)/zeta(b) (ENERGY.md, Theorem A, quoted)')
def tail(b,s0): 
    x=b*s0; nu=b*(1-q('1.5')/x) if x>2 else q(0); return (-nu*s0).exp()*zeta(b-nu)/zeta(b)
for d,b in (('0.005','3700000'),('0.002','23000000')):
    c=q(d)/q('2.02'); need('  block plaquette above delta = %s at b = %s below 0.01 (6 fine plaquettes above delta/2.02)'%(d,b),6*tail(q(b),c*c/2)<q('0.01'),f(6*tail(q(b),c*c/2),3))
for r,b in (('0.04','40000'),('0.04','100000')): print('  P(link angle >= %s) at b = %s: <= %s'%(r,b,f(tail(q(b),2*q(r).sin()**2),3)))
D=data(q('0.005'),q('0.04')); Lm=D[2]-26*(MU.cosh()-1); e1=q('0.04').exp(); gm=arb(6).sqrt()*e1+128*e1*e1*D[3]; ge=arb(12).sqrt()*e1; top=gm if gm>ge else ge
need('local classical part: |g_j|_2 |g_k|_2 e^(2m)/Lambda_m < 11',top*top*(2*MU).exp()/Lm<11,f(top*top*(2*MU).exp()/Lm))
C=arb(150).sqrt()*20*27**2*(3*MU).exp()/Lm+20*(2*MU).exp(); need('Theorem 4: C < 1.7e5',C<170000,f(C)); need('Theorem 4: C < 1.4e5',C<140000,planted=True)
print('RESULT','OK' if ok else 'NOT OK')
