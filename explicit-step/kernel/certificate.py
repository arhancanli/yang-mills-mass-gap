#!/usr/bin/env python3
"""Ball arithmetic (python-flint, 200 bits) for the constants of KERNEL.md. Planted wrong constants must be refused."""
from flint import arb, ctx
ctx.prec=200; ok=True
Q=lambda p,q=1: arb(p)/arb(q); pi=arb.pi()
def need(name,cond,txt='',planted=False):
    global ok; good=bool(cond) if not planted else not bool(cond); ok&=good
    print(('PASS ' if good else 'FAIL ')+('(planted, refused) ' if planted else '')+name+(': '+txt if txt else ''))
f=lambda x,n=5: arb(x).str(n,radius=False)
w4=lambda th: 1-th.cos()+2*(th/2).sin()
# 1. omega_4
good=True
for i in range(1,63):
    th=Q(i,20); x=(pi-th)/4; good&=bool((th.sin()*x.cos()/x.sin()-w4(th)).contains(0)); ph=(pi-th)/2
    for a in range(4):          # row a of the 4x4 matrix applied to z_b = e^{i b ph}
        re=th.cos(); im=arb(0)
        for b in range(4):
            if b!=a: y=th*(1 if b>a else -1)+ph*(b-a); re+=y.cos(); im+=y.sin()
        good&=bool((re+w4(th)).contains(0)) and bool(im.contains(0))
need('1 omega_4 = 1-cos+2 sin(th/2) = -(eigenvalue), 62 angles',good)
# 2. star region
g=lambda h: 4*(1-h.sqrt()-h)
need('2 star action h = 0.38: 4(1-sqrt h-h) > 0',g(Q(38,100))>0,f(g(Q(38,100)))); need('2 h = 0.39',g(Q(39,100))>0,planted=True)
print('     h: lower bound of D:',', '.join('%s: %s'%(f(h,2),f(g(h),3)) for h in (Q(1,100),Q(1,20),Q(1,10),Q(1,5),Q(3,10))))
# 3. caps
def caps(r):
    s0=1-(2*r).cos(); sV=s0+2*r*r*w4(6*r); tau=(1-sV).acos(); X=tau+4*r
    return s0,tau,4-8*(X+X*X/2)-(6*r)**2-8*r*r
zeta=lambda x: 2*(-x).exp()*x.bessel_i(arb(1))/x
def eps(b,s0,N=256):
    b0=3/(4*s0); x=Q(1,N); c=1-x; L=lambda y: zeta(y).log()
    return (-(b-b0)*s0+c/2*(L(2*b0/c)+5*L(2*b/c))-(3+x)*L(6*b)).exp()
print('3 caps: pin angle 2r, block plaquette cap tau, D >= Lambda, K = 4 + b Lambda; irregular links <= 25 eps < 0.01 for b >= b* (Wilson input)')
for r,b,L in [(Q(2,100),Q(20500),Q(294,100)),(Q(3,100),Q(9100),Q(233,100)),(Q(4,100),Q(5150),Q(167,100)),(Q(5,100),Q(3300),Q(96,100)),(Q(55,1000),Q(2720),Q(58,100)),(Q(6,100),Q(2290),Q(18,100))]:
    s0,tau,lam=caps(r); e=eps(b,s0)
    need('  r = %s'%f(r,3),lam>L and 25*e<Q(1,100) and b*s0>Q(46,10),'tau %s, Lambda %s, b* = %s, 25 eps = %s'%(f(tau,4),f(lam,4),f(b,6),f(25*e,3)))
need('  Lambda > 0 at r = 0.063',caps(Q(63,1000))[2]>0,f(caps(Q(63,1000))[2],4),planted=True)
need('  b* = 3000 at r = 0.05',25*eps(arb(3000),caps(Q(5,100))[0])<Q(1,100),f(25*eps(arb(3000),caps(Q(5,100))[0]),3),planted=True)
# 4. decay
print('4 decay per block spacing: 26(cosh m - 1) <= Lambda/2; |xi| <= C sin(tau_e), C = 2 sqrt3 coth(m)^2/(Lambda - 26(cosh m - 1))')
for r,m,C in ((Q(1,100),Q(35,100),17),(Q(3,100),Q(27,100),37),(Q(4,100),Q(22,100),71)):
    lam=caps(r)[2]; rest=lam-26*(m.cosh()-1); c=2*arb(3).sqrt()*(m.cosh()/m.sinh())**2/rest
    need('  r = %s, m = %s'%(f(r,3),f(m,3)),rest>=lam/2 and c<C,'Lambda left %s, C = %s < %d'%(f(rest,4),f(c,4),C))
lam=caps(Q(3,100))[2]; need('  m = 0.45 at r = 0.03',lam-26*(Q(45,100).cosh()-1)>=lam/2,planted=True)
# 5. repeated step, smooth fields, delta = 1/100
d=Q(1,100); T=2*d/4; top=4*Q(13,10)*T
need('5 one sub-step: angle factor <= 1+2.2 th',((1+w4(3*top))/(1-(Q(11,10)*top)**2/12)).sqrt()<1+Q(22,10)*top,'at th = %s'%f(top,3))
need('  inside a cycle (1+2.2*5.2 T)^4 <= 1.3',(1+Q(22,10)*Q(52,10)*T)**4<Q(13,10),f((1+Q(22,10)*Q(52,10)*T)**4))
need('  all cycles exp(4*2.2*5.2*(2/3) delta) <= 2',(4*Q(22,10)*Q(52,10)*Q(2,3)*d).exp()<2)
k=1/(top/4).cos(); e=2*w4(3*top)/(1-top**2/12)+(k*(1+k)/2-1); need('  energy factor of one sub-step <= 1+7 th',e<7*top,'%s < %s'%(f(e,4),f(7*top,4)))
need('  total 4*7*5.2*(2/3) <= 98',4*7*Q(52,10)*Q(2,3)<98); need('  total <= 90',4*7*Q(52,10)*Q(2,3)<90,planted=True)
kk=arb(2).sqrt(); need('  all fields: kappa(1+kappa)/2 + 2 pi^2 < 21.5',kk*(1+kk)/2+2*pi*pi<Q(215,10),f(kk*(1+kk)/2+2*pi*pi))
print('RESULT','OK' if ok else 'NOT OK')
