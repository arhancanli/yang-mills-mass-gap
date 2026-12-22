#!/usr/bin/env python3
"""Referee 1: tail numbers, plaquette trees, caps, rates, and a better star constant (mpmath, 40 digits; trees exact)."""
import mpmath as mp, itertools, numpy as np
mp.mp.dps=40; ok=True
def say(n,g,t):
    global ok; ok&=bool(g); print(('PASS ' if g else 'FAIL ')+n+': '+t)
# 1 a set of 3(N-1) plaquettes that are independent Haar elements: start from a tree plus four winding links, each new plaquette has exactly one new link
for L in (2,4):
    N=L**4; idx=lambda x:int(np.ravel_multi_index(tuple(c%L for c in x),(L,)*4)); un=np.eye(4,dtype=int); known=set()
    for x in itertools.product(range(L),repeat=4):
        for m in range(4):
            if all(c==0 for c in x[m+1:]) and (x[m]<L-1 or all(c==0 for c in x)): known.add((m,idx(x)))
    for m in range(4): known.add((m,idx([L-1 if k==m else 0 for k in range(4)])))
    start=len(known)
    pl=[frozenset([(m,idx(x)),(n,idx(np.array(x)+un[m])),(m,idx(np.array(x)+un[n])),(n,idx(x))]) for x in itertools.product(range(L),repeat=4) for m in range(4) for n in range(m+1,4)]; cnt=0; ch=True
    while ch:
        ch=False
        for p in pl:
            z=p-known
            if len(z)==1: known|=z; cnt+=1; ch=True
    say('1 side %d'%L,cnt==3*(N-1) and len(known)==4*N,'%d + %d links, %d independent Haar plaquettes = 3(N-1) = %d'%(start-4,4,cnt,3*(N-1)))
# 2 tail
z=lambda x:2*mp.exp(-x)*mp.besseli(1,x)/x
say('2 zeta(x) = int exp(-x(1-Re q))',abs(z(mp.mpf(7))-2/mp.pi*mp.quad(lambda t:mp.sin(t)**2*mp.exp(-7*(1-mp.cos(t))),[0,1,mp.pi]))<mp.mpf(10)**-25,'')
def eps(b,r,N): 
    s0=1-mp.cos(2*r); b0=3/(4*s0); c=1-mp.mpf(1)/N
    return mp.exp(-(b-b0)*s0+c/2*(mp.log(z(2*b0/c))+5*mp.log(z(2*b/c)))-(3+mp.mpf(1)/N)*mp.log(z(6*b)))
w4=lambda t:1-mp.cos(t)+2*mp.sin(t/2)
for r,b,L,m in ((.03,9100,2.33,.27),(.04,5150,1.67,.22),(.05,3300,.96,None),(.06,2290,.18,None)):
    r=mp.mpf(str(r)); tau=mp.acos(mp.cos(2*r)-2*r*r*w4(6*r)); X=tau+4*r; lam=4-8*(X+X*X/2)-44*r*r; e=[25*eps(b,r,N) for N in (256,65536,10**9)]; small=next(q for q in range(b-400,b+1,10) if 25*eps(q,r,256)<mp.mpf('.01')); sup=max(eps(b+k*b/20,r,256)/eps(b+(k-1)*b/20,r,256) for k in range(1,60))
    good=lam>L and max(e)<mp.mpf('.01') and sup<1 and (m is None or 26*(mp.cosh(m)-1)<=lam/2)
    say('2 r=%s'%mp.nstr(r,2),good,'tau %s, Lambda %s; 25 eps at b=%d: %s (N=256), %s, %s; first b (step 10) with 25 eps < 0.01: %d%s'%(mp.nstr(tau,4),mp.nstr(lam,5),b,mp.nstr(e[0],3),mp.nstr(e[1],3),mp.nstr(e[2],3),small,'' if m is None else '; 26(cosh m-1) = %s'%mp.nstr(26*(mp.cosh(m)-1),4)))
say('2 planted: b = 8000 at r = 0.03',25*eps(8000,mp.mpf('.03'),256)>mp.mpf('.01'),'refused, %s'%mp.nstr(25*eps(8000,mp.mpf('.03'),256),3))
# 3 Theorem 4
for r,m,Cc in ((.01,.35,17),(.03,.27,37)):
    r=mp.mpf(str(r)); tau=mp.acos(mp.cos(2*r)-2*r*r*w4(6*r)); X=tau+4*r; Lm=4-8*(X+X*X/2)-44*r*r-26*(mp.cosh(m)-1); c=2*mp.sqrt(3)*mp.coth(m)**2/Lm; say('3 C at r=%s'%mp.nstr(r,2),c<Cc,'%s; hypothesis C sigma < r means sin(angle) < %s for every block plaquette (e,m); the cap of Theorem 3 is 4r = %s'%(mp.nstr(c,4),mp.nstr(r/Cc,3),mp.nstr(4*r,3)))
# 4 star constant: smallest value of 4(1-p) - o - sum(s_i+sqrt(2 s_i)) over p+o+sum s_i <= h, 8 copies
rng=np.random.default_rng(3)
print('4 star constant: h, printed 4(1-sqrt h-h), better bound, smallest value over 2*10^5 random splits and the even split over the copies')
for h in (.05,.1,.2,.38,4/9,.55,.66):
    new=4-h-4*np.sqrt(h) if h<=4/9 else 8/3-4*h; w=rng.dirichlet([.4]*3,200000)*h; s=rng.dirichlet([3.]*8,200000)*w[:,2:]; v=4*(1-w[:,0])-w[:,1]-(s+np.sqrt(2*s)).sum(1); x=min(h,4/9); ex=4*(1-(h-x))-x-8*np.sqrt(2*x/8); mn=min(v.min(),ex)
    good=mn>=new-1e-12 and new>=4*(1-h**.5-h); ok&=good; print('   %.3f  %.4f  %.4f  %.4f %s'%(h,4*(1-h**.5-h),new,mn,'ok' if good else 'VIOLATED'))
print('   printed figures in the document: 2.34 at h=0.1 (value %.4f), 2.91 at h=0.05 (value %.4f): both rounded upwards'%(4*(1-.1**.5-.1),4*(1-.05**.5-.05)))
print('RESULT','OK' if ok else 'NOT OK')
