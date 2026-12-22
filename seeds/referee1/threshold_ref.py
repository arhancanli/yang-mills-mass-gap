# Referee program 8 (from scratch): section 2. Purity, (C), transverse step, time step on spectra; the step of the short proof of the
# time step given in REPORT.md; the iteration with 60 digits and other variables; the closing beyond N; planted wrong versions.
import random, math
from mpmath import mp, mpf, log, exp, sqrt, findroot
mp.dps=60; d=lambda r: 2*log(1+r)-log(1+r*r); T=lambda q,r: 2*q*log(1+r)-log(1+r**(2*q))
def dinv(y):
    lo,hi=mpf(-400),log(mpf(1)/2)            # bisection in log r
    if y>=d(exp(hi)): return mpf(1)/2
    for _ in range(190): m=(lo+hi)/2; lo,hi=(m,hi) if d(exp(m))<y else (lo,m)
    return exp(hi)
random.seed(3); D=lambda x: 2*math.log1p(sum(x))-math.log1p(sum(y*y for y in x)); df=lambda r: 2*math.log1p(r)-math.log1p(r*r); bad=dict(purity=0,C=0,transverse=0,time=0,key=0); n=0; pl=0
def finv(y): w=math.expm1(y); return w/(1+math.sqrt(1-w*w)) if w<1 else 1.
for _ in range(400000):
    k=random.choice((1,1,2,2,3,5,20)); s=random.uniform(0,.27); w=[random.random()**random.choice((1,3,9)) for _ in range(k)]; S=sum(w); x=[s*y/S for y in w]; r=finv(D(x)); 
    if not 0<r<=.25: continue
    n+=1; q=1+random.random()**2*random.choice((.01,.5,4)); R=sum(x); P=sum(y*y for y in x); bad['purity']+= R>r*(1+1e-12)
    bad['C']+= (1+P)/(1+sum(y**(2*q) for y in x))>(1+r*r)/(1+r**(2*q))*(1+1e-13)
    bad['transverse']+= 2*q*math.log1p(R)-math.log1p(sum(y**(2*q) for y in x))>2*q*math.log1p(r)-math.log1p(r**(2*q))+1e-13
    bad['time']+= D([y**q for y in x])>df(r**q)+1e-13; pl+= D([y**q for y in x])>df(r**(1.1*q))
    bad['key']+= sum(y*math.log(1/y)*(1/(1+R)-y/(1+P)) for y in x if y>0)<math.log(1/r)*(r/(1+r)-r*r/(1+r*r))*(1-1e-10)   # key step of the proof
big=[[1.]*k+[random.random() for _ in range(3)] for k in (1,2,5)]; print('spectra tested %d, violations %s; planted exponent 1.1 q violated %d times; spectra with sum >= 1 have D >= log 2 = %.3f > d(1/4) = %.3f: %s'%(n,bad,pl,math.log(2),df(.25),all(D(x)>=math.log(2) for x in big)))
B=lambda r: (1+r)/(1-r)*((1+r*r)*log(1+r)/r-r*log(r)); gr=[mpf(i)/4000 for i in range(1,1001)]
print('B increasing on (0,1/4]:',all(B(a)<B(b) for a,b in zip(gr,gr[1:])),' d convex in log r:',all((d(a*1.001)-d(a))<(d(a*1.001**2)-d(a*1.001)) for a in gr),' majorant holds:',all(dinv(T(1+mpf(1)/m,r))<=r*exp(B(r)/m)*(1+mpf(10)**-40) for m in (2,10,400) for r in gr[::100]))
def run(e,s=2,N=400,steps=3,qf=lambda n:1+mpf(1)/n):
    r=dinv(mpf(e)); best=None
    for n in range(s,N):
        g=-log(r)/n; best=g if best is None or g<best else best; q=qf(n)
        for _ in range(steps):
            r=dinv(T(q,r))
            if r>mpf(1)/4: return None
        r=r**q
    c=0; U=r
    for _ in range(3): b=B(U); c+=b; U*=exp(b/N)
    if U>mpf(1)/4 or -log(r)<=c*N/(N-1): return None
    return min(best,(-log(r)-c*N/(N-1))/N)
for e in ('0.0330','0.03278','0.044423','0.0445','0.0446'): g=run(e,N=400); print('s = 2, D <= %s: %s'%(e,'fails' if g is None else 'gap > %s'%mp.nstr(g,6)))
print('two transverse sides only (planted: three dimensions):',mp.nstr(run('0.0446',steps=2),5),' s = 3, 0.0499:',mp.nstr(run('0.0499',s=3),5))
ok=not any(bad.values()) and run('0.0445') and run('0.0446') is None and run('0.044423')>mpf('0.0111') and run('0.0330')>mpf('0.266'); print('RESULT threshold:','all ok' if ok and pl else 'FAILED')
