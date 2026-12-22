"""Program B, independent of A. (1) Layer eigenvalue in SPIN space: gauge-fixed links of the 2x2x3 slice, (G -> Q(V G)) with Walsh-Hadamard
transforms and an a priori rounding bound. (2) Inequalities (C1)-(C8) in exact rational arithmetic, exp/log/Bessel by series with explicit remainders.
usage: cert_b.py params.json [key=value ...]"""
import sys,json,os
from fractions import Fraction as F
from math import isqrt,factorial
import numpy as np
P=json.load(open(sys.argv[1])); plant=0
for s in [t for t in sys.argv[2:] if '=' in t]:
    k,v=s.split("=")
    if k=="plant": plant=int(v)
    else: P[k]=v
here=os.path.dirname(os.path.abspath(__file__))
def eigen(tau,plant,iters=7):
    side=(2,2,3); sites=[(x,y,z) for x in range(2) for y in range(2) for z in range(3)]
    links=[(v,i) for v in sites for i in range(3)]; num={l:k for k,l in enumerate(links)}
    sh=lambda v,i: tuple((v[k]+(k==i))%side[k] for k in range(3))
    # tree: union-find
    root={v:v for v in sites}
    def fd(v):
        while root[v]!=v: v=root[v]
        return v
    tree=[]
    for l in links:
        a,c=fd(l[0]),fd(sh(*l))
        if a!=c: root[a]=c; tree.append(l)
    free=[l for l in links if l not in tree]; n=len(free); N=1<<n; bit={l:k for k,l in enumerate(free)}
    adj={v:[] for v in sites}
    for l in tree: adj[l[0]].append((sh(*l),l)); adj[sh(*l)].append((l[0],l))
    def treepath(a,c):
        st=[(a,None,0)]
        while st:
            v,p,m=st.pop()
            if v==c: return m
            for w,l in adj[v]:
                if l!=p: st.append((w,l,m^(1<<num[l])))
    idx=np.arange(N,dtype=np.uint32); t=float(tau)
    V=np.ones(N); cnt=0
    for v in sites:
        for i in range(3):
            for j in range(i+1,3):
                m=0
                for l in ((v,i),(sh(v,i),j),(sh(v,j),i),(v,j)):
                    if l in bit: m^=1<<bit[l]
                par=(np.bitwise_count(idx&np.uint32(m))&1).astype(np.int8)
                tt=2*t if (plant and cnt==0) else t
                V*=np.where(par,1-tt,1+tt); cnt+=1
    W=np.zeros(1,dtype=np.uint64)
    for l in free:
        W=np.concatenate([W,W^np.uint64((1<<num[l])^treepath(l[0],sh(*l)))])
    q=t**np.bitwise_count(W).astype(np.float64); del W,idx
    def wht(a):      # in place
        h=1
        while h<N:
            r=a.reshape(-1,2,h); x=r[:,0,:]-r[:,1,:]; r[:,0,:]+=r[:,1,:]; r[:,1,:]=x; h*=2
        return a
    G=np.ones(N); sq=float(q.sum())
    for k in range(iters):
        H=V*G; mv=float(H.mean()); wht(H); H/=N; H*=q; sf=float(np.abs(H).sum()); wht(H)
        gm=float(G.min()); G=np.divide(H,G,out=G); hi=float(G.max()); G=H; G/=G.mean()
        print("  iteration",k+1,"upper bound %.12f"%hi,flush=True)
    u=2.0**-53; err=2*((n+45)*u*mv*sq+(n+45)*u*sf)/gm
    assert gm>0
    return hi*(1+1e-14)+err,err,n,cnt
# rational intervals: (lo,hi)
def rnd(x,up,bits=160):
    n=x.numerator<<bits; q=n//x.denominator; return F(q+(1 if up and q*x.denominator!=n else 0),1<<bits)
def ex(x):          # bounds for exp(x), x rational
    k=0; y=F(x)
    while abs(y)>F(1,2): y/=2; k+=1
    s=sum(y**i/factorial(i) for i in range(30)); e=abs(y)**30/factorial(30)*2
    lo,hi=rnd(s-e,0),rnd(s+e,1)
    for _ in range(k): lo,hi=rnd(lo*lo,0),rnd(hi*hi,1)
    return lo,hi
def ln(x):          # bounds for log(x), x>0 rational, |x| near 1 handled by 2^k scaling
    x=F(x); k=0
    if x<F(2,3): a=ln(1/x); return -a[1],-a[0]
    while x>F(3,2): x/=2; k+=1
    def at(y):
        z=(y-1)/(y+1); s=2*sum(z**(2*i+1)/(2*i+1) for i in range(60)); e=abs(z)**121; return s-e,s+e
    a=at(x); b2=at(F(4,3)); b3=at(F(3,2)); l2=(b2[0]+b3[0],b2[1]+b3[1])
    return rnd(a[0]+k*l2[0],0),rnd(a[1]+k*l2[1],1)
def c0(t):
    s=sum((t/2)**(2*k)/(factorial(k)*factorial(k+1)) for k in range(25)); return rnd(s,0),rnd(s+(t/2)**50/factorial(25),1)
def sq_up(x): b=200; return F(isqrt((x.numerator<<(2*b))//x.denominator)+1,1<<b)
R=[]
def ck(n,ok,val=""): R.append(bool(ok)); print(("ok   " if ok else "FAIL ")+n,val)
b,tau,tau1,lam,h,A,d,Y=[F(str(P[k])) for k in ("b","tau","tau1","lambda_hi","h","A","d","Y")]; kh,ki=F(P["kappa_h"]),F(P["kappa_i"]); T=int(P["T"])
cache=os.path.join(here,"..","out","lambda_b.json"); C=json.load(open(cache)) if os.path.exists(cache) else {}
key="223 %s plant%d"%(P["tau1"],plant)
if key not in C: C[key]=eigen(tau1,plant); json.dump(C,open(cache,"w"))
l,err,n,cnt=C[key]
ck("C1",F(l)<lam,"%.12f rounding bound %.1e free links %d plaquettes %d"%(l,err,n,cnt))
low=(1-F(1,T))**4/6*(ln(1+3*tau**6)[0]+ln(1+tau**6)[0])
hh=3*(ln(lam)[1]/72+25*ln(2)[1]/(72*T)-low)/ln(tau1/tau)[0]; ck("C2",hh<h,"%.8f"%float(hh))
pi=Y/(1+Y); lp=ln(1-pi)   # negative
ck("C3",all(1-k*pi**2>ex(k*pi*lp[1])[1] for k in range(1,6)))
C4=(1+Y)*max((1+Y)**2,ex(-8*(h+5*pi)*lp[0])[1])/(1-h)**2
c1,c2=c0(b),c0(2*b); nh2=(c2[1]-1)/2/c1[0]**2; ni2=(c2[1]+1)/(2*c1[0]**2)-1
eb,em=ex(b),ex(-b); ck("C4 sup norms",(eb[1]-em[0])/2/c1[0]<1 and (eb[1]+em[1])/2/c1[0]-1<1)
# Lemma 2 in rational arithmetic. E|s|^n for the law (2/pi) sqrt(1-s^2) ds: E|s| = 4/(3 pi), E|s|^(n+2) = E|s|^n (n+1)/(n+4)
PI=(F(314159265358979323846,10**20),F(314159265358979323847,10**20))
def odd(coef):       # bounds for sum_k coef(k) E|s|^(2k+1), coef >= 0
    e=F(4,3); t=F(0)
    for k in range(16): t+=coef(k)*e; e*=F(2*k+2,2*k+5)
    return t/PI[1],t/PI[0]
def dat(m,c,n2,top):
    r=sq_up(n2-m[0]**2); return rnd(m[1],1),r,max(rnd(max(abs(c[0]),abs(c[1]))/3,1),r/5),rnd(max(top-m[0],m[1]),1)
def up(x): return rnd(x,1)
def dn(x): return rnd(x,0)
def fint(b):
    """bounds for int |f_i| and int |f_i| 4 s^2 at coupling b, from the moments J_n = int_0^a s^(2n) sqrt(1-s^2) ds, a = the zero of f_i up to 2^-60"""
    c=c0(b); f=lambda s:(sum((b*s)**(2*n)/factorial(2*n) for n in range(14)))
    lo,hi=F(0),F(1)
    for _ in range(60):
        m=(lo+hi)/2
        if f(m)<c[0]: lo=m
        else: hi=m
    a=lo; r=1-a*a; q1=sq_up(r); q0=q1-F(1,2**198)                                 # q0 <= sqrt(1-a^2) <= q1
    t=a; asn=F(0)
    for n in range(100): asn+=up(t/(2*n+1)); t=up(t*a*a*F(2*n+1,2*n+2))
    asn=(dn(asn-F(1,2**140)),up(asn+F(1,2**140)))
    J=[((a*q0+asn[0])/2,(a*q1+asn[1])/2)]
    for n in range(1,17): J.append((dn((-a**(2*n-1)*r*q1+(2*n-1)*J[-1][0])/(2*n+2)),up((-a**(2*n-1)*r*q0+(2*n-1)*J[-1][1])/(2*n+2))))
    C=[b**(2*n)/factorial(2*n) for n in range(15)]; tail=F(1,10**25)
    def part(k):    # - int_0^a f_i s^(2k) sqrt(1-s^2) ds
        return J[k][0]-(sum(C[n]*J[n+k][1] for n in range(15))+tail)/c[0], J[k][1]-sum(C[n]*J[n+k][0] for n in range(15))/c[1]
    p0,p1=part(0),part(1); d=F(1,2**50)                                             # d covers the error in the zero
    m=(8*p0[0]/PI[1]-d,8*p0[1]/PI[0]+d)
    ev=[F(1,4)]                                                                    # E s^(2n+2)
    for n in range(1,16): ev.append(ev[-1]*F(2*n+1,2*n+4))
    tot=(4*sum(C[n]*ev[n] for n in range(15))/c[1]-1,4*(sum(C[n]*ev[n] for n in range(15))+tail)/c[0]-1)   # int f_i 4 s^2
    w=(tot[0]+32*p1[0]/PI[1]-d,tot[1]+32*p1[1]/PI[0]+d)
    return (dn(m[0]),up(m[1])),(dn(w[0]-m[1]),up(w[1]-m[0]))
def data(ba,bz):   # data valid for every b in [ba,bz]
    ca,cz=c0(ba),c0(bz)
    mh=(odd(lambda k:ba**(2*k+1)/factorial(2*k+1))[0]/ca[1],(odd(lambda k:bz**(2*k+1)/factorial(2*k+1))[1]+F(1,10**30))/cz[0])
    sh=(odd(lambda k:4*ba**(2*k+1)/factorial(2*k+1)*F(2*k+2,2*k+5))[0]/ca[1],(odd(lambda k:4*bz**(2*k+1)/factorial(2*k+1)*F(2*k+2,2*k+5))[1]+F(1,10**30))/cz[0])     # E g_h 4 s^2
    c1h=(sh[0]-mh[1],sh[1]-mh[0])
    (mz,cz1)=fint(bz); (ma,_)=fint(ba) if ba!=bz else (mz,cz1)
    dif=(ex(bz)[1]+ex(-bz)[1])/2/ca[0]-(ex(ba)[0]+ex(-ba)[0])/2/cz[1] if ba!=bz else F(0)
    mi=(ma[0],mz[1]); c1i=(cz1[0]-dif,cz1[1]+dif)
    nh=(c0(2*bz)[1]-1)/2/cz[0]**2; ni=(c0(2*bz)[1]+1)/(2*cz[0]**2)-1; e1,e2=ex(bz),ex(-bz)
    DH=dat(mh,c1h,nh,(e1[1]-e2[0])/2/cz[0]); DI=dat(mi,c1i,ni,max((e1[1]+e2[1])/2/cz[0]-1,1-1/cz[1]))
    return DH,DI,mi
# star inequality: explicit lists. edges of K4: 01 02 03 12 13 23 = 0..5
TRI=[(0,1,3),(0,2,4),(1,2,5),(3,4,5)]; CYC=[(0,3,5,2),(0,4,5,1),(1,3,4,2)]; OPP={0:5,5:0,1:4,4:1,2:3,3:2}
def star(ty,DH,DI):
    D=[None if t==0 else (DH if t==1 else DI) for t in ty]; on=[e for e in range(6) if D[e]]
    def rest(a):
        r=F(1)
        for e in on:
            if e not in a: r*=D[e][0]
        return r
    t=rest(())
    for a in TRI:
        if all(D[e] for e in a): t+=rest(a)*min(D[a[i]][2]*D[a[i-1]][1]*D[a[i-2]][1] for i in range(3))
    for a in CYC:
        if all(D[e] for e in a):
            v=None
            for i in range(4):
                for j in range(i):
                    w=F(1)
                    for k in range(4): w*=D[a[k]][1 if k in(i,j) else 2]
                    v=w if v is None or w<v else v
            t+=rest(a)*v
    for m in range(6):       # K4 minus edge m: hub = opposite edge; the two triangles through the hub give the paths
        a=[e for e in range(6) if e!=m]
        if all(D[e] for e in a):
            hub=OPP[m]; w=D[hub][3]
            for tr in TRI:
                if hub in tr: x,y=[e for e in tr if e!=hub]; w*=min(D[x][1]*D[y][2],D[x][2]*D[y][1])
            t+=rest(a)*w
    if len(on)==6:
        w=F(1)
        for e in on: w*=D[e][1]
        t+=w
    return t
PAIR=[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]; REPS=set()
def perms(l): return [[]] if not l else [[x]+r for x in l for r in perms([y for y in l if y!=x])]
for n in range(1,3**6):      # classes of assignments under permutations of the four links
    ty=[n//3**k%3 for k in range(6)]
    REPS.add(max(tuple(ty[PAIR.index((min(g[a],g[b_]),max(g[a],g[b_])))] for a,b_ in PAIR) for g in perms([0,1,2,3])))
def allok(DH,DI):
    DH,DI=[tuple(rnd(x,1,80) for x in D) for D in (DH,DI)]
    for ty in REPS:
        if star(ty,DH,DI)>kh**ty.count(1)*ki**ty.count(2): return False
    return True
DH,DI,mi=data(b,b); ck("C4 star inequality, 728 types",allok(DH,DI),"full star %.8f < %.8f; m_i in [%.8f, %.8f]"%(float(star([1]*6,DH,DI)),float(kh**6),float(mi[0]),float(mi[1])))
b0=F(23,100); ck("C9a",(ex(b0)[1]-ex(-b0)[0])/2<kh and (ex(b0)[1]+ex(-b0)[1])/2-1<ki)
if "noscan" not in sys.argv:
    z=b; n=0; step=F(1,2000); fine=True      # intervals from the top down, length adapted
    while z>b0 and fine:
        a=max(b0,z-step); 
        if allok(*data(a,z)[:2]): n+=1; z=a; step*=2
        else:
            step/=2; fine=step>F(1,10**6)
    ck("C9b star inequality on [0.23, b]",fine,"%d intervals"%n)
def powq(k): return ex(ln(k)[1]*(1-F(1,T))**2)[1]
E=ex(A+d)[1]; X0,Y0=powq(kh)*E,powq(ki)*E
ck("C5",X0*C4<tau*(1+Y),"%.8f"%float(X0*C4/(1+Y))); ck("C6",Y0*C4<Y,"%.8f"%float(Y0*C4))
S=h+15*pi**2*(3*h+125*pi**3); ck("C7",2*S<A,"%.8f"%float(2*S))
ck("C8",384*A*T**4*ex(-d*T)[1]<F(1,5*10**7),"%.2e"%float(384*A*T**4*ex(-d*T)[1]))
print("RESULT","PASS" if all(R) else "REJECT","b =",P["b"])
