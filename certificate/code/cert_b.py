"""Program B, independent of A. (1) Layer eigenvalue in SPIN space: gauge-fixed links of the 2x2x3 slice, (G -> Q(V G)) with Walsh-Hadamard
transforms and an a priori rounding bound. (2) Inequalities (C1)-(C8) in exact rational arithmetic, exp/log/Bessel by series with explicit remainders.
usage: cert_b.py params.json [key=value ...]"""
import sys,json,os
from fractions import Fraction as F
from math import isqrt,factorial
import numpy as np
P=json.load(open(sys.argv[1])); plant=0
for s in sys.argv[2:]:
    k,v=s.split("=")
    if k=="plant": plant=int(v)
    else: P[k]=v
here=os.path.dirname(os.path.abspath(__file__))
def eigen(tau,plant,iters=11):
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
    def wht(a):
        a=a.copy(); h=1
        while h<N:
            r=a.reshape(-1,2,h); x=r[:,0,:]+r[:,1,:]; r[:,1,:]=r[:,0,:]-r[:,1,:]; r[:,0,:]=x; h*=2
        return a
    G=np.ones(N); sq=float(q.sum())
    for _ in range(iters):
        VG=V*G; fh=wht(VG)/N; H=wht(q*fh); r=H/G; hi=float(r.max()); G0=G; mv=float(VG.mean()); sf=float((q*np.abs(fh)).sum()); G=H/H.mean()
    u=2.0**-53; err=2*((n+45)*u*mv*sq+(n+45)*u*sf)/float(G0.min())
    assert G0.min()>0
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
b,tau,tau1,lam,h,A,d,Y=[F(str(P[k])) for k in ("b","tau","tau1","lambda_hi","h","A","d","Y")]; T=int(P["T"])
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
eb,em=ex(b),ex(-b); ck("C4",(eb[1]-em[0])/2/c1[0]<1 and (eb[1]+em[1])/2/c1[0]-1<1)
def powq(n2):       # upper bound for (n2)^(q/2), q=(1-1/T)^2, n2<1
    qq=(1-F(1,T))**2; return ex(ln(n2)[1]*qq/2)[1]
E=ex(A+d)[1]; X0,Y0=powq(nh2)*E,powq(ni2)*E
ck("C5",X0*C4<tau*(1+Y),"%.8f"%float(X0*C4/(1+Y))); ck("C6",Y0*C4<Y,"%.8f"%float(Y0*C4))
S=h+15*pi**2*(3*h+125*pi**3); ck("C7",2*S<A,"%.8f"%float(2*S))
ck("C8",384*A*T**4*ex(-d*T)[1]<F(1,46),"%.2e"%float(384*A*T**4*ex(-d*T)[1]))
print("RESULT","PASS" if all(R) else "REJECT","b =",P["b"])
