"""Evidence, not certificates. (a) exhaustive test of Lemma 3 and Lemma 4 on small plaquette regions; (b) Lemma 2 at one site (K4) by Monte Carlo,
with a planted false exponent; (c) series count for the T = 2 estimate."""
import itertools,math
import numpy as np
from collections import defaultdict
def cube(v,dirs):
    out=[]
    for a,b in itertools.combinations(dirs,2):
        c=[d for d in dirs if d not in(a,b)][0]; w=list(v); w[c]+=1
        out+= [(tuple(v),a,b),(tuple(w),a,b)]
    return out
def links(p):
    v,i,j=p; s=lambda v,k: tuple(v[m]+(m==k) for m in range(4))
    return [(v,i),(s(v,i),j),(s(v,j),i),(v,j)]
def region(cubes): return sorted({p for c in cubes for p in cube(*c)})
def test(name,cubes,X,Y,plant=1.0):
    P=region(cubes); n=len(P); L=sorted({l for p in P for l in links(p)}); lm=[sum(1<<L.index(l) for l in links(p)) for p in P]
    inc={l:[k for k in range(n) if lm[k]>>l&1] for l in range(len(L))}
    im={l:sum(1<<k for k in inc[l]) for l in inc}; full=(1<<n)-1
    even=[H for H in range(1<<n) if all(bin(H&im[l]).count("1")%2==0 for l in im)]
    tau=X/(1+Y); Z0=sum(tau**bin(H).count("1") for H in even)
    h=max(sum(tau**bin(H).count("1") for H in even if H&im[l]) for l in im)/Z0; pi=Y/(1+Y)
    prob=defaultdict(float); Z=0; touch=defaultdict(float)
    for H in even:
        rest=full&~H; I=rest
        while True:
            w=X**bin(H).count("1")*Y**bin(I).count("1"); Z+=w
            c=I; ch=True
            while ch:
                ch=False; o=H|c
                for l in im:
                    t=o&im[l]
                    if t and t&(t-1)==0 and t&c: c&=~t; o&=~t; ch=True
            o=H|c
            while o:
                comp=o&-o; gr=True
                while gr:
                    gr=False
                    for l in im:
                        if comp&im[l] and (o&im[l])&~comp: comp|=o&im[l]; gr=True
                prob[(comp&H,comp&c)]+=w; o&=~comp
                for l in im:
                    if comp&im[l]: touch[l]+=w
            if I==0: break
            I=(I-1)&rest
    K=(1-pi)**(-(h+5*pi)); worst=9e9; S=defaultdict(float)
    for (H,I),w in prob.items():
        g=H|I; E=[l for l in im if g&im[l]]; Em=sum(1<<l for l in E); N0=N1=0
        for k in range(n):
            if not g>>k&1 and lm[k]&Em:
                if lm[k]&~Em: N1+=1
                else: N0+=1
        ng=bin(g).count("1"); C=((1+Y)**(ng+N0)*K**N1*(1-h)**-len(E)); W=X**bin(H).count("1")*Y**bin(I).count("1")
        worst=min(worst,(w/Z)*C**plant/W)
        assert 4*N0+N1<=8*ng and len(E)<=2*ng
    Sb=h+15*pi**2*(3*h+125*pi**3)
    print("%-28s plaq %d even sets %d polymers %d X=%.2f Y=%.3f h=%.4f min ratio in Lemma 3 = %.5f (must be >= 1); touch %.4f <= %.4f"%(name,n,len(even),len(prob),X,Y,h,worst,max(touch.values())/Z,Sb))
o=(0,0,0,0); e1=(1,0,0,0); e2=(0,1,0,0); e4=(0,0,0,1)
A=[(o,(0,1,2)),(e1,(0,1,2)),(e2,(0,1,2))]; B=[(o,(0,1,2)),(o,(0,1,3)),(o,(0,2,3))]
for X,Y in ((.30,.0352),(.5,.10),(.8,.02)):
    test("three cubes, L shape",A,X,Y); test("three cubes at a 4D corner",B,X,Y)
test("PLANTED: C replaced by C^0.9",A,.5,.10,0.9)
rng=np.random.default_rng(1); N=4000000; U=rng.normal(size=(N,4,4)); U/=np.linalg.norm(U,axis=2,keepdims=True)
f=np.ones(N)
for i,j in itertools.combinations(range(4),2): f*=np.abs(2*(U[:,i]*U[:,j]).sum(1))
m,s=f.mean(),f.std()/N**.5
n53=(2**(5/3)*math.gamma(4/3)/(math.sqrt(math.pi)*math.gamma(17/6)))**.6
print("K4 integral of |chi|^(x6): %.4f +- %.4f; Lemma 2 bound ||chi||_2^6 = 1 ok=%s; PLANTED exponent 5/3 gives %.4f, violated=%s"%(m,s,m<1,n53**6,m>n53**6))
from scipy.special import iv
from scipy.optimize import brentq
u=lambda b:iv(2,b)/iv(1,b)
print("T=2, leading order: loops 3*64 plaquettes + 48 straight lines = 240; P = 480 u^8 = 1/46 at b = %.3f;  P(1.1) = %.4f"%(brentq(lambda b:480*u(b)**8-1/46,.5,1.5),480*u(1.1)**8))
print("T=1: 12 lines of length 2; P = 24 u^2 (+48 u^4) = 1/46 at b = %.3f"%brentq(lambda b:24*u(b)**2+48*u(b)**4-1/46,.01,1))
