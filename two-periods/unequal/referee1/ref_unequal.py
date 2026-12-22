# Referee program for UNEQUAL.md. Own code; ../check_unequal.py was not opened.
import numpy as np, itertools, random, math, time
from fractions import Fraction as Fr
from collections import deque
t0=time.time(); random.seed(7); rng=np.random.default_rng(7)
def say(*a): print(*a,flush=True)

# A. Lemma 1.1 with balls of radius 1 on UNEQUAL 2D tori: exact group-Steiner cover number
def cover(sites, dims, wrap, r=1):
    if wrap:
        V=list(itertools.product(range(dims[0]),range(dims[1])))
        dist=lambda a,b,i:min((a-b)%dims[i],(b-a)%dims[i])
        norm=lambda c:(c[0]%dims[0],c[1]%dims[1])
    else:
        lo=[min(s[i] for s in sites)-3 for i in(0,1)]; hi=[max(s[i] for s in sites)+3 for i in(0,1)]
        V=list(itertools.product(range(lo[0],hi[0]+1),range(lo[1],hi[1]+1)))
        dist=lambda a,b,i:abs(a-b); norm=lambda c:c
    Vs=set(V)
    # union of two radius-r balls is connected by nearest-neighbour steps iff they meet or touch along a unit step
    J=[(x,y) for x in range(-2*r-1,2*r+2) for y in range(-2*r-1,2*r+2) if (x,y)!=(0,0) and not(abs(x)==2*r+1 and abs(y)==2*r+1)]
    k=len(sites); INF=99; dp={}
    for S in range(1,1<<k):
        d=dict.fromkeys(V,INF)
        if S&(S-1)==0:
            i=S.bit_length()-1
            for v in V:
                if dist(v[0],sites[i][0],0)<=r and dist(v[1],sites[i][1],1)<=r: d[v]=1
        else:
            T=(S-1)&S
            while T:
                if T>=S^T:
                    a,b=dp[T],dp[S^T]
                    for v in V:
                        q=a[v]+b[v]-1
                        if q<d[v]: d[v]=q
                T=(T-1)&S
        bk={}
        for v in V: bk.setdefault(d[v],[]).append(v)
        lev=min(bk)
        while lev<INF:
            for v in bk.get(lev,[]):
                if d[v]!=lev: continue
                for j in J:
                    u=norm((v[0]+j[0],v[1]+j[1]))
                    if u in Vs and d[u]>lev+1: d[u]=lev+1; bk.setdefault(lev+1,[]).append(u)
            nx=[q for q in bk if q>lev]
            if not nx: break
            lev=min(nx)
        dp[S]=d
    return min(dp[(1<<k)-1].values())
def draw(dims,long):
    k=random.choice([2,3,3]); off=[random.randrange(n) for n in dims]
    L=[(n-2) if long else n//2 for n in dims]
    return [tuple(off[i]+random.randint(0,L[i]) for i in(0,1)) for _ in range(k)]
bad=n=0
for dims in [(9,15),(15,9),(8,21)]:
    for _ in range(45):
        s=draw(dims,False); n+=1; bad+= cover([(a%dims[0],b%dims[1]) for a,b in s],dims,True)!=cover(s,dims,False)
pb=pn=0
for _ in range(40):
    s=draw((9,15),True); pn+=1; pb+= cover([(a%9,b%15) for a,b in s],(9,15),True)!=cover(s,(9,15),False)
say(f"A cover numbers, radius 1, unequal tori: {n} cases, {bad} mismatches; planted long arcs: {pb} of {pn} mismatches  [{time.time()-t0:.0f}s]")

# B. class D bookkeeping, exact rationals: kappa'<1/4 ; (iii); nonwrapping => D ; ML1 constant 1/20 would fail (i)
b1=b2=b3=pl=0
for _ in range(20000):
    N=random.randint(1,9); Ls=[random.choice([3,5,7,9,31]) for _ in range(N)]; l=4*random.randint(8,60)
    a=[Fr(1)]
    for q in Ls: a.append(a[-1]/q)
    kap=[Fr(1,5)+sum(a[:m],Fr(0))/l for m in range(N+1)]
    b1+= any(k>=Fr(1,4) for k in kap)
    m=random.randint(1,N); L=Ls[m-1]
    top=kap[m-1]*l/a[m-1]; dp=int(top) if top!=int(top) else int(top)-1   # largest allowed output diameter
    b2+= not (L*dp+L-1 < kap[m]*l/a[m])
    rad=l/a[m]/10; rr=int(rad) if rad!=int(rad) else int(rad)-1
    b3+= not (2*rr < kap[m]*l/a[m]); pl+= not (2*rr < (Fr(1,20)+kap[m]-Fr(1,5))*l/a[m])
say(f"B class D: kappa'>=1/4 {b1}, (iii) fails {b2}, nonwrapping not in D {b3}; planted ML1 constant 1/20: {pl} of 20000 nonwrapping labels missed")

# C. kinetic extraction, 3D, U(1) phases of constant curl F in one plane; labels = closed walks from the root,
#    kept iff every site is within rho_i of the root ON THE TORUS (positions read modulo the box)
def eps(dims,rho,plane,kap=0.13,h=1e-2):
    pts=list(itertools.product(*[range(-q,q+1) for q in rho])); idx={tuple(x%d for x,d in zip(p,dims)):i for i,p in enumerate(pts)}
    assert len(idx)==len(pts)
    def f(F):
        M=np.zeros((len(pts),)*2,complex)
        for p in pts:
            for i in range(3):
                q=list(p); q[i]+=1; q=tuple(x%d for x,d in zip(q,dims))
                if q in idx:
                    ph=np.exp(1j*F*(p[plane[0]] if i==plane[1] else 0.0))   # A_nu = F x_mu, affine, on the lift
                    u,v=idx[tuple(x%d for x,d in zip(p,dims))],idx[q]
                    if abs(pts[v][i]-p[i])==1: M[u,v]+=ph; M[v,u]+=np.conj(ph)
        w,U=np.linalg.eigh(M); return float(np.sum(abs(U[idx[(0,0,0)]])**2*np.log(1-kap*w)))
    return (f(h)-2*f(0)+f(-h))/h**2
for n in (8,12):
    q=n//4-1 if n>8 else 1
    c=[eps((n,n,n),(q,)*3,pl) for pl in((0,1),(0,2),(1,2))]; u=[eps((n,n+4,3*n),(q,)*3,pl) for pl in((0,1),(0,2),(1,2))]
    w=[eps((n,n,3*n),(q,q,3*q),pl) for pl in((0,1),(0,2),(1,2))]
    say(f"C n={n}: cube {c[0]:.12e}; box ({n},{n+4},{3*n}) minus cube, max over planes {max(abs(x-c[0]) for x in u):.1e}; anisotropy {max(u)-min(u):.1e}; planted own-axis rule, relative anisotropy {abs(w[0]-w[1])/abs(w[0]):.1e}")

# D. product mesh, 4D: aliasing decided by the shortest side, uniform in the long ones
def mean(d,mu):
    g=[2*np.pi*np.arange(k)/k for k in d]; c=[0.5,0.4,0.3,0.45]; s=mu
    for i in range(4): s=s+(c[i]*2*(1-np.cos(g[i]))).reshape([-1 if j==i else 1 for j in range(4)])
    x=0.2*np.sin(g[0]).reshape(-1,1,1,1)*np.sin(g[1]).reshape(1,-1,1,1)
    return np.mean(np.log((s+x) if mu>1e-3 else (s+x+1e-9)))
for mu,name in((0.5,"gapped"),(1e-6,"planted gapless")):
    ref=mean((26,26,26,26),mu); out=[]
    for n in (4,8,12): out.append((n,[f"{abs(mean(d,mu)-ref):.1e}" for d in((n,n,n,n),(n,n,n,64),(n,40,40,40),(40,40,n,40))]))
    say(f"D {name}: |per-cell log det - large box|, boxes (n,n,n,n),(n,n,n,64),(n,40,40,40),(40,40,n,40):",out)

# E. (*_q): permutation formula, bulk factor, threshold; exact rationals
def cyc(p):
    seen=set(); out=[]
    for i in range(len(p)):
        if i not in seen:
            j=i;c=0
            while j not in seen: seen.add(j); j=p[j]; c+=1
            out.append(c)
    return out
def viaperm(x,q,sign=True,bulk=Fr(1)):
    Z=lambda a: bulk**a*sum(t**a for t in x); s=Fr(0)
    for p in itertools.permutations(range(q+1)):
        c=cyc(p); v=Fr(1)
        for k in c: v*=Z(k)/Z(1)**k
        s+= v*((-1)**(q+1-len(c)) if sign else 1)
    return s/math.factorial(q+1)
def el(x,k):
    e=[Fr(1)]+[Fr(0)]*k
    for t in x:
        for j in range(k,0,-1): e[j]+=t*e[j-1]
    return e[k]
f1=f2=f3=p1=p2=0; worst=Fr(0)
for _ in range(400):
    q=random.randint(1,4); low=random.randint(1,q); ex=random.randint(0,60)
    x=[Fr(1)]+[Fr(random.randint(900,1000),1000) for _ in range(q-1)]+[Fr(random.randint(1,99),100*2**ex) for _ in range(random.randint(1,5))]
    x.sort(reverse=True); r=viaperm(x,q,bulk=Fr(random.randint(1,9),7)); r0=el(x,q+1)/sum(x)**(q+1); R=el(x,q+1)/x[0]**(q+1)
    f1+= r!=r0; p1+= viaperm(x,q,sign=False)!=r0
    if r<Fr(1,2**q*math.factorial(q+1)): f2+= R>Fr(2*q)**(q+1)*r; p2+= R>Fr(q)**q*r; worst=max(worst,R/r/Fr(2*q)**(q+1))
x=[Fr(1),Fr(9,10),Fr(1,7)]; r2=viaperm(x,2); rho=lambda j:sum(t**j for t in x)/sum(x)**j
f3= r2!=(1-3*rho(2)+2*rho(3))/6
say(f"E formula errors {f1}, q=2 display wrong: {f3}, (L3) violations {f2} (largest R/((2q)^(q+1) r) = {float(worst):.2e}); planted: no signs {p1} of 400 wrong, constant q^q instead of (2q)^(q+1): {p2} violations")
def K(q):
    gf=[1]+[0]*(q+1)                       # multisets: parts c with q colours
    for c in range(1,q+2):
        for _ in range(q):
            for s in range(c,q+2): gf[s]+=gf[s-c]
    return gf[q+1]
for q in(1,2,3,8):
    B=max(q+K(q)-1,8*q); lA=math.log10(3)+B*math.log10(9)+(q+1)*math.log10(2*q*(q+1)); tau=-(q+1)*math.log10(2*q)-6*lA
    say(f"  q={q}: K={K(q)} B={B} q+1<=B {q+1<=B} log10 tau={tau:.1f}; (q+1)! 2^q <= (2q)^(q+1): {math.factorial(q+1)*2**q<=(2*q)**(q+1)}")

# F. toy recursion: beta_N(2^k R0) read as beta_N(R0;b): b stays within eps(R0) for all k, N; one bare coupling
def run(z,R,N,law):
    for m in range(N,0,-1):
        th=0.8*math.cos(1.7*m+R)*math.exp(-0.15*R*3**(m-1)) if law else (0.05 if R>8 else 0.0)
        z=z-0.4+0.3*z**-1.1+th
    return z
def bare(R,N,b,law):
    lo,hi=0.0+b,b+2.0*N+5
    for _ in range(200):
        mid=(lo+hi)/2
        if run(mid,R,N,law)<b: lo=mid
        else: hi=mid
    return hi
for law,name in((True,"exponential"),(False,"planted: period-dependent error not decaying in R/a")):
    d={N:max(abs(run(bare(8*2**k,N,20.0,law),8,N,law)-20) for k in range(1,9)) for N in(3,6,12,24)}
    say(f"F {name}: max_k |b_(k,N)-target| at N=3,6,12,24:",[f"{v:.3f}" for v in d.values()], "bound 2*sum theta =",round(2*sum(0.8*math.exp(-0.15*8*3**(m-1)) for m in range(1,30)),3))
say(f"time {time.time()-t0:.0f}s")
