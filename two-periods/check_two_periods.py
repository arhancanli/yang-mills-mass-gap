"""Sanity checks for ML1_PROOF.md (illustrations and arithmetic, not a proof).
(1) Lemma 2.1: smallest connected cell set through X is the same on the torus and on the cover when X sits in an arc <= R/2.
(2) Lemma 2.2: smallness passes from output to input with kappa_m.
(3) Lemma 4.1 in the free (abelian) step: per-cell log det of the tree-slice Gram matrix d1*d1 + kappa Q*Q, two periods.
    Bloch average against the direct torus determinant (2D), then the 4D values. Contrast: kappa -> 0 (gap lost).
(4) The sum Lambda(R) of clause (e) for sample constants."""
import numpy as np, itertools, random, math, heapq
rng=np.random.default_rng(1); random.seed(1)
# (1) Dreyfus-Wagner on Z^2/R and on a large box
def steiner(terms,n,wrap):
    N=n*n; k=len(terms); INF=10**9
    def nb(v):
        x,y=divmod(v,n)
        for dx,dy in((1,0),(-1,0),(0,1),(0,-1)):
            a,b=x+dx,y+dy
            if wrap: yield (a%n)*n+b%n
            elif 0<=a<n and 0<=b<n: yield a*n+b
    D=[[INF]*N for _ in range(1<<k)]
    for i,t in enumerate(terms): D[1<<i][t]=0
    for S in range(1,1<<k):
        d=D[S]; s=(S-1)&S
        while s:
            A,B=D[s],D[S^s]
            for v in range(N):
                if A[v]+B[v]<d[v]: d[v]=A[v]+B[v]
            s=(s-1)&S
        h=[(d[v],v) for v in range(N) if d[v]<INF]; heapq.heapify(h)
        while h:
            c,v=heapq.heappop(h)
            if c>d[v]: continue
            for u in nb(v):
                if c+1<d[u]: d[u]=c+1; heapq.heappush(h,(c+1,u))
    return min(D[-1])+1
bad=0;tot=0
for R in (8,12):
    for _ in range(60):
        l=R//2; pts=[(random.randint(0,l),random.randint(0,l)) for _ in range(random.choice((3,4)))]
        ox,oy=random.randrange(R),random.randrange(R)
        a=steiner([((x+ox)%R)*R+(y+oy)%R for x,y in pts],R,True)
        n=2*R; b=steiner([(x+R//2)*n+(y+R//2) for x,y in pts],n,False)
        tot+=1; bad+=a!=b
print("(1) torus = cover minimal connected set:",tot,"cases,",bad,"failures")
# (2)
bad=0
for _ in range(200000):
    L=random.choice((3,5,7,9)); Rc=random.randint(40,4000); kap=random.uniform(.05,.09)
    D=random.uniform(0,kap*Rc); dc=int(D)
    if dc>=kap*Rc: continue
    fine=L*dc+(L-1)
    bad+= not fine < L*Rc*(kap+1/Rc)
print("(2) smallness step failures:",bad)
# (3)
def setup(d,L):
    sites=list(itertools.product(range(L),repeat=d)); idx={s:i for i,s in enumerate(sites)}
    c=L//2; tree=set()
    for s in sites:                       # axis-ordered path from the central root to s: last nonzero coordinate step
        if s==(c,)*d: continue
        j=max(i for i in range(d) if s[i]!=c); p=list(s)
        if s[j]>c: p[j]-=1; tree.add((tuple(p),j))
        else: tree.add((s,j))
    act=[(s,i) for s in sites for i in range(d) if (s,i) not in tree]
    return sites,idx,act,{a:k for k,a in enumerate(act)}
def rows(d,L):
    """rows as lists of (site in cover, dir, coeff)"""
    sites,_,_,_=setup(d,L); out=[]
    e=lambda x,i,k=1: tuple(x[j]+(k if j==i else 0) for j in range(d))
    for s in sites:
        for i in range(d):
            for j in range(i+1,d): out.append(('p',[(s,i,1.),(e(s,i),j,1.),(e(s,j),i,-1.),(s,j,-1.)]))
    for i in range(d):
        out.append(('q',[(e(s,i,k),i,L**-d) for s in sites for k in range(L)]))
    return out
def logdet_bloch(d,L,kap,Rc,rws,act,ai):
    na=len(act); tot=0.; mn=9e9
    items=[]
    for n,(t,r) in enumerate(rws):
        w=1. if t=='p' else math.sqrt(kap)
        for x,i,c in r:
            b=tuple(v//L for v in x); s=tuple(v%L for v in x)
            if (s,i) in ai: items.append((n,ai[(s,i)],b,c*w))
    I=np.array([a for a,_,_,_ in items]);J=np.array([b for _,b,_,_ in items]);B=np.array([b for _,_,b,_ in items]);C=np.array([c for *_,c in items])
    ps=2*np.pi*np.arange(Rc)/Rc
    for p in itertools.product(range(Rc),repeat=d):
        q=tuple((-x)%Rc for x in p)
        if q<p: continue
        M=np.zeros((len(rws),na),complex); np.add.at(M,(I,J),C*np.exp(1j*(B@ps[list(p)])))
        A=M.conj().T@M; w=np.linalg.eigvalsh(A); mn=min(mn,w[0]); tot+=(1 if q==p else 2)*np.log(np.maximum(w,1e-300)).sum()
    return tot/Rc**d,mn
def logdet_direct(d,L,kap,Rc,rws,act,ai):
    n=L*Rc; cells=list(itertools.product(range(Rc),repeat=d)); ci={c:k for k,c in enumerate(cells)}; na=len(act)
    M=np.zeros((len(rws)*len(cells),na*len(cells)))
    for k,c in enumerate(cells):
        for m,(t,r) in enumerate(rws):
            w=1. if t=='p' else math.sqrt(kap)
            for x,i,cf in r:
                y=tuple((x[j]+L*c[j])%n for j in range(d)); b=tuple(v//L for v in y); s=tuple(v%L for v in y)
                if (s,i) in ai: M[k*len(rws)+m,ci[b]*na+ai[(s,i)]]+=cf*w
    return np.linalg.slogdet(M.T@M)[1]/len(cells)
L=3
for kap in (1.,1e-6):
    _,_,act,ai=setup(2,L); rw=rows(2,L); v={R:logdet_bloch(2,L,kap,R,rw,act,ai) for R in (2,3,4,5,6,8,10,32)}
    err=max(abs(v[R][0]-logdet_direct(2,L,kap,R,rw,act,ai)) for R in (2,3,4))
    print(f"(3) 2D kappa={kap:g}: Bloch-direct {err:.1e}; gap {v[32][1]:.2e}; w-diff to R=32:",{R:f"{abs(v[R][0]-v[32][0]):.1e}" for R in (2,3,4,5,6,8,10)})
_,_,act,ai=setup(4,L); rw=rows(4,L); v={R:logdet_bloch(4,L,1.,R,rw,act,ai) for R in (2,3,4,5,7)}
print("(3) 4D: active",len(act),"= 3L^4+1 =",3*L**4+1,"; gap",f"{min(x[1] for x in v.values()):.2e}","; diff to R=7:",{R:f"{abs(v[R][0]-v[7][0]):.1e}" for R in (2,3,4,5)})
# (4)
def Lam(R,K=50.,beta=100.,b=.14,l=3,M=40):
    s=[m*math.log(l) for m in range(M+1)]; bh=[beta+b*x for x in s]
    th=[0]+[K*bh[m]*math.exp(-min(700,R*math.exp(s[m-1])/(K*bh[m]))) if R*math.exp(s[m-1])/(K*bh[m])<700 else 0. for m in range(1,M+1)]
    T=[sum(th[m+1:]) for m in range(M+1)]; U=[T[m]+4/3*sum(T[m+1:]) for m in range(M+1)]
    return U[0],sum(math.exp(4*s[m-1])*(3*bh[m]*U[m]+bh[m]*th[m]+th[m]) for m in range(1,M+1))
print("(4) sample U_0, Lambda:",{R:tuple(f"{x:.1e}" for x in Lam(R)) for R in (10**5,3*10**5,10**6)})
