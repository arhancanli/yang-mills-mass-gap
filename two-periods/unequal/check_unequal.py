"""Sanity checks for UNEQUAL.md (illustrations and arithmetic, not a proof).
(1) Lemma 1.1: smallest connected cell set through X, torus with UNEQUAL sides against the cover (2D, exact Steiner search).
(2) Lemma 1.2: nonwrapping labels lie in the class D, and D passes from output to input.
(3) Flat determinant on boxes with unequal sides, free abelian tree-slice step (L = 3): error governed by the shortest side; planted: gap removed.
(4) Isotropy: affine Hessian of closed-walk labels (3D). Shortest-side rule: equal in all planes. Planted: per-axis rule: anisotropic, decaying.
(5) Algebra of (T_q): r_q from ratios of partition functions, (L3), size of the threshold."""
import numpy as np, itertools, random, math, heapq
from math import factorial
random.seed(5); rng=np.random.default_rng(5)
# (1)
def steiner(terms,n1,n2,wrap):
    N=n1*n2; k=len(terms); INF=10**9
    def nb(v):
        x,y=divmod(v,n2)
        for dx,dy in((1,0),(-1,0),(0,1),(0,-1)):
            a,b=x+dx,y+dy
            if wrap: yield (a%n1)*n2+b%n2
            elif 0<=a<n1 and 0<=b<n2: yield a*n2+b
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
def trial(R,frac):
    l=[int(frac*r) for r in R]; pts=[(random.randint(0,l[0]),random.randint(0,l[1])) for _ in range(random.choice((3,4)))]
    o=[random.randrange(r) for r in R]
    a=steiner([((x+o[0])%R[0])*R[1]+(y+o[1])%R[1] for x,y in pts],R[0],R[1],True)
    n=[2*r for r in R]; b=steiner([(x+R[0]//2)*n[1]+y+R[1]//2 for x,y in pts],n[0],n[1],False)
    return a!=b
bad=sum(trial(R,.5) for R in((8,12),(8,20),(12,8)) for _ in range(40)); pl=sum(trial((8,12),.95) for _ in range(40))
print("(1) unequal torus = cover:",120,"cases,",bad,"failures; planted (arcs too long):",pl,"of 40 differ")
# (2)
b1=b2=0; mx=0.
for _ in range(200000):
    # one consistent history: a_0 = 1, a_i = a_{i-1}/L_i; kappa_m = 1/5 + (a_0+...+a_{m-1})/ell; lattice side at level m-1 is ell/a_{m-1}
    ell=random.randint(30,400); m=random.randint(1,8); inv=1; s=1.          # inv = 1/a_{m-1}, s = a_0+...+a_{m-1}
    for _ in range(m-1): inv*=random.choice((3,3,3,5,7)); s+=1./inv
    kout=.2+(s-1./inv)/ell; kin=.2+s/ell; Rc=ell*inv; L=random.choice((3,5,7,9)); mx=max(mx,kin)
    b1+= not kin<=.25+1e-12
    dc=random.choice((random.randint(0,int(kout*Rc)),int(kout*Rc)))
    if dc<kout*Rc: b2+= not (L*dc+L-1 < kin*Rc*L)
print("(2) kappa' <= 1/4 failures:",b1,f"(largest {mx:.4f}); smallness step failures:",b2)
# (3)
def rows(d,L):
    c=L//2; tree=set()
    for s in itertools.product(range(L),repeat=d):
        if s==(c,)*d: continue
        j=max(i for i in range(d) if s[i]!=c); p=list(s)
        if s[j]>c: p[j]-=1; tree.add((tuple(p),j))
        else: tree.add((s,j))
    S=list(itertools.product(range(L),repeat=d)); act=[(s,i) for s in S for i in range(d) if (s,i) not in tree]
    e=lambda x,i,k=1: tuple(x[j]+(k if j==i else 0) for j in range(d)); out=[]
    for s in S:
        for i in range(d):
            for j in range(i+1,d): out.append(('p',[(s,i,1.),(e(s,i),j,1.),(e(s,j),i,-1.),(s,j,-1.)]))
    for i in range(d): out.append(('q',[(e(s,i,k),i,L**-d) for s in S for k in range(L)]))
    return out,{a:k for k,a in enumerate(act)}
def logdet(M):          # two routes: singular values of M, and LU of M*M; they must agree
    sv=np.linalg.svd(M,compute_uv=False); x=2*np.log(sv).sum()
    with np.errstate(all='ignore'): y=np.linalg.slogdet(M.conj().T@M)[1]
    global route; assert np.isfinite(x) and np.isfinite(y); route=max(route,abs(x-y)*(sv[-1]/sv[0])**2); return x
route=0.
def ld(d,L,kap,R,rws,ai):
    it=[(n,ai[(tuple(v%L for v in x),i)],tuple(v//L for v in x),c*(1. if t=='p' else math.sqrt(kap))) for n,(t,r) in enumerate(rws) for x,i,c in r if (tuple(v%L for v in x),i) in ai]
    I,J,B,C=[np.array(z) for z in zip(*it)]; tot=0.
    for p in itertools.product(*[range(r) for r in R]):
        q=tuple((-x)%r for x,r in zip(p,R))
        if q<p: continue
        M=np.zeros((len(rws),len(ai)),complex); np.add.at(M,(I,J),C*np.exp(2j*np.pi*(B@(np.array(p)/np.array(R)))))
        tot+=(1 if q==p else 2)*logdet(M)
    return tot/np.prod(R)
def direct(L,kap,R,rws,ai):
    d=len(R); cells=list(itertools.product(*[range(r) for r in R])); ci={c:k for k,c in enumerate(cells)}; na=len(ai); M=np.zeros((len(rws)*len(cells),na*len(cells)))
    for k,c in enumerate(cells):
        for m,(t,r) in enumerate(rws):
            for x,i,cf in r:
                y=tuple((x[j]+L*c[j])%(L*R[j]) for j in range(d)); s=(tuple(v%L for v in y),i)
                if s in ai: M[k*len(rws)+m,ci[tuple(v//L for v in y)]*na+ai[s]]+=cf*(1. if t=='p' else math.sqrt(kap))
    return np.linalg.slogdet(M.T@M)[1]/len(cells)
rw,ai=rows(2,3)
for kap in(1.,1e-6):
    inf=ld(2,3,kap,(32,32),rw,ai); Rs=[(3,3),(3,5),(3,16),(5,5),(5,16),(8,8),(8,16)]
    v={R:ld(2,3,kap,R,rw,ai) for R in Rs}
    dd=direct(3,kap,(3,5),rw,ai)
    print(f"(3) 2D kappa={kap:g}: Bloch (3,5) {v[(3,5)]:.15f}, direct {dd:.15f}; exchange of axes (3,5)-(5,3) {abs(v[(3,5)]-ld(2,3,kap,(5,3),rw,ai)):.1e}; |f(R)-f(inf)|:",{str(R):f"{abs(v[R]-inf):.1e}" for R in Rs})
rw,ai=rows(4,3); v={R:ld(4,3,1.,R,rw,ai) for R in((3,3,3,3),(3,3,3,6),(3,6,6,6),(6,6,6,6),(4,4,4,4),(4,4,4,6),(4,6,6,6))}; inf=v[(6,6,6,6)]
print("(3) 4D, against (6,6,6,6):",{str(R):f"{abs(x-inf):.1e}" for R,x in v.items() if x!=inf},"; active links",len(ai)); print(f"(3) largest difference of the two log det routes, times the inverse condition number: {route:.1e}")
# (4) closed walks from 0 confined to |x_i| <= rho_i, weight h^n/n, second moment of the area in each plane
def hess(rho,h=.12,nmax=80):
    sh=tuple(2*r+1 for r in rho); X=np.meshgrid(*[np.arange(-r,r+1) for r in rho],indexing='ij'); res={}
    for (i,j) in((0,1),(0,2),(1,2)):
        m=[np.zeros(sh) for _ in range(3)]; m[0][tuple(rho)]=1.; tot=0.
        for n in range(1,nmax+1):
            new=[np.zeros(sh) for _ in range(3)]
            for ax in range(3):
                for sg in(1,-1):
                    src=[slice(None)]*3; dst=[slice(None)]*3
                    src[ax]=slice(0,-1) if sg==1 else slice(1,None); dst[ax]=slice(1,None) if sg==1 else slice(0,-1)
                    src,dst=tuple(src),tuple(dst); a=sg*X[i][src] if ax==j else 0.
                    new[0][dst]+=h*m[0][src]; new[1][dst]+=h*(m[1][src]+a*m[0][src]); new[2][dst]+=h*(m[2][src]+2*a*m[1][src]+a*a*m[0][src])
            m=new; tot+=m[2][tuple(rho)]/n
        res[(i,j)]=tot
    return res
print("(4) affine Hessians (12),(13),(23): rho=3 for a box with shortest side fixed:",[f"{x:.12e}" for x in hess((3,3,3)).values()])
print("    planted per-axis rule rho=(k,k,2k): relative anisotropy |B12-B13|/B12:",{k:f"{abs(r[(0,1)]-r[(0,2)])/r[(0,1)]:.1e}" for k in(1,2,3,4,5,6) for r in[hess((k,k,2*k))]})
# (5)
def rq(Z,q):   # Z(j)=sum x^j ; r_q = 1/(q+1)! sum_pi sgn prod_c Z(|c|)/Z(1)^|c|
    s=0.
    for pi in itertools.permutations(range(q+1)):
        seen=set(); sg=1; pr=1.
        for a in range(q+1):
            if a in seen: continue
            l=0; b=a
            while b not in seen: seen.add(b); b=pi[b]; l+=1
            sg*=(-1)**(l-1); pr*=Z(l)/Z(1)**l
        s+=sg*pr
    return s/factorial(q+1)
def K(q):
    def parts(n,m):
        if n==0: yield (); return
        for k in range(min(n,m),0,-1):
            for r in parts(n-k,k): yield (k,)+r
    return sum(np.prod([math.comb(q+c-1,c) for c in [p.count(x) for x in set(p)]],dtype=object) for p in parts(q+1,q+1))
bad=0; worst=0.
for _ in range(400):
    q=random.choice((1,2,3)); x=np.sort(np.exp(-rng.exponential(1.)*np.arange(12)*rng.random(12)*3))[::-1]
    e=[1.]+[0.]*(q+1)
    for t in x:
        for k in range(q+1,0,-1): e[k]+=t*e[k-1]
    r=rq(lambda j:(x**j).sum(),q); worst=max(worst,abs(r-e[q+1]/x.sum()**(q+1)))
    if r<2.**-q/factorial(q+1): bad+= not e[q+1]/x[0]**(q+1)<=(2*q)**(q+1)*r*(1+1e-9)+1e-13
print(f"(5) r_q formula error {worst:.1e}; (L3) failures {bad}")
for q in(1,2,3,8):
    B=max(q+K(q)-1,8*q); lA=math.log10(3)+B*math.log10(9)+(q+1)*math.log10(2*q*(q+1)); th=-6*lA-(q+1)*math.log10(2*q)
    print(f"    q={q}: K={K(q)}, B={B}, log10 A={lA:.2f}, log10 threshold={th:.1f}, below the (L3) condition: {th < -q*math.log10(2)-math.log10(factorial(q+1))}")
