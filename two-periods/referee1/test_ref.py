"""Referee test (22 Dec 2026), written without opening check_two_periods.py.
Model: charged component of an adjoint fluctuation in a Cartan-valued coarse background V (exact linearisation (10.15) of the
text for such V), block size L=3, one box average, tree gauge.  A(V)=D(V)*D(V)+kappa Q(V)*Q(V) on non-tree links.
T1 2D: per-cell log det A sees a flat holonomy only exponentially weakly (planted: noise term removed -> must fail)
T2 2D: window covariance (10.18)-(10.19), local logs, chains tr E, tr E^2: SAME numbers on two periods when V agrees on the
       read set only (planted: full inverse in place of the window inverse -> must fail)
T3 2D: rooted second-order sum  sum_x |C(0,x)|^4: identical when cut, exponentially close when uncut
T4 4D: Bloch per-cell log det, 244 links per cell, with and without holonomy pi (planted: noise removed -> must fail)
T5 Lemma 2.1 with ball radius 1 on a side-8 torus (planted: arcs longer than R/2+1 -> must fail)"""
import numpy as np, itertools, time
np.seterr(all='ignore')   # Accelerate raises spurious flags in slogdet; finiteness is asserted below
t0=time.time(); rng=np.random.default_rng(20261222); L=3; ok={}
def geom(d):
    sites=list(itertools.product((-1,0,1),repeat=d)); tree=set()
    for u in sites:                       # path from root: axis 0 first, then 1, ...
        x=[0]*d
        for i in range(d):
            while x[i]!=u[i]:
                if u[i]>0: tree.add((tuple(x),i)); x[i]+=1
                else: x[i]-=1; tree.add((tuple(x),i))
    act=[(u,i) for u in sites for i in range(d) if (u,i) not in tree]
    return sites,tree,act
def step(u,i):                            # u+e_i, and 1 if it crosses to the next block
    v=list(u); v[i]+=1
    if v[i]==2: v[i]=-1; return tuple(v),1
    return tuple(v),0
# ---------- 2D with arbitrary background ----------
S2,T2,A2=geom(2); assert len(A2)==10; I2={a:k for k,a in enumerate(A2)}
def rows2(n,V,kappa,cells=None):
    """rows as dict lists; V[y0,y1,i] = unit phases on coarse links"""
    idx=lambda y,a:10*((y[0]%n)*n+(y[1]%n))+I2[a]
    R=[];
    for y in (cells if cells is not None else itertools.product(range(n),repeat=2)):
        def ph(c,u,i):
            v,cr=step(u,i); return (V[c[0]%n,c[1]%n,i] if cr else 1.0),v,((c[0]+(cr and i==0),c[1]+(cr and i==1)))
        for u in S2:
            p1,ub,cb=ph(y,u,0); p4,ud,cd=ph(y,u,1); p2,_,_=ph(cb,ub,1); p3,_,_=ph(cd,ud,0)
            r={}
            for c,uu,i,f in ((y,u,0,1),(cb,ub,1,p1),(cd,ud,0,-p1*p2*np.conj(p3)),(y,u,1,-p1*p2*np.conj(p3)*np.conj(p4))):
                if (uu,i) in I2: k=idx(c,(uu,i)); r[k]=r.get(k,0)+f
            R.append(r)
        for i in (0,1):
            r={}
            for u in S2:
                c,uu,f=y,u,1.0
                for s in range(L):
                    if (uu,i) in I2: k=idx(c,(uu,i)); r[k]=r.get(k,0)+f/9*np.sqrt(kappa)
                    p,uu2,c2=ph(c,uu,i); f=f*p; uu,c=uu2,c2
            R.append(r)
    return R
def gram(n,V,kappa):
    R=rows2(n,V,kappa); M=np.zeros((len(R),10*n*n),complex)
    for a,r in enumerate(R):
        for k,f in r.items(): M[a,k]=f
    return M.conj().T@M
def hol(n,th): V=np.ones((n,n,2),complex); V[:,:,0]=np.exp(1j*th/n); return V
def t1(kappa,ns):
    out=[]
    for n in ns: out.append(abs(np.linalg.slogdet(gram(n,hol(n,np.pi),kappa))[1]-np.linalg.slogdet(gram(n,hol(n,0),kappa))[1])/n**2)
    return out
ns=(3,4,5,6,8,10); g=t1(1.0,ns); b=t1(1e-8,ns)
print('T1 2D holonomy pi, |per-cell log det change| n=',ns,['%.1e'%x for x in g]); print('   planted (no noise term)            ',['%.1e'%x for x in b])
crit=lambda v:v[5]<1e-2*v[2]; ok['T1']=crit(g); ok['T1 planted fails']=not crit(b)
# ---------- T2/T3 windows ----------
mid=np.array([[u[0]+(i==0)/2,u[1]+(i==1)/2] for u,i in A2]); wf=3.0
def pos(n): return np.array([[3*a+m[0],3*b_+m[1]] for a in range(n) for b_ in range(n) for m in mid])
def tdist(P,q,F): d=np.abs(P-q)%F; return np.minimum(d,F-d).max(1)
def Vpatch(n,rad,Vin,seed):
    r=np.random.default_rng(seed); V=np.exp(1j*r.uniform(-np.pi,np.pi,(n,n,2)))          # wild outside the patch
    for a in range(-rad,rad+1):
        for c in range(-rad,rad+1): V[a%n,c%n]=Vin[a+rad,c+rad]
    return V
class Loc:                                                                              # window objects read near the origin
    def __init__(s,n,V): s.n=n; s.A=gram(n,V,1.0); s.P=pos(n); s.c={}; s.F=3*n
    def win(s,i): return np.where(tdist(s.P,s.P[i],s.F)<=wf+1e-9)[0]
    def col(s,i):
        if i not in s.c:
            O=s.win(i); K=s.A[np.ix_(O,O)]; w,U=np.linalg.eigh(K); e=np.where(O==i)[0][0]
            v=np.zeros(len(s.A),complex); v[O]=U@(U.conj().T[:,e]/w); s.c[i]=(v,(U[e]*np.log(w)*U[e].conj()).sum().real)
        return s.c[i][0]
    def C(s,j):                                                                         # column j of (R+R*)/2
        v=s.col(j).copy(); O=s.win(j); w=np.array([np.conj(s.col(k)[j]) for k in O]); v[O]+=w; return v/2
    def E(s,j): e=s.A@s.C(j); e[j]-=1; return e
def lab(n,rad):                                                                         # common labels of cells in a box
    return [10*((a%n)*n+(c%n))+k for a in range(-rad,rad+1) for c in range(-rad,rad+1) for k in range(10)]
rad=5; Vin=np.exp(1j*rng.uniform(-.6,.6,(2*rad+1,2*rad+1,2))); X=[]
for n,seed in ((13,1),(16,2)):
    Q=Loc(n,Vpatch(n,rad,Vin,seed)); near=lab(n,2); z=lab(n,0)
    C0=np.array([Q.C(j)[near] for j in z]); E0=np.array([Q.E(j) for j in z]); tr1=[E0[a][j] for a,j in enumerate(z)]
    loc=[Q.c[j][1] for j in z]; sup=np.where(np.abs(E0[3])>0)[0]; tr2=sum(Q.E(k)[z[3]]*E0[3][k] for k in sup)
    full=np.linalg.inv(Q.A)[np.ix_(near,z)]
    X.append((C0,np.array(tr1),np.array(loc),tr2,full,np.linalg.norm(E0,2)))
d=[np.abs(X[0][k]-X[1][k]).max() for k in range(5)]
print('T2 two periods 13,16, V equal on radius %d only, random elsewhere: |dC| %.1e |dE_xx| %.1e |d log window| %.1e |d E^2_xx| %.1e ; size |E| %.2f, E^2_xx %.2e'%(rad,*d[:4],X[0][5],abs(X[0][3])))
print('   planted (full inverse, same entries): %.1e'%d[4]); ok['T2']=max(d[:4])<1e-12
Y=[]
for n,seed in ((13,3),(16,4)):
    Q=Loc(n,Vpatch(n,3,Vin[2:-2,2:-2],seed)); near=lab(n,1); z=lab(n,0); Y.append((np.array([Q.C(j)[near] for j in z]),np.linalg.inv(Q.A)[np.ix_(near,z)].T))
e=[np.abs(Y[0][k]-Y[1][k]).max() for k in (0,1)]
print('   V equal on radius 3 only: window covariance %.1e, planted full inverse %.1e'%tuple(e)); ok['T2 radius 3']=e[0]<1e-12; ok['T2 planted fails']=not e[1]<1e-10
s=[]
for n in (6,8,10,12,14):
    Q=Loc(n,hol(n,0)); j=lab(n,0)[7]; c=Q.C(j); f=np.linalg.solve(Q.A,np.eye(len(Q.A))[:,j]); s.append(((abs(c)**4).sum(),(abs(f)**4).sum(),(abs(f)**1).sum()))
print('T3 rooted sums vs n=14: cut',['%.0e'%abs(x[0]-s[-1][0]) for x in s[:-1]],'uncut 4th',['%.0e'%abs(x[1]-s[-1][1]) for x in s[:-1]],'uncut l1',['%.0e'%abs(x[2]-s[-1][2]) for x in s[:-1]])
ok['T3']=max(abs(x[0]-s[-1][0]) for x in s)<1e-12 and abs(s[2][2]-s[-1][2])<.2*abs(s[0][2]-s[-1][2]); print('   t=%.0fs'%(time.time()-t0))
# ---------- T4 4D ----------
S4,T4,A4=geom(4); assert len(A4)==244 and len(T4)==80; I4={a:k for k,a in enumerate(A4)}
def sym4(kappa):
    M=np.zeros((5,6*81+4,244)); a=0                                                     # M[0]+sum z_i M[i+1]
    for u in S4:
        for i in range(4):
            for j in range(i+1,4):
                ui,ci=step(u,i); uj,cj=step(u,j)
                for uu,dr,sh,f in ((u,i,0,1),(ui,j,(i+1)*ci,1),(uj,i,(j+1)*cj,-1),(u,j,0,-1)):
                    if (uu,dr) in I4: M[sh,a,I4[(uu,dr)]]+=f
                a+=1
    for i in range(4):
        for u in S4:
            uu,sh=u,0
            for s in range(L):
                if (uu,i) in I4: M[sh,a,I4[(uu,i)]]+=np.sqrt(kappa)/81
                uu,c=step(uu,i); sh=(i+1) if c else sh
        a+=1
    G=np.einsum('sai,taj->stij',M,M); return G
def f4(G,n,th):
    tot=0.; P=[tuple(k) for k in itertools.product(range(n),repeat=4) if k[1]<=k[2]<=k[3]]   # permutation symmetry of axes 1..3
    for k in P:
        z=np.exp(1j*(2*np.pi*np.array(k)+np.array([th,0,0,0]))/n); v=np.concatenate(([1],z)); mult=len(set(itertools.permutations(k[1:])))
        A=np.tensordot(np.outer(v.conj(),v),G,2); tot+=mult*np.linalg.slogdet(A)[1]
    return tot/n**4
for kap in (1.0,1e-8):
    G=sym4(kap); nn=(2,3,4,5,6) if kap==1 else (2,3,4,5); v=[[f4(G,n,0),f4(G,n,np.pi)] for n in nn]; h=[abs(x[0]-x[1]) for x in v]
    print('T4 4D kappa=%g holonomy change per cell'%kap,['%.1e'%x for x in h],' total (x n^4)',['%.1e'%(x*n**4) for x,n in zip(h,nn)],' successive differences theta=0',['%.1e'%abs(v[k+1][0]-v[k][0]) for k in range(len(v)-1)])
    c4=h[3]*5**4<.5*h[1]*3**4
    ok['T4' if kap==1 else 'T4 planted fails']=c4 if kap==1 else not c4
print('   t=%.0fs'%(time.time()-t0))
# ---------- T5 ----------
def masks(sz,torus,cent):
    bit={c:k for k,c in enumerate(itertools.product(range(sz),repeat=2))}
    def ball(c):
        m=0
        for a in(-1,0,1):
            for b_ in(-1,0,1):
                q=(c[0]+a,c[1]+b_); q=(q[0]%sz,q[1]%sz) if torus else q
                if q in bit: m|=1<<bit[q]
        return m
    def adj(c,e):
        dx,dy=abs(c[0]-e[0]),abs(c[1]-e[1])
        if torus: dx,dy=min(dx,sz-dx),min(dy,sz-dy)
        return (dx<=3 and dy<=2) or (dx<=2 and dy<=3)
    B=[ball(c) for c in cent]; N=len(cent); W=[[adj(cent[i],cent[j]) for j in range(N)] for i in range(N)]
    two=[B[i]|B[j] for i in range(N) for j in range(i) if W[i][j]]
    three=[B[i]|B[j]|B[k] for i in range(N) for j in range(i) for k in range(j) if W[i][j]+W[i][k]+W[j][k]>=2]
    return bit,[np.array(x,dtype=np.uint64) for x in (B,two,three)]
TT=masks(8,True,list(itertools.product(range(8),repeat=2))); ZZ=masks(8,False,list(itertools.product(range(-1,9),repeat=2)))
def num(X_,M):
    m=np.uint64(sum(1<<M[0][x] for x in X_))
    for d_,A in enumerate(M[1]):
        if ((A&m)==m).any(): return d_+1
    return 4
def t5(w,k):
    bad=0
    for _ in range(k):
        X_={(0,int(rng.integers(w))),(w-1,int(rng.integers(w))),(int(rng.integers(w)),0),(int(rng.integers(w)),w-1)}|{tuple(map(int,rng.integers(0,w,2))) for _ in range(rng.integers(0,5))}
        bad+=num(X_,TT)!=num(X_,ZZ)
    return bad
b5=[t5(w,400) for w in (3,4,5)]; p5=t5(7,400); print('T5 radius-1 cover numbers, side 8: mismatches for boxes 3,4,5 (allowed):',b5,' planted box 7:',p5,'of 400'); ok['T5']=sum(b5)==0; ok['T5 planted fails']=p5>0
# ---------- T6 bookkeeping of section 8 ----------
w1=w2=0.
for _ in range(4000):
    M=int(rng.integers(3,14)); Ls=rng.choice([3,5,7,9],M); X=np.concatenate(([1.],np.cumprod(Ls[:-1]))).astype(float); th=10**rng.uniform(-12,0,M); aa=rng.uniform(0,1,M); W=1+rng.uniform(0,5)*np.cumsum(rng.uniform(0,1,M))
    T=np.array([th[m:].sum() for m in range(M+1)])                       # T[m]=sum_{j>m} theta_j
    U=np.array([T[m]+4/3*sum(aa[j-1]*T[j] for j in range(m+1,M+1)) for m in range(M+1)]); i=np.arange(1,M+1)
    w1=max(w1,max(U[m]/(3*(i*th)[m:].sum()) for m in range(M))); Lam=(X**4*(3*W*U[1:]+W*th+th)).sum(); w2=max(w2,Lam/(X**4*th*(9*i**2*W+W+1)).sum())
print('T6 largest ratios: U_m/(3 sum i theta_i) %.3f, Lambda/(8.1) %.3f'%(w1,w2)); ok['T6']=w1<=1 and w2<=1
assert np.isfinite(g+b+h).all()
print('SUMMARY',ok,'ALL OK' if all(ok.values()) else 'SOMETHING FAILED','%.0fs'%(time.time()-t0))
