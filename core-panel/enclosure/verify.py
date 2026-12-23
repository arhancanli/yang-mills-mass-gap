# Second program: checks one dual certificate in exact rational arithmetic (python-flint), own polynomial code. beta = 3/10, D=4, Dt=2.
import json,sys
from flint import fmpq,arb,arb_mat,ctx,fmpz
from collections import defaultdict
ctx.prec=200
C=json.load(open(sys.argv[1])); beta=fmpq(*map(int,sys.argv[2].split('/'))); PLANT=len(sys.argv)>3
def q(x): n,d=float(x).as_integer_ratio(); return fmpq(n,d)
names=[(0,1),(1,2),(2,3),(0,3),(0,2),(1,3)]
def X(i,j,t=0):  # polynomial dict: key = (sorted tuple of pairs, power of t)
    return {((),t):fmpq(1)} if i==j else {((tuple(sorted((i,j))),),t):fmpq(1)}
def mulp(a,b):
    r=defaultdict(lambda:fmpq(0))
    for (m,s),c in a.items():
        for (n,t),d in b.items(): r[tuple(sorted(m+n)),s+t]+=c*d
    return r
def acc(R,p,c):
    for k,v in p.items(): R[k]+=c*v
def mono(m,t=0): return {(tuple(sorted(sum(([names[i]]*e for i,e in enumerate(m)),[]))),t):fmpq(1)}
def sym(k):   # smallest image under the 8 symmetries of the ring
    m,t=k;best=None
    for r in range(4):
        for s in (1,3):
            c=tuple(sorted(tuple(sorted(((s*i+r)%4,(s*j+r)%4))) for i,j in m))
            if best is None or c<best: best=c
    return best,t
R=defaultdict(lambda:fmpq(0)); acc(R,X(0,1),fmpq(1)); z=C['z']; low=fmpq(0); k=0
for d in C['desc']:
    c=q(z[k]);k+=1
    if d[0]=='n': acc(R,{((),d[1]):fmpq(1)},c); low-=c/(d[1]+1); continue
    _,m,j,tj=d; F=mono(m,tj)
    # divergence on S^3 (site 0) of F (s_j - x_0j s_0), plus drift beta t (s_1+s_3)
    for v,(a,b) in enumerate(names):
        if a==0 and m[v]:
            mm=list(m);mm[v]-=1
            acc(R,mulp(mono(mm,tj),X(j,b)),c*m[v]); acc(R,mulp(mulp(mono(mm,tj),X(0,j)),X(0,b)),-c*m[v])
    acc(R,mulp(F,X(0,j)),-c*(2 if PLANT else 3))
    for b in (1,3): acc(R,mulp(F,X(j,b,1)),c*beta); acc(R,mulp(mulp(F,X(0,j,1)),X(0,b)),-c*beta)
mp3=[0,3,2,1];mp1=[1,0,3,2]
def refl(m,mp): return tuple(sorted(tuple(sorted((mp[a],mp[b]))) for a,b in sum(([names[i]]*e for i,e in enumerate(m)),[])))
worst=None
for bi,rows in enumerate(C['lab']):
    kind=bi%6; loc=bi>=6; N=len(rows); M=[[None]*N for _ in range(N)]
    for j in range(N):
        for i in range(j+1):
            v=q(z[k]) if i==j else q(float(z[k])/2**.5);k+=1; M[i][j]=M[j][i]=v+(fmpq(1,10**11) if i==j else 0)
    # positive definite: LDL^T in ball arithmetic
    L=[[arb(M[i][j]) for j in range(N)] for i in range(N)]
    for p in range(N):
        assert L[p][p]>0,(bi,p)
        for i in range(p+1,N):
            f=L[i][p]/L[p][p]
            for j in range(p,N): L[i][j]=L[i][j]-f*L[p][j]
    for i in range(N):
        for j in range(N):
            p,r=rows[i],rows[j]; t=p[-1]+r[-1]; mp=None if kind<2 else mp3 if kind<4 else mp1
            pol=mono(p[0]); pol=mulp(pol,mono(r[0]) if mp is None else {(refl(r[0],mp),0):fmpq(1)})
            if kind%2: b=r[1] if mp is None else mp[r[1]]; pol=mulp(pol,X(p[1],b))
            pol=mulp(pol,{((),t):fmpq(1)} if not loc else {((),t+1):fmpq(1),((),t+2):fmpq(-1)})
            acc(R,pol,-M[i][j])
assert k==len(z)
S=defaultdict(lambda:fmpq(0))
for a,c in R.items(): S[sym(a)]+=c
l1=sum((abs(c) if c>0 else -c for c in S.values()),fmpq(0)); lo=low-l1
b=arb(beta); lam=lambda n,x: 2*x.bessel_i(arb(n+1))/x
z2=sum(((n+1)**2*lam(n,b)**2 for n in range(30)),arb(0)); z4=sum(((n+1)**2*lam(n,b)**4 for n in range(30)),arb(0))   # tails below 1e-60
U=2*z2.log()-4*b*arb(lo); print('residual l1 norm',float(l1),'| mean of <s.s> on [0,beta] >=',float(lo),'| P(2;beta) <=',U.str(12),'| exact',(2*z2.log()-z4.log()).str(12))
