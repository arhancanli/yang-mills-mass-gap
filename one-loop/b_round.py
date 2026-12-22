# Where does the A-B difference on long thin boxes come from? Parts of program B, and an exact-rational evaluation of program B (python-flint) on (1,1,L,L).
import numpy as np, sys, time, itertools
from prog_b import WB, setup, VT
from prog_a import W
from fractions import Fraction as Fr
from flint import fmpq_mat, fmpq
def exactB(dims):
    V,d,pl,ps,tree,l0,l1=setup(dims); N=d*V; C=[]
    for a in range(3):
        K={}
        for k,x in VT[2].items():
            (i,ai),(j,aj)=divmod(k[0],3),divmod(k[1],3)
            if ai!=a: continue
            for p in range(len(pl)):
                v=Fr(-x)*int(ps[p,i,a]*ps[p,j,a]); u,w=int(pl[p,i]),int(pl[p,j]); K[u,w]=K.get((u,w),0)+v; K[w,u]=K.get((w,u),0)+v
        fix=set(tree.tolist()); fix.add(l0 if a in (0,1) else l1); fr=[q for q in range(N) if q not in fix]; n=len(fr)
        M=fmpq_mat(n,n,[fmpq(Fr(K.get((u,w),0)).numerator,Fr(K.get((u,w),0)).denominator) for u in fr for w in fr]).inv()
        D={(fr[u],fr[w]):M[u,w] for u in range(n) for w in range(n)}; C.append(D)
    z=fmpq(0); get=lambda a,u,w: C[a].get((u,w),z); q=lambda x: fmpq(Fr(x).limit_denominator(10**6).numerator,Fr(x).limit_denominator(10**6).denominator)
    Q=z
    for (p,r,s,t),x in VT[4].items():
        X=q(x); f=[divmod(v,3) for v in (p,r,s,t)]
        for P in range(len(pl)):
            cv=lambda e,g: get(f[e][1],int(pl[P,f[e][0]]),int(pl[P,f[g][0]]))*int(ps[P,f[e][0],f[e][1]]*ps[P,f[g][0],f[g][1]]) if f[e][1]==f[g][1] else z
            Q+=X*(cv(0,1)*cv(2,3)+cv(0,2)*cv(1,3)+cv(0,3)*cv(1,2))
    H=sum((v for a in range(3) for (u,w),v in C[a].items() if u==w),z)/8
    J=-(2*sum((get(a,l0,l0) for a in range(3)),z)+sum((get(a,l1,l1) for a in range(3)),z))/8
    mon=[]
    for k,x in VT[3].items():
        t=sorted(divmod(p,3)[::-1] for p in k)
        for P in range(len(pl)):
            u=[int(pl[P,t[a][1]]) for a in range(3)]; c=x
            for a in range(3): c*=ps[P,t[a][1],a]
            if all((u[a],u[a]) in C[a] for a in range(3)): mon.append((q(c),u))
    S=z
    for m,(c,u) in enumerate(mon):
        s=z
        for c2,w in mon[m+1:]: s+=c2*C[0][u[0],w[0]]*C[1][u[1],w[1]]*C[2][u[2],w[2]]
        S+=c*(2*s+c*C[0][u[0],u[0]]*C[1][u[1],u[1]]*C[2][u[2],u[2]])
    return S/2+Q+H+J
for L in (8,12,16):
    b,p=WB((1,1,L,L),True); a=W((1,1,L,L)); print(f"(1,1,{L},{L}) parts of B (cubic, quartic, Haar, Jacobian) {p}  sum {b:.11f}  A {a:.11f}  A-B {a-b:+.2e}",flush=True)
b,p=WB((2,2,16,16),True) if len(sys.argv)>1 else (0,0)
for L in (2,3,4):
    t=time.time(); e=exactB((1,1,L,L)); f=W((1,1,L,L)); print(f"exact rational program B on (1,1,{L},{L}): {e if len(str(e))<60 else str(e)[:40]+'...'} = {float(int(e.p))/float(int(e.q)):.15f}   A {f:.15f} ({time.time()-t:.0f}s)",flush=True)
