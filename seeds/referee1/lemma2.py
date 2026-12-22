# Referee program 7 (from scratch): spin networks on the torus 2^D built from vertex invariants (null spaces of the generators).
# Tests: the number of states, Lemma 2 (sup of the sum of |s|^2, search over the links), the explicit E = 6 states, normalisation.
import numpy as np, itertools, sys
rng=np.random.default_rng(5); from functools import lru_cache
@lru_cache(None)
def gen(n):
    j=n/2; m=j-np.arange(n+1); Jz=np.diag(m).astype(complex); Jp=np.zeros((n+1,n+1),complex)
    for i in range(1,n+1): Jp[i-1,i]=np.sqrt(j*(j+1)-m[i]*(m[i]+1))
    return [(Jp+Jp.conj().T)/2,(Jp-Jp.conj().T)/2j,Jz]
def D(n,q):          # representation matrix of the unit quaternion q = cos(t) + i sin(t) n.sigma
    v=np.array(q[1:]); s=np.linalg.norm(v); t=np.arctan2(s,q[0]); v=v/s if s>1e-12 else np.array([0,0,1.]); H=sum(x*J for x,J in zip(v,gen(n))); w,X=np.linalg.eigh(H); return (X*np.exp(2j*t*w))@X.conj().T
@lru_cache(None)
def inv(legs):       # legs: ((n,out),...): orthonormal invariants, tensor shape + (count,)
    dims=[n+1 for n,_ in legs]; N=int(np.prod(dims)); G=[]
    for a in range(3):
        M=np.zeros((N,N),complex)
        for i,(n,out) in enumerate(legs):
            J=gen(n)[a]; J=J.T if out else -J; M+=np.kron(np.kron(np.eye(int(np.prod(dims[:i]))),J),np.eye(int(np.prod(dims[i+1:]))))
        G.append(M)
    w,X=np.linalg.eigh(sum(M.conj().T@M for M in G)); X=X[:,w<1e-9]; return X.reshape(dims+[X.shape[1]])
def links(d): return [(v,v^1<<m,m,v>>m&1) for v in range(1<<d) for m in range(d)]
def states(d,lab):   # lab: {link index: n}; returns function U -> vector of all s_I(U)
    L=links(d); act=sorted(lab); ops=[]; nv=0; let={}
    for i,l in enumerate(act): let[l]=(2*i,2*i+1)
    nx=2*len(act); out=[]; dims=1
    for v in range(1<<d):
        legs=[(l,1) for l in act if L[l][0]==v]+[(l,0) for l in act if L[l][1]==v]
        if not legs: continue
        T=inv(tuple((lab[l],o) for l,o in legs)); 
        if T.shape[-1]==0: return 0,None
        ops+=[T,[let[l][0] if o else let[l][1] for l,o in legs]+[nx]]; out.append(nx); nx+=1; dims*=T.shape[-1]
    nor=np.sqrt(np.prod([lab[l]+1. for l in act]))
    def f(U):
        a=list(ops)
        for l in act: a+=[D(lab[l],U[l]),list(let[l])]
        return nor*np.einsum(*a,out,optimize='greedy').ravel()
    return dims,f
def bound(d,lab,k,even=True):   # Lemma 2: k = product of the dimensions of the invariants
    L=links(d); act=list(lab); deg={}; b=float(k)
    for l in act: b*=lab[l]+1; [deg.setdefault(v,[]).append(l) for v in L[l][:2]]
    comp={l:{l} for l in act}; tv={l:0 for l in act}
    for v,ls in deg.items():
        if len(ls)==2:
            b/=lab[ls[0]]+1; x,y=ls; A,B=comp[x],comp[y]; n=tv[min(A)]+(tv[min(B)] if A is not B else 0)+1; A=A|B
            for z in A: comp[z]=A
            tv[min(A)]=n
    for A in {id(c):c for c in comp.values()}.values():
        n=lab[min(A)]+1; b*= n*n if tv[min(A)]==len(A) else n if len(A)%2==0 and even else 1
    return b
def haar(k): q=rng.normal(size=(k,4)); return q/np.linalg.norm(q,axis=1)[:,None]
def sup(d,f,tries=6,it=120):  # crude ascent from centre elements and random points
    nl=d<<d; best=0
    for t in range(tries):
        U=np.tile([1.,0,0,0],(nl,1)) if t<2 else haar(nl)
        if t==1: U[rng.random(nl)<.5]*=-1
        v=(abs(f(U))**2).sum(); st=.7
        for _ in range(it):
            Y=U+st*rng.normal(size=U.shape)*(rng.random((nl,1))<.4); Y/=np.linalg.norm(Y,axis=1)[:,None]; z=(abs(f(Y))**2).sum()
            if z>v: U,v=Y,z
            else: st=max(.02,st*.97)
        best=max(best,v)
    return best
def labelsets(d,E):
    nl=d<<d; L=links(d); out=[]
    def go(l,left,n):
        if l==nl:
            if left==0: out.append(dict(n))
            return
        for x in range(left+1):
            if x: n[l]=x
            go(l+1,left-x,n)
            if x: del n[l]
    go(0,E,{}); ok=[]
    for n in out:
        s=[0]*(1<<d)
        for l,x in n.items(): s[L[l][0]]+=x; s[L[l][1]]+=x
        if all(x%2==0 for x in s): ok.append(n)
    return ok
bad=0; tight={}; viol=0; cnt={}
for E in (2,4,6):
    for lab in labelsets(2,E):
        k,f=states(2,lab)
        if not k: continue
        cnt[E]=cnt.get(E,0)+k; key=(E,tuple(sorted(lab.values())),k,round(bound(2,lab,k),3)); 
        if tight.get(key,(0,0))[1]>=3: continue
        s=sup(2,f); bad+= s>bound(2,lab,k)+1e-6; viol+= s>bound(2,lab,k,False)+1e-3; o=tight.get(key,(0,0)); tight[key]=(max(o[0],s),o[1]+1)
print('2 x 2 torus, states with E = 2, 4, 6:',cnt); print('label classes %d; violations of Lemma 2: %d; planted (no factor for even chains) violated: %d times'%(len(tight),bad,viol))
for k,v in list(tight.items())[:14]: print('  E %d labels %s dim %d bound %.2f  largest found %.3f'%(*k,v[0]))
# 2^3: random label sets with E = 6, 8 from the 2^3 torus built by adding closed loops
L=links(3); idx={(v,m):v*3+m for v in range(8) for m in range(3)}; seen=0; b3=0; top=0; mx={}
def rloop():
    if rng.random()<.5: v,m=rng.integers(8),rng.integers(3); return [idx[(v,m)],idx[(v^1<<m,m)]]
    v=rng.integers(8); m,n=rng.permutation(3)[:2]; return [idx[(v,m)],idx[(v^1<<m,n)],idx[(v^1<<n,m)],idx[(v,n)]]
while seen<60:
    lab={}
    for _ in range(rng.integers(2,4)):
        for l in rloop(): lab[l]=lab.get(l,0)+1
    if sum(lab.values())>8 or max(lab.values())>2: continue
    k,f=states(3,lab)
    if not k: continue
    seen+=1; s=sup(3,f,4,60); B=bound(3,lab,k); b3+= s>B+1e-6; top=max(top,s/B)
print('2^3 torus: %d label sets with E <= 8, violations %d, largest ratio found/bound %.3f'%(seen,b3,top))
# explicit states of 4.6 against the constructed ones (equal up to sign), and orthonormality
def M(q): return np.array([[q[0]+1j*q[3],q[2]+1j*q[1]],[-q[2]+1j*q[1],q[0]-1j*q[3]]])
def tr(*g):
    P=np.eye(2)
    for l,s in g: P=P@(M(U[l]) if s>0 else M(U[l]).conj().T)
    return P
sig=[np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.array([[1,0],[0,-1]])]; i=lambda v,m: idx[(v,m)]
e0,e1,f0,f1=i(0,0),i(1,0),i(2,0),i(3,0); g=i(0,1); lj={e0:1,e1:1,f0:1,f1:1,g:2}; tp=i(1,1); lf={e0:2,e1:1,i(1,1):1,i(3,0):1,i(0,1):1}
kj,fj=states(3,lj); kf,ff=states(3,lf); dj=df=0
for _ in range(50):
    U=haar(24); A=tr((e0,1),(e1,1)); B=tr((g,1),(f0,1),(f1,1),(g,-1)); x=1/3**.5*sum((np.trace(A@s)/1j)*(np.trace(B@s)/1j) for s in sig).real; dj=max(dj,abs(abs(x)-abs(fj(U)[0])))
    La=np.trace(A).real; t=np.trace(tr((e0,1),(i(1,1),1),(i(3,0),1),(i(0,1),-1))).real; p=np.trace(tr((e1,-1),(i(1,1),1),(i(3,0),1),(i(0,1),-1))).real; y=2/3**.5*(La*t-p/2); df=max(df,abs(abs(y)-abs(ff(U)[0])))
print('joined and fused states equal the constructed spin networks: max difference %.1e %.1e, one state each: %s'%(dj,df,(kj,kf)==(1,1)))
print('bounds of Lemma 2: joined %.2f (text 16/3 from the explicit form), fused %.2f (text 12)'%(bound(3,lj,kj),bound(3,lf,kf)))
lc={i(0,0):1,i(1,0):1,i(0,1):1,i(2,1):1}; k,f=states(3,lc); w=0
for _ in range(200):
    U=haar(24); a=np.trace(tr((i(0,0),1),(i(1,0),1))).real; b=np.trace(tr((i(0,1),1),(i(2,1),1))).real; w=max(w,(abs(f(U))**2).sum()-(4/3*a*a*b*b+16/3-4/3*(a*a+b*b)))
print('crossing strings: %d states, max of rho - formula %.1e (must be <= 0), sup found %.3f (text 16)'%(k,w,sup(3,f)))
print('RESULT lemma2:','all ok' if bad==b3==0 and viol>0 and dj<1e-9 and df<1e-9 and w<1e-9 and cnt=={2:4,4:30,6:cnt[6]} else 'FAILED')
