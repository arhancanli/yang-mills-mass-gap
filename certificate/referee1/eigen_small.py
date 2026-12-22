"""Referee: the layer matrix of Lemma 4 on small slices, tested against direct enumeration. No code shared with the author programs.
(1) 3D theory, slice 2x2: Tr M^2 and Tr M^3 against counting ALL even sets of plaquettes of the tori 2x2x2 and 2x2x3 (null space over GF(2)).
(2) 4D theory, slice 2x2x2: M built by listing ALL 2^24 sets of slice plaquettes; largest eigenvalue by Lanczos; compare argv[1..2] (bracket printed by code/z2_layer.c for the slice 2 2 2).
(3) 4D torus 2x2x2x3 computed twice, as Tr M(2,2,2)^3 and as Tr M(2,2,3)^2 (this tests the 2^25 matrix that the certificate uses).
(4) the order of the numbers W^(1/volume) used in the upper bound of Lemma 4."""
import sys,itertools,math
import numpy as np
from scipy.sparse.linalg import LinearOperator,eigsh
t=41/125
def lattice(sd):
    n=len(sd); st=list(itertools.product(*[range(x) for x in sd])); ix={v:k for k,v in enumerate(st)}
    sh=lambda v,i: tuple((v[k]+(k==i))%sd[k] for k in range(n)); L=lambda v,i: n*ix[v]+i
    pl=[(1<<L(v,i))^(1<<L(sh(v,i),j))^(1<<L(sh(v,j),i))^(1<<L(v,j)) for v in st for i in range(n) for j in range(i+1,n)]
    ends=[(ix[v],ix[sh(v,i)]) for v in st for i in range(n)]
    return st,sh,L,pl,ends,n*len(st)
def nullspace_poly(sd):
    pl=lattice(sd)[3]; piv={}; ker=[]
    for k,b in enumerate(pl):
        x,c=b,1<<k
        while x:
            p=x.bit_length()-1
            if p in piv: x^=piv[p][0]; c^=piv[p][1]
            else: piv[p]=(x,c); break
        if not x: ker.append(c)
    a=np.zeros(1,dtype=np.uint64)
    for c in ker: a=np.concatenate([a,a^np.uint64(c)])
    return np.bincount(np.bitwise_count(a).astype(int)),len(pl),len(ker)
def cycles(sd):
    """basis in echelon form (each basis cycle has a private link), and the coordinate map"""
    st,sh,L,pl,ends,E=lattice(sd); par=list(range(len(st)))
    # null space of the vertex-link incidence matrix by elimination on links
    rows=[sum(1<<l for l in range(E) if (ends[l][0]==v)!=(ends[l][1]==v)) for v in range(len(st))]; piv={}
    for r in rows:
        for p,q in piv.items():
            if r>>p&1: r^=q
        if r:
            p=(r&-r).bit_length()-1
            for k in piv:
                if piv[k]>>p&1: piv[k]^=r
            piv[p]=r
    free=[l for l in range(E) if l not in piv]; basis=[(1<<f)|sum(1<<p for p,q in piv.items() if q>>f&1) for f in free]
    co=lambda S: sum(1<<k for k,f in enumerate(free) if S>>f&1)
    return pl,basis,co,E
def lens(basis):
    a=np.zeros(1,dtype=np.uint64)
    for c in basis: a=np.concatenate([a,a^np.uint64(c)])
    return a,np.bitwise_count(a)
def wht(a):
    h=1; N=len(a)
    while h<N:
        r=a.reshape(-1,2,h); x=r[:,0,:]-r[:,1,:]; r[:,0,:]+=r[:,1,:]; r[:,1,:]=x; h*=2
    return a
# input for cw223.c: argument --slice223
if '--slice223' in sys.argv:
    pl,ba,co,E=cycles((2,2,3)); print(len(ba),len(pl)); print(*ba); print(*[co(p) for p in pl]); sys.exit()
# (1)
pl,ba,co,E=cycles((2,2)); cyc,ln=lens(ba); N=len(cyc); M=np.zeros((N,N))
for A in range(1<<len(pl)):
    d=0
    for k in range(len(pl)):
        if A>>k&1: d^=pl[k]
    c=co(d); 
    for s in range(N): M[s,s^c]+=t**int(ln[s])*t**bin(A).count("1")
for L in (2,3):
    p,np_,k=nullspace_poly((2,2,L)); Wd=sum(int(c)*t**i for i,c in enumerate(p)); Wt=np.trace(np.linalg.matrix_power(M,L))
    print("3D 2x2x%d: %d plaquettes, 2^%d even sets, W=%.15f, Tr M^%d=%.15f, rel diff %.1e"%(L,np_,k,Wd,L,Wt,abs(Wt/Wd-1)))
lam22=max(np.linalg.eigvals(M).real); print("   slice 2x2 (all with the 4 plaquettes kept distinct) lambda=%.12f"%lam22)
# (2)
pl,ba,co,E=cycles((2,2,2)); cyc,ln=lens(ba); N=len(cyc); n3=len(pl); print("slice 2x2x2: links %d plaquettes %d cycles 2^%d"%(E,n3,len(ba)))
a=np.zeros(1,dtype=np.uint32); 
for p in pl: a=np.concatenate([a,a^np.uint32(co(p))])
cnt=np.bitwise_count(np.arange(len(a),dtype=np.uint32)); b=np.bincount(a,weights=t**cnt.astype(float),minlength=N); del a,cnt
D=t**ln.astype(float); rD=np.sqrt(D); bh=wht(b.copy())
sym=lambda v: rD*(wht(bh*wht(rD*np.ravel(v)))/N)
w,v=eigsh(LinearOperator((N,N),matvec=sym,dtype=float),k=2,which='LA',tol=1e-13); l222=w[-1]
r=np.linalg.norm(sym(v[:,-1])-l222*v[:,-1]); print("   direct enumeration of 2^%d plaquette sets: lambda=%.12f (residual %.1e), second %.6f"%(n3,l222,r,w[0]))
if len(sys.argv)>2: print("   authors' program: [%s, %s] contains it: %s"%(sys.argv[1],sys.argv[2],float(sys.argv[1])-1e-11<=l222<=float(sys.argv[2])+1e-11))
W2222=float((b*b)@(wht(wht(D.copy())**2)/N))
# orbits of cycles under the 8 translations, 6 permutations, 8 reflections
st,sh,Lk,_,_,_=lattice((2,2,2)); inv={c:k for k,c in enumerate(cyc.tolist())}; best=cyc.copy()
for pm in itertools.permutations(range(3)):
    for tr in st:                                   # on side 2 a reflection of a coordinate permutes the two parallel links; include it
        for fl in st:
            img=np.zeros_like(cyc)
            for v_ in st:
                for i in range(3):
                    x=[(v_[pm[k]]+tr[k]) %2 for k in range(3)]; j=[k for k in range(3) if pm[k]==i][0]
                    if fl[j]: x[j]^=1               # exchanges the two parallel links in direction j
                    img^=((cyc>>np.uint64(Lk(v_,i)))&np.uint64(1))<<np.uint64(Lk(tuple(x),j))
            best=np.minimum(best,img)
rep,mult=np.unique(best,return_counts=True); tot=0.
def cubic(s):
    e=np.zeros(N); e[s]=1; x=sym(e); return x@sym(x)
for s,m in zip(rep.tolist(),mult): tot+=m*cubic(inv[s])
q=np.random.default_rng(5).integers(0,N,6); assert max(abs(cubic(x)/cubic(inv[int(best[x])])-1) for x in q)<1e-9      # invariance spot check
print("   orbits %d; W(2,2,2,3) = Tr M(2,2,2)^3 = %.13f"%(len(rep),tot))
# (3)
pl,ba,co,E=cycles((2,2,3)); cyc,ln=lens(ba); N=len(cyc); D=t**ln.astype(np.float64); del cyc,ln
b=np.zeros(N); b[0]=1; ix=np.arange(N,dtype=np.uint32)
for p in pl: b=b+t*b[ix^np.uint32(co(p))]
del ix; wht(D); D*=D; wht(D); D/=N; W3=float((b*b)@D); print("slice 2x2x3: links %d plaquettes %d cycles 2^%d; W(2,2,2,3) = Tr M(2,2,3)^2 = %.13f, rel diff %.1e"%(E,len(pl),len(ba),W3,abs(W3/tot-1)))
# (4)
seq=[("W(2222)^(1/16)",W2222**(1/16)),("W(2223)^(1/24)",W3**(1/24)),("lambda(222)^(1/8)",l222**(1/8)),("lambda(223)^(1/12), certified upper bound",1.137901**(1/12)),("lower bound (1+3t^6)(1+t^6) of the infinite lattice",(1+3*t**6)*(1+t**6))]
for a_,b_ in seq: print("   %-55s %.9f"%(a_,b_))
print("   decreasing:",all(x[1]>=y[1] for x,y in zip(seq,seq[1:])))
