# Program B. Same quantity as program A, by direct second-order Laplace expansion in position space.
# Different gauge (maximal tree inside the box + three residual conditions), no ghosts, different coordinates U = sqrt(1-v^2) + i v.sigma,
# vertices extracted by truncated polynomial algebra from (1/2) tr(U1 U2 U3^+ U4^+); dense covariances, no use of translation invariance.
import numpy as np, itertools, sys, ctypes, os, time
LIB=os.path.abspath("pairs.dylib")      # built from pairs.c by run.sh
# --- polynomials in y[i,a] (variable 3*i+a), dict {sorted tuple: coef}, truncated at degree 4
def pm(p,q):
    r={}
    for a,x in p.items():
        for b,y in q.items():
            if len(a)+len(b)<=4: k=tuple(sorted(a+b)); r[k]=r.get(k,0.)+x*y
    return r
def pa(*ps):
    r={}
    for s,p in ps:
        for k,x in p.items(): r[k]=r.get(k,0.)+s*x
    return r
def quat(i,sg):                                   # v = y/2 (g counted by the degree)
    v=[{(3*i+a,):0.5*sg} for a in range(3)]; v2=pa(*[(1.,pm(x,x)) for x in v])
    return [pa((1.,{():1.}),(-.5,v2),(-.125,pm(v2,v2)))]+v
def qm(p,q):                                      # (p0 + i p.s)(q0 + i q.s) = p0q0 - p.q + i(p0 q + q0 p - p x q).s
    e=[pa((1.,pm(p[0],q[0])),*[(-1.,pm(p[a],q[a])) for a in (1,2,3)])]
    for a in (1,2,3):
        b,c=a%3+1,(a+1)%3+1
        e.append(pa((1.,pm(p[0],q[a])),(1.,pm(q[0],p[a])),(-1.,pm(p[b],q[c])),(1.,pm(p[c],q[b]))))
    return e
def vertices():
    r=qm(qm(qm(quat(0,1.),quat(1,1.)),quat(2,-1.)),quat(3,-1.))[0]
    return {n:{k:4*x for k,x in r.items() if len(k)==n and abs(x)>1e-15} for n in (2,3,4)}   # beta = 4/g^2
VT=vertices()
def setup(dims):
    d=len(dims); V=int(np.prod(dims)); X=np.array(list(itertools.product(*[range(n) for n in dims]))); st=np.array([int(np.prod(dims[i+1:])) for i in range(d)])
    # colour signs: crossing direction 0 conjugates with i s3: colours 1,2 flip; direction 1 with i s1: colours 2,3 flip
    F=np.ones((d,3)); F[0]=[-1,-1,1]; F[1]=[1,-1,-1]
    def step(x,mu):
        y=x.copy(); y[mu]+=1; s=np.ones(3)
        if y[mu]==dims[mu]: y[mu]=0; s=F[mu].copy()
        return y,s
    L=lambda x,mu: d*int(x@st)+mu
    pl=[];ps=[]
    for x in X:
        for m,n in itertools.combinations(range(d),2):
            xm,sm=step(x,m); xn,sn=step(x,n)
            pl.append([L(x,m),L(xm,n),L(xn,m),L(x,n)]); ps.append([np.ones(3),sm,sn,np.ones(3)])
    # maximal tree: x -> x - e_mu for the last nonzero coordinate; no link crosses the boundary
    tree=[]
    for x in X:
        nz=np.nonzero(x)[0]
        if len(nz): y=x.copy(); y[nz[-1]]-=1; tree.append(L(y,nz[-1]))
    r0=np.zeros(d,int); a0=r0.copy(); a0[0]=dims[0]-1; a1=r0.copy(); a1[1]=dims[1]-1
    return V,d,np.array(pl),np.array(ps),np.array(tree),L(a0,0),L(a1,1)       # l0, l1: closing links of the two twisted directions, on lines from the root
def WB(dims,parts=False,plant=None,gauss=False,cubic=True):
    V,d,pl,ps,tree,l0,l1=setup(dims); N=d*V; nP=len(pl); C=[]; logdet=0.
    for a in range(3):
        K=np.zeros((N,N))
        for k,x in VT[2].items():
            (i,ai),(j,aj)=divmod(k[0],3),divmod(k[1],3)
            assert ai==aj
            if ai!=a: continue
            # weight exp(x y_i y_j) => K symmetric with -K_ij/2 ... accumulate
            np.add.at(K,(pl[:,i],pl[:,j]),-x*ps[:,i,a]*ps[:,j,a]); np.add.at(K,(pl[:,j],pl[:,i]),-x*ps[:,i,a]*ps[:,j,a])
        fix=set(tree.tolist()); fix.add(l0 if a in (0,1) else l1); fr=np.array([q for q in range(N) if q not in fix])
        Kf=K[np.ix_(fr,fr)]; del K; assert np.allclose(Kf,np.rint(Kf),atol=1e-12); np.rint(Kf,out=Kf)
        logdet+=2*np.log(np.diag(np.linalg.cholesky(Kf))).sum()
        if gauss: continue
        X=np.linalg.inv(Kf)
        for _ in range(2):                                      # refinement with an exact residual: K is an integer matrix, X = Xh + Xl with K Xh exact
            R=np.rint(X*2**26); R/=2**26; Y=Kf@R; np.negative(Y,out=Y); Y[np.diag_indices(len(Y))]+=1; R-=X; Y+=Kf@R; del R; X+=X@Y; del Y; X=(X+X.T)/2
        del Kf; c=np.zeros((N,N)); c[np.ix_(fr,fr)]=X; del X; C.append(c)
    if gauss: return -0.5*logdet
    # quartic: Wick on every monomial
    blk=np.stack([np.stack([np.stack([C[a][pl[:,i],pl[:,j]]*ps[:,i,a]*ps[:,j,a] for j in range(4)],-1) for i in range(4)],-2) for a in range(3)],-3)  # [P,a,i,j]
    def cv(p,q): (i,a),(j,b)=divmod(p,3),divmod(q,3); return blk[:,a,i,j] if a==b else 0.
    Q=0.
    for (p,q,r,s),x in VT[4].items(): Q+=x*np.sum(cv(p,q)*cv(r,s)+cv(p,r)*cv(q,s)+cv(p,s)*cv(q,r))
    # Haar density (1-v^2)^(-1/2), v = g y/2: +g^2 y^2/8 ; residual gauge-fixing Jacobian (2 w0)^2 (2 w1): -(g^2/8)(2 y0^2 + y1^2)
    H=sum(np.trace(c) for c in C)/8
    J=-(2*sum(C[a][l0,l0] for a in range(3))+sum(C[a][l1,l1] for a in range(3)))/8
    if plant=='nohaar': H=0.
    if plant=='nojac': J=0.
    # cubic
    I=[[],[],[]];cf=[]
    for k,x in VT[3].items():
        t=sorted((divmod(p,3)[::-1] for p in k)); assert [z[0] for z in t]==[0,1,2]
        for a in range(3): I[a].append(pl[:,t[a][1]])
        cf.append(x*np.prod([ps[:,t[a][1],a] for a in range(3)],axis=0))
    I=[np.concatenate(z).astype(np.int32) for z in I]; cf=np.concatenate(cf)
    keep=(~np.isin(I[0],np.r_[tree,l0]))&(~np.isin(I[1],np.r_[tree,l0]))&(~np.isin(I[2],np.r_[tree,l1]))
    I=[z[keep] for z in I]; cf=cf[keep]; n=len(cf)
    lib=ctypes.CDLL(LIB); lib.pairs.restype=ctypes.c_double; ip=ctypes.POINTER(ctypes.c_int); dp=ctypes.POINTER(ctypes.c_double)
    S=0.5*lib.pairs(n,N,*[z.ctypes.data_as(ip) for z in I],cf.ctypes.data_as(dp),*[z.ctypes.data_as(dp) for z in C])
    if n<4000:                                      # numpy cross-check of the C loop
        S2=0.5*np.einsum('m,n,mn->',cf,cf,C[0][np.ix_(I[0],I[0])]*C[1][np.ix_(I[1],I[1])]*C[2][np.ix_(I[2],I[2])]); assert abs(S-S2)<1e-8*max(1,abs(S))
    r=np.array([S,Q,H,J]); return (r.sum(),r) if parts else r.sum()
if __name__=="__main__":
    print("cubic vertex monomials",len(VT[3]),"quartic",len(VT[4]))
    print("2D exact V/32:")
    for dm in ((1,1),(2,3),(3,3),(4,5)): print("  ",dm,f"{WB(dm):.13f} exact {np.prod(dm)/32:.13f}")
    for p in ('nohaar','nojac'): print("   planted",p,f"(3,3) {WB((3,3),plant=p):.8f} -> caught {abs(WB((3,3),plant=p)-9/32)>1e-6}")
    from prog_a import W
    print("planted errors in 4D, box (2,2,3,4), A against B:")
    b=WB((2,2,3,4))
    for p in (None,'nohaar','ghostsign','halfsunset'): a=W((2,2,3,4),plant=p); print(f"   {str(p):10s} A {a:.10f} B {b:.10f} -> {'agree' if abs(a-b)<1e-9 else 'CAUGHT'}")
    print("A versus B:")
    for dm in ((1,1,1),(2,3,2),(1,1,1,1),(1,1,2,3),(2,2,2,2),(3,2,2,3),(2,2,3,4),(3,3,3,3),(1,1,4,4),(1,1,8,8),(2,2,4,4),(4,4,4,4)):
        t=time.time(); a=W(dm); b=WB(dm); print("  ",dm,f"A {a:.11f}  B {b:.11f}  diff {a-b:+.1e}  ({time.time()-t:.1f}s)",flush=True)
