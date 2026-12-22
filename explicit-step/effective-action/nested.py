"""One-loop term of the block action after nested midpoint sub-steps, EXACT in the sub-steps (the whole chain is integrated at once from the
Wilson action; no replacement action).  Second order in an abelian plane wave V_m(y) = exp(i sigma_3 eps cos(p.y)); unit cell = one block.
Fine link = V u^(n)+- ... u^(1)+- .  Flat Hessian H(k) = D(k)* W D(k).  Charged fields: entry (a,b) of a loop is exp(i eps Re(c_ab e^{ipy})),
c_ab = -sgn(b-a) Theta - 2 phi_a + 2 phi_b.  Result: additive shift of the plaquette coefficient of each orientation."""
import numpy as np, itertools, scipy.sparse as sp
from scipy.linalg import cho_factor, cho_solve
class Chain:
    def __init__(s,d,dirs,w=None):
        s.d=d; s.dirs=list(dirs); n=len(dirs); R=[1]*d; lev=[None]*(n+1); lev[n]=tuple(R)
        for k in range(n,0,-1): R[dirs[k-1]]*=2; lev[k-1]=tuple(R)
        s.fine=lev[0]; ids={}; s.level=[]
        for k in range(1,n+1):
            for X in itertools.product(*[range(r) for r in lev[k]]):
                for m in range(d):
                    if m!=dirs[k-1]: ids[(k,m,X)]=len(ids); s.level.append(k)
        s.n=len(ids); s.level=np.array(s.level)
        def link(m,x):                      # letters of the fine link: (id or -1-m for V_m, power), left to right
            x=list(x); out=[]
            for k in range(1,n+1):
                e=dirs[k-1]; par=x[e]%2; x[e]//=2
                if m==e:
                    if par==0: return out[::-1]
                else: out.append((ids[(k,m,tuple(x))],1 if par==0 else -1))
            return [(-1-m,1)]+out[::-1]
        def letters(m,x,pw):
            off=np.array([xi//f for xi,f in zip(x,s.fine)]); x=[xi%f for xi,f in zip(x,s.fine)]; L=link(m,x)
            return [(i,q,off) for i,q in L] if pw==1 else [(i,-q,off) for i,q in L[::-1]]
        loops=[]; pl=[]
        for x in itertools.product(*[range(f) for f in s.fine]):
            for m in range(d):
                for q in range(m+1,d):
                    xm=list(x); xm[m]+=1; xq=list(x); xq[q]+=1
                    loops.append(letters(m,x,1)+letters(q,xm,1)+letters(m,xq,-1)+letters(q,x,-1)); pl.append((m,q))
        s.pl=pl; s.nl=len(loops); s.w=np.array([1. if w is None else w[p] for p in pl])
        P=[(i,a,l,q,off) for i,L in enumerate(loops) for a,(l,q,off) in enumerate(L)]
        s.lo=np.array([t[0] for t in P]); s.id=np.array([t[2] for t in P]); s.sg=np.array([float(t[3]) for t in P]); s.of=np.array([t[4] for t in P])
        s.ps=np.array([t[1] for t in P]); s.start=np.searchsorted(s.lo,np.arange(s.nl)); s.isu=s.id>=0
        A=[];B=[]                            # ordered pairs of fluctuation letters in one loop
        u=np.where(s.isu)[0]
        for i in range(s.nl):
            j=u[(s.lo[u]==i)] if s.nl<200 else u[np.searchsorted(s.lo[u],i):np.searchsorted(s.lo[u],i,side='right')]
            A.append(np.repeat(j,len(j))); B.append(np.tile(j,len(j)))
        s.A=np.concatenate(A); s.B=np.concatenate(B); s.sgn=np.sign(s.ps[s.B]-s.ps[s.A])
    def D(s,k):
        u=s.isu; return sp.csr_matrix((s.sg[u]*np.exp(1j*(s.of[u]@k)),(s.lo[u],s.id[u])),shape=(s.nl,s.n))
    def H(s,k): D=s.D(k); return (D.conj().T@sp.diags(s.w)@D).toarray()
    def G(s,k): c=cho_factor(s.H(k),lower=True); return cho_solve(c,np.eye(s.n,dtype=complex))
    def background(s,m,p):
        ang=np.zeros(len(s.lo),complex); V=s.id==-1-m; ph=np.exp(1j*(s.of@p)); ang[V]=s.sg[V]*ph[V]
        Th=np.bincount(s.lo,ang.real,s.nl)+1j*np.bincount(s.lo,ang.imag,s.nl); D=s.D(p)
        x=-np.linalg.solve(s.H(p),D.conj().T@(s.w*Th)); u=s.isu; ang[u]=s.sg[u]*ph[u]*x[s.id[u]]
        c=np.cumsum(ang); Th=np.add.reduceat(ang,s.start); before=c-ang-(c-ang)[s.start][s.lo]; phi=np.where(s.sg>0,before+ang,before)
        cab=-s.sgn*Th[s.lo[s.A]]-2*phi[s.A]+2*phi[s.B]; return x,Th,cab
    def gam(s,bg,p,k,Gk,Gkp):                # contribution of one k: (charged tadpole, charged fish, neutral)
        x,Th,cab=bg; A,B=s.A,s.B; w=s.w[s.lo[A]]; ss=w*s.sg[A]*s.sg[B]; ea=np.exp(1j*(s.of@k)); ep=np.exp(1j*(s.of@(k+p)))
        same=A==B; h2=np.where(same,-abs(Th[s.lo[A]])**2/4,-abs(cab)**2/4)*ss*ea[A].conj()*ea[B]
        g=Gk[s.id[B],s.id[A]]; tad=(h2*g).sum().real; neu=0.5*((-abs(Th[s.lo[A]])**2/4)*ss*ea[A].conj()*ea[B]*g).sum().real
        T=sp.csr_matrix((0.5j*cab*ss*ep[A].conj()*ea[B],(s.id[A],s.id[B])),shape=(s.n,s.n))
        T=T.toarray(); X=T@Gk; Y=T.conj().T@Gkp             # tr T* G' T G = tr (T* G')(T G)
        return tad,-(Y*X.T).sum().real,neu
    def shift(s,pols,q,Nt,Nq,sym=True,part=(0,1),raw=None):
        """Momentum p = 2 pi/Nq along q, polarisations pols; loop momenta (n+1/2) 2 pi/N, N = Nq along q and Nt across.  The value at p = 0
        (finite-size mass term, 0 in infinite volume) is subtracted.  part = (i,n): only every n-th transverse momentum (returns raw sums); raw: list of such parts to be combined.
        sym: k_r -> -k_r for r != q (exact because p is on the grid; tested).
        Returns {m: (additive shift of the coefficient of |F|^2/2, classical coefficient, value at p = 0)}"""
        d=s.d; p0=2*np.pi/Nq; p=p0*np.eye(d)[q]; z=np.zeros(d); bg={m:s.background(m,p) for m in pols}; b0={m:s.background(m,z) for m in pols}
        acc={m:np.zeros(3) for m in pols}; ac0={m:np.zeros(3) for m in pols}; half=[(2*np.pi*(n+.5)/Nt,1.) for n in range(Nt)]
        if sym: half=[(k,1. if abs(k-np.pi)<1e-9 else 2.) for k,_ in half if k<np.pi+1e-9]
        oth=[r for r in range(d) if r!=q]; tot=0
        for tr in ([] if raw else list(itertools.product(half,repeat=d-1))[part[0]::part[1]]):
            W=np.prod([t[1] for t in tr]); k=np.zeros(d); k[oth]=[t[0] for t in tr]; Gs=[]
            for n in range(Nq): k[q]=p0*(n+.5); Gs.append(s.G(k))
            for n in range(Nq):
                k[q]=p0*(n+.5); tot+=W
                for m in pols: acc[m]+=W*np.array(s.gam(bg[m],p,k,Gs[n],Gs[(n+1)%Nq])); ac0[m]+=W*np.array(s.gam(b0[m],z,k,Gs[n],Gs[n]))
        if part[1]>1 and not raw: return (tot,acc,ac0)
        for r in raw or []:
            tot+=r[0]
            for m in pols: acc[m]+=r[1][m]; ac0[m]+=r[2][m]
        geo=(2-2*np.cos(p0))/4; out={}
        for m in pols:
            x,Th,_=bg[m]; cl=(s.w*abs(Th)**2).sum()/4; g=acc[m].sum()/tot+0.5*(abs(x)**2).sum(); g0=ac0[m].sum()/tot+0.5*(abs(b0[m][0])**2).sum()
            out[m]=((g-g0)/geo,cl/geo,g0)
        return out
