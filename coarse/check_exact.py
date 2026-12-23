# Exact transfer matrices: random kernels, Ising rings, rotor chains with values in finite sets, all in floating point.
import numpy as np, sys, time
from scipy.sparse.linalg import eigsh, LinearOperator
rng=np.random.default_rng(5); t0=time.time()
Kc=.5*np.log(1+np.sqrt(2))
def report(lam,G,L,E,mult=1.0):
    """lam: eigenvalues/top (k), G: array (nz,k,k) = psi^T diag(W_z) psi, mult: symmetry factor for the z not listed"""
    p=lam**L; Z1=p.sum(); Z2=(p**2).sum()
    n2=np.sqrt(np.einsum('zij,i,j->z',G**2,p,p)); P=np.log(Z1**2/Z2); Dc=2*np.log(mult*n2.sum()/np.sqrt(Z2))
    keep=mult*(G[:,:,0]**2/G[:,0,0][:,None]).sum(0); dbar=1-(p*keep).sum()/Z1
    return P,Dc,P-Dc,-2*np.log(1-dbar),1-keep
def groups(E,tol=1e-7):
    g=[[0]]
    for i in range(1,len(E)):
        if E[i]-E[g[-1][0]]<tol: g[-1].append(i)
        else: g.append([i])
    return g
if 'R' in sys.argv[1]:
    bad=dict(A=0,B=0,chain=0); miss=dict(w1=0,w2=0,w3=0); n=0
    for it in range(400):
        N=12; r=rng.integers(1,7); a=rng.random((N,r))**rng.integers(1,6)*(1 if it%2 else rng.choice([-1,1],(N,r)))
        k=a@np.diag(rng.random(r)**3)@a.T; ev,psi=np.linalg.eigh(k); ev=np.maximum(ev[::-1],0); psi=psi[:,::-1]
        lab2=rng.integers(0,6,N); lab1=lab2//2
        HS=np.linalg.norm(k); tr=np.trace(k); P=2*np.log(tr/HS)
        def Dcf(lab): return 2*np.log(sum(np.linalg.norm(k[np.ix_(lab==u,lab==u)]) for u in set(lab))/HS)
        D1,D2=Dcf(lab1),Dcf(lab2)
        w=rng.dirichlet(np.ones(4),N).T; s=np.sqrt(w); D3=2*np.log(sum(np.linalg.norm(k*np.outer(s[z],s[z])) for z in range(4))/HS)
        keep=0
        for u in set(lab1):
            m=lab1==u; nu=(psi[m,0]**2).sum()
            if nu>0: keep+=(ev*(psi[m,0]@psi[m])**2).sum()/nu
        B=-2*np.log(keep/tr); keepw=sum((ev*((psi[:,0]*w[z])@psi)**2).sum()/(w[z]@psi[:,0]**2) for z in range(4)); Bw=-2*np.log(keepw/tr)
        e=1e-9; n+=1
        bad['A']+= not(-e<=D1<=P+e and -e<=D3<=P+e); bad['chain']+= not(D1<=D2+e and D2<=P+e); bad['B']+= not(P-D1<=B+e and P-D3<=Bw+e)
        miss['w1']+= P-D1>B/2+e; miss['w2']+= D3>P/2; miss['w3']+= P-D1>1e-3
    print("R random kernels (half of them with signs):",n,"violations",bad,"| planted wrong statements caught (B/2, Dc<=P/2, fine=0):",miss)
def ising(N,K):
    q=2**N; x=((np.arange(q)[:,None]>>np.arange(N))&1)*2-1
    V=np.exp(.5*K*(x*np.roll(x,1,1)).sum(1)); return x,V
def fibres(x,M):
    N=x.shape[1]; s=x.reshape(-1,N//M,M).sum(2); s=(s+M)//2; lab=np.zeros(len(x),int)
    for i in range(N//M): lab=lab*(M+1)+s[:,i]
    return np.unique(lab,return_inverse=True)[1]
if 'I' in sys.argv[1]:
    N=12; L=6
    print("I Ising ring N=12=2L, full spectrum. K, gap*L | M (l/L) : P Dc fine bound(B) | kappa_eff = l/sup Var/<r,Hr>")
    for K in (.2,.35,Kc,.55,.8):
        x,V=ising(N,K); t=np.array([[np.exp(K),np.exp(-K)],[np.exp(-K),np.exp(K)]]); T=np.ones((1,1))
        for _ in range(N): T=np.kron(T,t)
        T=T*np.outer(V,V); ev,psi=np.linalg.eigh(T); ev=ev[::-1]; psi=psi[:,::-1]; del T
        lam=np.maximum(ev/ev[0],1e-300); E=-np.log(lam); p=lam**L; Z1=p.sum(); Z2=(p**2).sum(); P=np.log(Z1**2/Z2)
        k=(psi*p)@psi.T; out=[]
        for M in (2,3,4,6):
            lab=fibres(x,M); o=np.argsort(lab,kind='stable'); st=np.r_[0,np.flatnonzero(np.diff(lab[o]))+1]
            kk=k[np.ix_(o,o)]**2; N2=np.add.reduceat(np.add.reduceat(kk,st,0),st,1); del kk
            Dc=2*np.log(np.sqrt(np.diag(N2)).sum()/np.sqrt(Z2))
            ps=psi[o]; A=np.add.reduceat(ps*ps[:,:1],st,0)/np.sqrt(np.add.reduceat(ps[:,0]**2,st))[:,None]   # rows u: E[r_n|u] sqrt(nu)
            keep=(A**2).sum(0); B=-2*np.log((p*keep).sum()/Z1)
            Eh=1/np.sqrt(E[1:]); Cm=A[:,1:]*Eh
            op=LinearOperator((len(Eh),)*2,matvec=lambda v:Eh*Eh*v.ravel()-Cm.T@(Cm@v.ravel()))
            top=eigsh(op,k=1,which='LA',tol=1e-5,return_eigenvectors=False)[0]
            out.append(f"{M}({M/L:.2f}): {Dc:.4f} {P-Dc:.4f} {B:.4f} |{M/top:.2f}")
        print(f"K={K:.4f} gapL={E[1]*L:.3f} P={P:.4f}  "+"  ".join(out),flush=True)
        del k,psi
def chain(vec,N,beta,nev,h=None):
    q=len(vec); t=np.exp(beta*(vec@vec.T)); b=np.exp(.5*beta*(vec@vec.T)); sh=(q,)*N; V=np.ones(sh)
    for i in range(N):
        j=(i+1)%N; s=[1]*N; s[i]=q; s[j]=q
        V=V*(b.reshape(s))
    def mv(v):
        a=v.reshape(sh)*V
        for i in range(N): a=np.tensordot(t,a,axes=(1,N-1))
        return (a*V).ravel()
    ev,psi=eigsh(LinearOperator((q**N,)*2,matvec=mv,dtype=float),k=nev,which='LA',tol=1e-9,v0=np.ones(q**N)+.1*rng.random(q**N))
    o=np.argsort(-ev); ev=ev[o]; psi=psi[:,o]; psi*=np.sign(psi[:,0].sum()); return ev/ev[0],psi
def Wblock(vec,M):
    q=len(vec); idx=np.indices((q,)*M).reshape(M,-1); s=vec[idx].sum(0)@vec.T; m=(s>s.max(1,keepdims=True)-1e-9).astype(float)
    return (m/m.sum(1,keepdims=True)).T       # (q, q^M): direction of the block sum, ties shared
def run(name,vec,N,Ms,betas,nev,Ls):
    print(f"{name}: chain of {N} sites, block picture = nearest element to the block sum, {nev} levels")
    for beta in betas:
        lam,psi=chain(vec,N,beta,nev); E=-np.log(np.maximum(lam,1e-300)); g=groups(E)
        for M in Ms:
            W=Wblock(vec,M); q=len(vec); nb=N//M; Gs=[]
            for z in np.ndindex(*(q,)*(nb-1)):
                w=W[0]
                for zi in z: w=np.multiply.outer(w,W[zi]).ravel()
                nz=np.flatnonzero(w); ph=psi[nz]*np.sqrt(w[nz])[:,None]; Gs.append(ph.T@ph)
            G=np.array(Gs); s=[]
            for L in Ls:
                P,Dc,f,B,d=report(lam,G,L,E,mult=q)
                s.append(f"L={L}(l/L={M/L:.2f}) P={P:.4f} Dc={Dc:.4f} fine={f:.4f} B={B:.4f}")
            dm=[d[a].mean() for a in g]; kp=min(M*E[a[0]]/max(dd,1e-12) for a,dd in list(zip(g,dm))[1:-1])
            print(f" beta={beta:.2f} gap={E[1]:.3f} M={M} "+" ; ".join(s)+f" | d_1={dm[1]:.3f} min l*E_n/delta_n={kp:.2f} [tail e^-EL {lam[-1]**Ls[0]:.0e}, t={time.time()-t0:.0f}s]",flush=True)
if 'J' in sys.argv[1]:
    N=16; L=8; nev=120
    print("J Ising ring N=16=2L, 120 levels, blocks 2,4,8 nested (chain rule)")
    v=np.array([[1.],[-1.]])
    for K in (.35,Kc,.5):
        lam,psi=chain(v,N,K,nev); E=-np.log(lam); x=1-2*(np.indices((2,)*N).reshape(N,-1).T); s=[]
        for M in (8,4,2):
            lab=fibres(x,M); G=np.array([psi[lab==u].T@psi[lab==u] for u in range(lab.max()+1)])
            P,Dc,f,B,d=report(lam,G,L,E); s.append(f"M={M}(l/L={M/L:.2f}): Dc={Dc:.4f} fine={f:.4f} B={B:.4f} d1={d[1]:.3f} d2={d[2]:.3f}")
        print(f" K={K:.4f} gapL={E[1]*L:.3f} P={P:.4f} "+" ; ".join(s)+f" [tail {lam[-1]**L:.0e}, {time.time()-t0:.0f}s]",flush=True)
ph=(1+5**.5)/2
ico=np.array([[0,a,b*ph] for a in(1,-1) for b in(1,-1)]+[[a,b*ph,0] for a in(1,-1) for b in(1,-1)]+[[b*ph,0,a] for a in(1,-1) for b in(1,-1)])/np.sqrt(1+ph*ph)
octa=np.array([[1,0,0],[-1,0,0],[0,1,0],[0,-1,0],[0,0,1],[0,0,-1.]])
tt=np.array([[s if i==j else 0 for j in range(4)] for i in range(4) for s in(1,-1)]+[[a/2,b/2,c/2,d/2] for a in(1,-1) for b in(1,-1) for c in(1,-1) for d in(1,-1)],float)
if 'O' in sys.argv[1]: run("O(3), 12 vertices of the icosahedron",ico,4,(2,),(.5,1,1.5,2,3),200,(2,4,8))
if 'P' in sys.argv[1]: run("O(3), 6 vertices of the octahedron",octa,6,(2,3),(.5,.8,1.1,1.4),120,(3,6,12))
if 'S' in sys.argv[1]: run("SU(2) x SU(2) principal chiral chain, 24 group elements",tt,4,(2,),(.5,1.5,2.5),60,(4,8))
