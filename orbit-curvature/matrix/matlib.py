"""Library for MATRIX.md: orbit space of a row of n plaquettes, SU(2). t = tr/2, x = 4/g^4, F = 2 phi, phi = -log psi_0.
Pointwise criterion with a symmetric matrix field B_i (i, j, k: horizontal indices, B[i;jk] = B[i;kj]):
  class R : V - div_F B - sum_i B_i^2 >= mu                    (matrix weights, B_i = (nabla_i W) W^-1)
  class R': V - div_F B - sum_ij s_ij s_ij >= mu, s = part of B symmetric in (i,j)   (uses that X is a gradient)
V = 1/2 + Q + Hess F on horizontal vectors. The geometry follows ../weights_num.py; Q instead of S is new."""
import numpy as np, itertools
def mul(p,q): return np.concatenate([p[...,:1]*q[...,:1]-(p[...,1:]*q[...,1:]).sum(-1,keepdims=True), p[...,:1]*q[...,1:]+q[...,:1]*p[...,1:]+np.cross(p[...,1:],q[...,1:])],-1)
cj=np.array([1,-1,-1,-1.])
def rot(q):
    a,b,c,d=np.moveaxis(q,-1,0); return np.stack([np.stack([1-2*(c*c+d*d),2*(b*c-a*d),2*(b*d+a*c)],-1),np.stack([2*(b*c+a*d),1-2*(b*b+d*d),2*(c*d-a*b)],-1),np.stack([2*(b*d-a*c),2*(c*d+a*b),1-2*(b*b+c*c)],-1)],-2)
def cross(v): z=np.zeros(v.shape[:-1]); return np.stack([np.stack([z,-v[...,2],v[...,1]],-1),np.stack([v[...,2],z,-v[...,0]],-1),np.stack([-v[...,1],v[...,0],z],-1)],-2)
class Row:
    def __init__(s,n,reach=9,cross13=True):
        s.n=n; s.Lk=3*n+1; s.h=3*n-3 if n>1 else 1; b=lambda i:i; t=lambda i:n+i; v=lambda i:2*n+i; site=lambda i,k:2*i+k
        s.links=[(site(i,0),site(i+1,0)) for i in range(n)]+[(site(i,1),site(i+1,1)) for i in range(n)]+[(site(i,0),site(i,1)) for i in range(n+1)]
        P=lambda i:[(b(i),1),(v(i+1),1),(t(i),-1),(v(i),-1)]
        rect=lambda i,j:[(b(k),1) for k in range(i,j+1)]+[(v(j+1),1)]+[(t(k),-1) for k in range(j,i-1,-1)]+[(v(i),-1)]
        s.loops=[P(i) for i in range(n)]; s.sup=[(i,) for i in range(n)]
        for i in range(n):
            for j in range(i+1,min(n,i+reach)): s.loops.append(rect(i,j)); s.sup.append(tuple(range(i,j+1)))
        if cross13:
            for i in range(n-2): s.loops.append(P(i)+[(b(i),1),(b(i+1),1)]+P(i+2)+[(b(i+1),-1),(b(i),-1)]); s.sup.append((i,i+2))   # centre parity of the pair, not simple
        s.m=len(s.loops)
        s.mir=[s.sup.index(tuple(sorted(n-1-k for k in u))) for u in s.sup]
    def geometry(s,U):
        n,Lk,h=s.n,s.Lk,s.h; N=len(U); R=rot(U); m=s.m; x=np.zeros((N,m)); dx=np.zeros((N,m,3*Lk)); lap=np.zeros((N,m)); D=np.zeros((N,3*Lk,3*(2*n+2))); Mm=D.copy()
        for l,(p,q) in enumerate(s.links):
            D[:,3*l:3*l+3,3*p:3*p+3]+=np.eye(3); D[:,3*l:3*l+3,3*q:3*q+3]-=R[:,l]; Mm[:,3*l:3*l+3,3*p:3*p+3]+=np.eye(3)/2; Mm[:,3*l:3*l+3,3*q:3*q+3]+=R[:,l]/2
        Hs=[]
        for i,w in enumerate(s.loops):
            q=np.tile([1.,0,0,0],(N,1)); Y=[]
            for l,sg in w:
                if sg>0: Y.append((l,rot(q))); q=mul(q,U[:,l])
                else: q=mul(q,U[:,l]*cj); Y.append((l,-rot(q)))
            x[:,i]=q[:,0]; H=np.zeros((N,3*Lk,3*Lk)); C=cross(q[:,1:])
            for a,(l,Ya) in enumerate(Y):
                dx[:,i,3*l:3*l+3]-=.5*np.einsum('nab,na->nb',Ya,q[:,1:])
                for c,(k,Yc) in enumerate(Y):
                    M=-.25*q[:,0,None,None]*np.eye(3)
                    if c!=a: M=M+(1 if a<c else -1)*.25*C
                    H[:,3*l:3*l+3,3*k:3*k+3]+=np.swapaxes(Ya,1,2)@M@Yc
            lap[:,i]=np.trace(H,axis1=1,axis2=2); Hs.append(H)
        u_,s_,vt=np.linalg.svd(D,full_matrices=True)
        if n==1: hz=(dx[:,0]/np.linalg.norm(dx[:,0],axis=1)[:,None])[:,:,None]; k0=int(np.sum(s_>1e-7,axis=1).min())
        else: hz=u_[:,:,3*(2*n+2):]; k0=s_.shape[1]
        W=np.swapaxes(vt,1,2)[:,:,:k0]/s_[:,None,:k0]; MW=Mm@W; V=.5*np.tile(np.eye(h),(N,1,1)); T=np.zeros((N,h,h,k0))
        for l in range(Lk):
            mw=MW[:,3*l:3*l+3]; K=mw@np.swapaxes(mw,1,2); X=hz[:,3*l:3*l+3]; XT=np.swapaxes(X,1,2)
            V+=np.trace(K,axis1=1,axis2=2)[:,None,None]*(XT@X)-XT@K@X                                            # S
            T+=np.einsum('ncij,nck->nijk',np.cross(X[:,:,:,None],X[:,:,None,:],axis=1),mw)   # (MW)^T [X_a, X_j]
        V+=np.einsum('najk,nbjk->nab',T,T); hT=np.swapaxes(hz,1,2)                                             # Q = S + sum over horizontal e of <C(X,e), G C(X,e)>
        return dict(x=x,J=dx@hz,lap=lap,A=np.stack([hT@H@hz for H in Hs],1),V=V)
    def haar(s,rng,N): q=rng.normal(size=(N,s.Lk,4)); return q/np.linalg.norm(q,axis=-1,keepdims=True)
    def tree(s,th,ax): V=np.tile([1.,0,0,0],(len(th),s.Lk,1)); V[:,s.n:2*s.n,:1]=np.cos(th)[...,None]; V[:,s.n:2*s.n,1:]=np.sin(th)[...,None]*ax; return V
    def fields(s,rng,N):                                  # half Haar, half with flat angle law and partly aligned axes
        k=N//2; th=np.pi*rng.random((k,s.n)); ax=rng.normal(size=(k,s.n,3)); ax+=rng.exponential(1.5,(k,1,1))*rng.normal(size=(k,1,3)); ax/=np.linalg.norm(ax,axis=-1,keepdims=True)
        return np.concatenate([s.tree(th,ax),s.haar(rng,N-k)])
    def quad2(s,p):                                       # quadrature on the orbit space of two plaquettes: Haar measure = sin^2 sin^2 dth dth dz
        k=np.arange(1,p+1); th=k*np.pi/(p+1); w=np.sin(th)**2; w/=w.sum(); z,wz=np.polynomial.legendre.leggauss(p); wz/=2; T1,T2,Z=[a.ravel() for a in np.meshgrid(th,th,z,indexing='ij')]; w3=(w[:,None,None]*w[None,:,None]*wz).ravel()
        ax=np.zeros((len(Z),2,3)); ax[:,0,2]=1; ax[:,1,2]=Z; ax[:,1,0]=np.sqrt(1-Z**2); return s.tree(np.stack([T1,T2],1),ax),w3
def monos(m,cost,deg):
    return [e for e in itertools.product(*[range(deg//c+1) for c in cost]) if sum(a*c for a,c in zip(e,cost))<=deg]
def poly(x,ex):                                           # values and first derivatives of monomials
    N,m=x.shape; E=np.array(ex); pw=[np.ones((N,m))]
    for d in range(E.max() if E.size else 0): pw.append(pw[-1]*x)
    pw=np.stack(pw); val=np.ones((N,len(ex))); f=[pw[E[:,i],:,i].T for i in range(m)]
    for i in range(m): val*=f[i]
    g=np.zeros((N,len(ex),m))
    for i in range(m):
        o=(E[:,i]>0)
        if o.any():
            r=E[:,i][o]*pw[E[:,i][o]-1,:,i].T
            for j in range(m):
                if j!=i: r=r*f[j][:,o]
            g[:,o,i]=r
    return val,g
def poly2(x,c,ex):                                        # value, gradient, second derivatives of one polynomial sum c_k x^e_k
    v,g=poly(x,ex); m=x.shape[1]; H=np.zeros((len(x),m,m)); E=np.array(ex)
    for i in range(m):
        o=E[:,i]>0; e2=E[o].copy(); e2[:,i]-=1; H[:,i]=np.einsum('nkj,k->nj',poly(x,e2)[1],c[o]*E[o,i])
    return v@c,np.einsum('nkj,k->nj',g,c),H
class Vacuum:                                             # Lap phi - |grad phi|^2 - 2 x sum t_p = e, polynomial fit (as in ../weights_num.py)
    def __init__(s,row,rng,deg,N):
        s.row=row; cost=[1]*row.n+[2 if row.n>2 else 1]*(row.m-row.n); s.ex=[e for e in monos(row.m,cost,deg) if sum(e)]; G=row.geometry(row.fields(rng,N)); s.G=G; x,J,lap=G['x'],G['J'],G['lap']; Gm=np.einsum('nih,njh->nij',J,J)
        s.LP=np.zeros((N,len(s.ex))); _,g=poly(x,s.ex); s.LP=np.einsum('nki,ni->nk',g,lap); E=np.array(s.ex)
        for i in range(row.m):
            o=E[:,i]>0; e2=E[o].copy(); e2[:,i]-=1; s.LP[:,o]+=np.einsum('nkj,nj->nk',poly(x,e2)[1],Gm[:,i])*E[o,i]
        s.GP=np.einsum('nki,nih->nkh',g,J); s.sc=1/np.sqrt((s.LP**2).mean(0)+1e-30); s.c=np.zeros(len(s.ex)+1); s.xc=0.
    def solve(s,xc):
        for z in np.linspace(s.xc,xc,1+int(np.ceil(abs(xc-s.xc)/.5)))[1:] if xc!=s.xc else []:
            LP=s.LP*s.sc; GP=s.GP*s.sc[None,:,None]; src=-2*z*s.G['x'][:,:s.row.n].sum(1)
            for k in range(30):
                gp=np.einsum('nkh,k->nh',GP,s.c[:-1]); r=LP@s.c[:-1]-(gp**2).sum(1)+src-s.c[-1]; Jm=np.concatenate([LP-2*np.einsum('nkh,nh->nk',GP,gp),-np.ones((len(r),1))],1)
                d=np.linalg.lstsq(np.concatenate([Jm,1e-7*np.eye(len(s.c))]),np.concatenate([-r,np.zeros(len(s.c))]),rcond=None)[0]; s.c=s.c+d
                if np.abs(d).max()<1e-9: break
            s.res=np.sqrt((r**2).mean())
        s.xc=xc; return s
    def F(s,G): return Ffield(G,2*s.c[:-1]*s.sc,s.ex)
def Ffield(G,c,ex):                                       # value, horizontal gradient, horizontal Hessian of F = sum c_k x^e_k
    if len(ex)==0: return np.zeros(len(G['x'])),np.zeros(G['V'].shape[:2]),np.zeros_like(G['V'])
    v,g,H=poly2(G['x'],c,ex); return v,np.einsum('ni,nih->nh',g,G['J']),np.einsum('ni,nihj->nhj',g,G['A'])+np.einsum('nij,nih,njk->nhk',H,G['J'],G['J'],optimize=True)
def terms(row,deg,local=None,parity=True,reach=None):    # monomial x (frame a) tensor (frame b . frame c); symmetrised under the mirror; centre-even if parity
    n=row.n; m=row.m; cost=[len(u) if n>2 else 1 for u in row.sup]; ex=monos(m,cost,deg); par=np.array([[1 if p in u else 0 for p in range(n)] for u in row.sup]); out=[]; seen=set()
    fr=[(b,c) for b in range(m) for c in range(b,m)]+[(-1,-1)]
    for e in ex:
        pe=np.array(e)@par
        for a in range(m):
            for b,c in fr:
                if parity and ((pe+par[a]+(par[b]+par[c] if b>=0 else 0))%2).any(): continue
                if local is not None:
                    u=set(p for i in range(m) if e[i] for p in row.sup[i])|set(row.sup[a])|(set(row.sup[b])|set(row.sup[c]) if b>=0 else set())
                    if max(u)-min(u)>local: continue
                e2=[0]*m
                for i in range(m): e2[row.mir[i]]=e[i]
                k1=(e,a,b,c); bc=tuple(sorted((row.mir[b],row.mir[c]))) if b>=0 else (-1,-1); k2=(tuple(e2),row.mir[a])+bc
                if k1 in seen or k2 in seen: continue
                seen.add(k1); seen.add(k2); out.append([k1] if k1==k2 else [k1,k2])
    return out
def features(row,G,T,rails=1,soft=.15):
    """B (N,K,h,h,h) and div B without the F part (N,K,h,h) in double precision."""
    x,J,lap,A=G['x'],G['J'],G['lap'],G['A']; N=len(x); h=row.h; exs=sorted({k[0] for o in T for k in o}); pos={e:i for i,e in enumerate(exs)}; v,g=poly(x,exs); g=np.einsum('nki,nih->nkh',g,J); Id=np.eye(h)
    HJ=np.einsum('nbhj,naj->nbah',A,J); extra=[]                                                               # Hess f_b (grad f_a)
    def one(p,gp,ga,la,fb):                               # fb = (gb,Hb.ga,gc,Hc.ga) or None for the identity
        d=(gp*ga).sum(1)+p*la
        if fb is None: M=np.tile(Id,(N,1,1)); return np.einsum('n,ni,njk->nijk',p,ga,M),d[:,None,None]*M
        gb,hb,gc,hc=fb; M=gb[:,:,None]*gc[:,None,:]; M=(M+np.swapaxes(M,1,2))/2; Q=hb[:,:,None]*gc[:,None,:]+gb[:,:,None]*hc[:,None,:]; Q=(Q+np.swapaxes(Q,1,2))/2
        return np.einsum('n,ni,njk->nijk',p,ga,M),d[:,None,None]*M+p[:,None,None]*Q
    if rails:
        for i in range(row.n):                            # t (1-t^2)^-2 grad t ^ 3: exact weight sin(theta) for one plaquette; mirrored pairs share a parameter
            if row.mir[i]<i: continue
            tt=0
            for j in {i,row.mir[i]}:
                t=x[:,j]; s=1-t*t; r=one(t/s**2,((1+3*t*t)/s**3)[:,None]*J[:,j],J[:,j],lap[:,j],(J[:,j],HJ[:,j,j],J[:,j],HJ[:,j,j])); tt=r if tt==0 else (tt[0]+r[0],tt[1]+r[1])
            extra.append(tt)
        if row.n in (2,3) and rails>1:                    # reducible fields: all pairs commute. D_ij = 1-a^2-b^2-c^2+2abc, Sg = sum of the D_ij
            def delta(i,j,k):
                a,b,c=x[:,i],x[:,j],x[:,k]; q=[i,j,k]; gg=np.stack([-2*a+2*b*c,-2*b+2*a*c,-2*c+2*a*b],1); HH=np.zeros((N,3,3)); HH[:,[0,1,2],[0,1,2]]=-2; HH[:,0,1]=HH[:,1,0]=2*c; HH[:,0,2]=HH[:,2,0]=2*b; HH[:,1,2]=HH[:,2,1]=2*a; Jq=J[:,q]
                return 1-a*a-b*b-c*c+2*a*b*c,np.einsum('ni,nih->nh',gg,Jq),np.einsum('ni,ni->n',gg,lap[:,q])+np.einsum('nij,nih,njh->n',HH,Jq,Jq,optimize=True),np.einsum('ni,nihj->nhj',gg,A[:,q])+np.einsum('nij,nih,njk->nhk',HH,Jq,Jq,optimize=True)
            at=lambda u: row.sup.index(u)
            if row.n==2: Ds=[delta(0,1,2)]; mr=[0]
            else: Ds=[delta(0,1,at((0,1))),delta(1,2,at((1,2))),delta(0,2,at((0,2)))]; mr=[1,0,2]
            Sg=sum(d[0] for d in Ds)+(soft if row.n==3 else 0); gS=sum(d[1] for d in Ds); nd=len(Ds); fr=[(d[1],d[2],d[3]) for d in Ds]; seen=set()
            hh=lambda i,j: np.einsum('nhj,nj->nh',fr[i][2],fr[j][0])                                          # Hess D_i (grad D_j)
            pre=[(np.ones(N),np.zeros((N,h)))]
            if row.n==2: a,b,c=x.T; pre+=[(a*a+b*b,2*a[:,None]*J[:,0]+2*b[:,None]*J[:,1]),(c*c,2*c[:,None]*J[:,2])]
            else: pre+=[(x[:,0]**2+x[:,2]**2,2*x[:,0,None]*J[:,0]+2*x[:,2,None]*J[:,2]),(x[:,1]**2,2*x[:,1,None]*J[:,1])]
            for i in range(nd):
                for j,k in [(j,k) for j in range(nd) for k in range(j,nd)]+[(-1,-1)]:
                    o1=(i,j,k); o2=(mr[i],)+(tuple(sorted((mr[j],mr[k]))) if j>=0 else (-1,-1))
                    if o1 in seen or o2 in seen or (row.n==2 and j<0): continue
                    seen.add(o1); seen.add(o2)
                    for f,df in pre:
                        tt=0
                        for (p,q,r) in {o1,o2}:
                            e=2 if q>=0 else 1; res=one(f/Sg**e,df/Sg[:,None]**e-e*(f/Sg**(e+1))[:,None]*gS,fr[p][0],fr[p][1],None if q<0 else (fr[q][0],hh(q,p),fr[r][0],hh(r,p))); tt=res if tt==0 else (tt[0]+res[0],tt[1]+res[1])
                        extra.append(tt)
    K=len(T)+len(extra); B=np.zeros((N,K,h,h,h)); Z=np.zeros((N,K,h,h))
    for q,o in enumerate(T):
        for e,a,b,c in o:
            r=one(v[:,pos[e]],g[:,pos[e]],J[:,a],lap[:,a],None if b<0 else (J[:,b],HJ[:,b,a],J[:,c],HJ[:,c,a])); B[:,q]+=r[0]; Z[:,q]+=r[1]
    for q,r in enumerate(extra): B[:,len(T)+q]=r[0]; Z[:,len(T)+q]=r[1]
    return B,Z
def crit(V,B,Z,gF,c,cls='R',sgn=-1,full=False):           # matrix of the criterion; sgn=+1 is the planted wrong sign
    b=np.einsum('nkijl,k->nijl',B,c,optimize=True); s=b if cls=='R' else (b+np.swapaxes(b,1,2))/2; M=V-np.einsum('nkjl,k->njl',Z,c)+np.einsum('ni,nijl->njl',gF,b)+sgn*np.einsum('nijk,nijl->nkl',s,s)
    return (M,s) if full else M
def primal(V,B,Z,gF,c=None,cls='R',tol=3e-3,verbose=False,rid=1e-10):
    """maximise mu + tau sum log det(M(c) - mu) by damped Newton."""
    N,K,h=B.shape[:3]; sc=1/np.sqrt(np.quantile((Z**2).sum((2,3)),.6,axis=0)+1e-30); B=np.array(B); B*=sc[None,:,None,None,None]; Zt=-Z*sc[None,:,None,None]+np.einsum('ni,nkijl->nkjl',gF,B,optimize=True); Bs=B if cls=='R' else (B+np.swapaxes(B,2,3))/2
    c=np.zeros(K) if c is None else c/sc
    def ev(c): s=np.tensordot(Bs,c,(1,0)); return V+np.tensordot(Zt,c,(1,0))-np.einsum('nijk,nijl->nkl',s,s),s
    low=lambda c:np.linalg.eigvalsh(ev(c)[0]).min()
    if low(c)<low(0*c): c=0*c
    mu=low(c)-.3; tau=1/(N*h)
    def obj(c,mu,tau): e=np.linalg.eigvalsh(ev(c)[0])-mu; return mu+tau*np.log(e).sum() if e.min()>0 else -np.inf
    while True:
        for it in range(12):
            M,s=ev(c); w,Q=np.linalg.eigh(M-mu*np.eye(h)); L=Q/np.sqrt(w)[:,None,:]; Dk=Zt-2*np.einsum('nkija,nijb->nkab',Bs,s,optimize=True); Dk=(Dk+np.swapaxes(Dk,2,3))/2
            Dt=np.einsum('nap,nkab,nbq->nkpq',L,Dk,L,optimize=True); g=np.concatenate([tau*np.einsum('nkpp->k',Dt),[1-tau*(1/w).sum()]]); H=np.zeros((K+1,K+1)); Tm=Dt.transpose(0,2,3,1).reshape(-1,K); H[:K,:K]=tau*Tm.T@Tm
            TT=np.zeros((N,h,h)); TT[:,range(h),range(h)]=1/w; H[:K,K]=H[K,:K]=-tau*np.einsum('nkpq,npq->k',Dt,TT); H[K,K]=tau*(1/w**2).sum()
            for q in range(0,N,400): Bt=np.einsum('nkija,nap->nijpk',Bs[q:q+400],L[q:q+400],optimize=True).reshape(-1,K); H[:K,:K]+=2*tau*Bt.T@Bt
            sd=1/np.sqrt(np.diag(H)); d=sd*np.linalg.solve(H*sd*sd[:,None]+rid*np.eye(K+1),sd*g); dec=g@d; f0=obj(c,mu,tau); t=1.
            while t>1e-6 and obj(c+t*d[:K],mu+t*d[K],tau)<f0+.1*t*dec: t/=2
            if t<=1e-6: break
            c=c+t*d[:K]; mu+=t*d[K]
            if dec<.3*tau: break
        if verbose: print(f'   tau*N*h {tau*N*h:.1e} mu {mu:.4f}',flush=True)
        if tau*N*h<tol: return c*sc,mu
        tau/=6
class Dual:
    """Upper bound: Lambda = Y C Y^T, Y_j = monomial x grad f_b, C >= 0. Value = [int <V,Lambda> + J(Lambda)] / int tr Lambda, J = sup_B <B,nabla Lambda> - q_Lambda(B)."""
    def __init__(s,row,G,V,gF,w,deg,cls='R',local=None,frames=None):
        n=row.n; s.cls=cls; cost=[len(u) if n>2 else 1 for u in row.sup]; ex=monos(row.m,cost,deg); v,g=poly(G['x'],ex); g=np.einsum('nki,nih->nkh',g,G['J']); fr=range(row.m) if frames is None else frames
        par=np.array([[1 if p in u else 0 for p in range(n)] for u in row.sup]); s.lab=[(k,b) for k in range(len(ex)) for b in fr]; s.par=[tuple((np.array(ex[k])@par+par[b])%2) for k,b in s.lab]
        s.Y=np.stack([v[:,k,None]*G['J'][:,b] for k,b in s.lab],2); s.DY=np.stack([g[:,k,:,None]*G['J'][:,b][:,None,:]+v[:,k,None,None]*G['A'][:,b] for k,b in s.lab],3)       # (N,h,K), (N,i,j,K)
        s.V=V; s.w=w; s.h=row.h; s.K=len(s.lab); s.N0=np.einsum('n,naj,nak->jk',w,s.Y,s.Y,optimize=True); s.V0=np.einsum('n,naj,nab,nbk->jk',w,s.Y,V,s.Y,optimize=True); s.ex=ex
        if cls!='R':
            h=s.h; s.ix=[(i,j,k) for i in range(h) for j in range(h) for k in range(j,h)]; E=np.zeros((len(s.ix),h,h,h))
            for q,(i,j,k) in enumerate(s.ix): E[q,i,j,k]=E[q,i,k,j]=1
            s.E=E; s.Es=(E+np.swapaxes(E,1,2))/2
    def sld(s,Lm,dL):
        if s.cls=='R':
            e,Q=np.linalg.eigh(Lm); d=np.einsum('nap,niab,nbq->nipq',Q,dL,Q,optimize=True)/(e[:,None,:,None]+e[:,None,None,:]+1e-14); return np.einsum('nap,nipq,nbq->niab',Q,d,Q,optimize=True)
        A=np.einsum('pijk,qijl,nkl->npq',s.Es,s.Es,Lm,optimize=True); r=np.einsum('pijk,nijk->np',s.E,dL)/2; tr=np.trace(A,axis1=1,axis2=2)
        return np.einsum('np,pijk->nijk',np.linalg.solve(A+1e-12*tr[:,None,None]*np.eye(len(s.E)),r[...,None])[...,0],s.E)
    def value(s,C,grad=False,gam=0.):
        YC=s.Y@C; Lm=YC@np.swapaxes(s.Y,1,2)+gam*np.eye(s.h); dL=np.einsum('nijk,nak->nija',s.DY,YC,optimize=True); dL=dL+np.swapaxes(dL,2,3); B=s.sld(Lm,dL); b=B if s.cls=='R' else (B+np.swapaxes(B,1,2))/2
        Bq=np.einsum('nijk,nijl->nkl',b,b); Jv=s.w@(np.einsum('nijk,nijk->n',B,dL)-np.einsum('nkl,nkl->n',Bq,Lm)); tV=s.w@np.trace(s.V,axis1=1,axis2=2); num=(s.V0*C).sum()+gam*tV+Jv; den=(s.N0*C).sum()+gam*s.h
        if not grad: return num/den
        BY=np.einsum('niab,nbk->niak',B,s.Y,optimize=True); M=2*np.einsum('n,niak,nial->kl',s.w,s.DY,BY,optimize=True); M=(M+M.T)/2-np.einsum('n,nak,nab,nbl->kl',s.w,s.Y,Bq,s.Y,optimize=True); return num/den,(s.V0+M-num/den*s.N0)/den,(tV-s.w@np.trace(Bq,axis1=1,axis2=2)-num/den*s.h)/den
    def minimise(s,rng,rank=None,it=300,parity=True,K0=None,eps=1e-4,proj=False):
        from scipy.optimize import minimize
        d=1/np.sqrt(np.diag(s.N0)); K=s.K; r=rank or K; mask=np.ones((K,K))
        if parity: p=np.array(s.par); mask=(p[:,None]==p[None]).all(-1).astype(float)
        if K0 is None: K0=np.eye(K)*np.array([1. if sum(s.ex[k])==0 else .15 for k,_ in s.lab])
        def f(z):
            k=z[:-1].reshape(K,K); C=(k@k.T+eps*np.eye(K))*mask; C=d[:,None]*C*d; v,g,gg=s.value(C,True,z[-1]**2 if proj else 0.); g=d[:,None]*g*d*mask; return v,np.append((2*g@k).ravel(),2*z[-1]*gg if proj else 0.)
        o=minimize(f,np.append(K0.ravel(),.3),jac=True,method='L-BFGS-B',options=dict(maxiter=it,maxcor=20)); k=o.x[:-1].reshape(K,K); C=(k@k.T+eps*np.eye(K))*mask; return o.fun,d[:,None]*C*d,(o.x[-1]**2 if proj else 0.)
