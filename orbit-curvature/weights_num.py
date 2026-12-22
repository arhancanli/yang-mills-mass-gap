"""Best constant mu in criterion (W) for a row of n plaquettes, SU(2). Usage: weights_num.py n.  x = 4/g^4.
phi = -log psi_0 is a polynomial in loop traces, fitted to Lap phi - |grad phi|^2 - 2x sum t_p = e at sampled fields (t = tr/2).
(W): 1/2 + S + 2 Hess phi + sum_l (L u_l - |grad u_l|^2) P_l >= mu on horizontal vectors, u_l = log w_l: a concave problem in u."""
import numpy as np, sys, time, itertools
from scipy.optimize import minimize
from scipy.linalg import eigh as geigh
n=int(sys.argv[1]); t00=time.time(); rng=np.random.default_rng(11+n)
def mul(p,q): return np.concatenate([p[...,:1]*q[...,:1]-(p[...,1:]*q[...,1:]).sum(-1,keepdims=True), p[...,:1]*q[...,1:]+q[...,:1]*p[...,1:]+np.cross(p[...,1:],q[...,1:])],-1)
cj=np.array([1,-1,-1,-1.])
def rot(q):
    a,b,c,d=np.moveaxis(q,-1,0); return np.stack([np.stack([1-2*(c*c+d*d),2*(b*c-a*d),2*(b*d+a*c)],-1),np.stack([2*(b*c+a*d),1-2*(b*b+d*d),2*(c*d-a*b)],-1),np.stack([2*(b*d-a*c),2*(c*d+a*b),1-2*(b*b+c*c)],-1)],-2)
def cross(v): z=np.zeros(v.shape[:-1]); return np.stack([np.stack([z,-v[...,2],v[...,1]],-1),np.stack([v[...,2],z,-v[...,0]],-1),np.stack([-v[...,1],v[...,0],z],-1)],-2)
b=lambda i:i; t=lambda i:n+i; v=lambda i:2*n+i; site=lambda i,k:2*i+k; Lk=3*n+1
links=[(site(i,0),site(i+1,0)) for i in range(n)]+[(site(i,1),site(i+1,1)) for i in range(n)]+[(site(i,0),site(i,1)) for i in range(n+1)]
P=lambda i:[(b(i),1),(v(i+1),1),(t(i),-1),(v(i),-1)]
rect=lambda i,j:[(b(k),1) for k in range(i,j+1)]+[(v(j+1),1)]+[(t(k),-1) for k in range(j,i-1,-1)]+[(v(i),-1)]
loops=[P(i) for i in range(n)]+[rect(i,j) for i in range(n) for j in range(i+1,n)]
if n==3: loops.append(P(0)+[(b(0),1),(b(1),1)]+P(2)+[(b(1),-1),(b(0),-1)])
m=len(loops); h=3*n-3 if n>1 else 1
def geometry(U,full=True):
    N=len(U); R=rot(U); x=np.zeros((N,m)); dx=np.zeros((N,m,3*Lk)); lap=np.zeros((N,m)); Hs=[]
    for i,w in enumerate(loops):
        q=np.tile([1.,0,0,0],(N,1)); Y=[]
        for l,s in w:
            if s>0: Y.append((l,rot(q))); q=mul(q,U[:,l])
            else: q=mul(q,U[:,l]*cj); Y.append((l,-rot(q)))
        x[:,i]=q[:,0]; H=np.zeros((N,3*Lk,3*Lk)) if full else None; C=cross(q[:,1:])      # y.(C z) = y.(q x z)
        for a,(l,Ya) in enumerate(Y):
            dx[:,i,3*l:3*l+3]-=.5*np.einsum('nab,na->nb',Ya,q[:,1:])
            if full:
                for c,(k,Yc) in enumerate(Y):
                    M=-.25*q[:,0,None,None]*np.eye(3)            # half of the Hessian of tr
                    if c!=a: M=M-(1 if a<c else -1)*.25*(-C)*(1)
                    H[:,3*l:3*l+3,3*k:3*k+3]+=np.swapaxes(Ya,1,2)@M@Yc
        if full: lap[:,i]=np.trace(H,axis1=1,axis2=2); Hs.append(H)
    if not full: return x,dx
    if N==1: globals()['LAST']=Hs
    D=np.zeros((N,3*Lk,3*(2*n+2))); Mm=D.copy()
    for l,(p,q) in enumerate(links):
        D[:,3*l:3*l+3,3*p:3*p+3]+=np.eye(3); D[:,3*l:3*l+3,3*q:3*q+3]-=R[:,l]; Mm[:,3*l:3*l+3,3*p:3*p+3]+=np.eye(3)/2; Mm[:,3*l:3*l+3,3*q:3*q+3]+=R[:,l]/2
    u_,s_,vt=np.linalg.svd(D,full_matrices=True)
    if n==1: hz=dx[:,0]/np.linalg.norm(dx[:,0],axis=1)[:,None]; hz=hz[:,:,None]; k0=np.sum(s_>1e-7,axis=1).min()
    else: hz=u_[:,:,3*(2*n+2):]; k0=s_.shape[1]
    W=np.swapaxes(vt,1,2)[:,:,:k0]/s_[:,None,:k0]; MW=Mm@W; S=np.zeros((N,h,h)); Pl=np.zeros((N,Lk,h,h))
    for l in range(Lk):
        K=MW[:,3*l:3*l+3]@np.swapaxes(MW[:,3*l:3*l+3],1,2); X=hz[:,3*l:3*l+3]; XT=np.swapaxes(X,1,2)
        Pl[:,l]=XT@X; S+=np.trace(K,axis1=1,axis2=2)[:,None,None]*Pl[:,l]-XT@K@X
    J=dx@hz; A=np.stack([np.swapaxes(hz,1,2)@H@hz for H in Hs],1); return x,J,lap,A,Pl,S
def haar(N,L): q=rng.normal(size=(N,L,4)); return q/np.linalg.norm(q,axis=-1,keepdims=True)
def fields(N):                                        # half Haar, half with flat angle law and partly aligned axes (tree gauge)
    U=haar(N,Lk); k=N//2; th=np.pi*rng.random((k,n)); ax=rng.normal(size=(k,n,3)); ax+=rng.exponential(1.5,(k,1,1))*rng.normal(size=(k,1,3)); ax/=np.linalg.norm(ax,axis=-1,keepdims=True)
    V=np.tile([1.,0,0,0],(k,Lk,1)); V[:,n:2*n,:1]=np.cos(th)[...,None]; V[:,n:2*n,1:]=np.sin(th)[...,None]*ax; U[:k]=V; return U
def poly(x,exps):                                     # values, first and second derivatives of monomials
    N,m_=x.shape; mx=max(max(e) for e in exps) if exps else 0; pw=np.ones((mx+1,N,m_))
    for d in range(1,mx+1): pw[d]=pw[d-1]*x
    E=np.array(exps); f=lambda i,d:(pw[np.maximum(E[:,i]-d,0),:,i].T*(np.prod([E[:,i]-r for r in range(d)],axis=0) if d else 1)*(E[:,i]>=d))
    T=[[f(i,d) for d in range(3)] for i in range(m_)]; pr=lambda ds: np.prod([T[i][ds[i]] for i in range(m_)],axis=0); z=[0]*m_
    g=[]; hs={}
    for i in range(m_):
        o=z[:]; o[i]=1; g.append(pr(o))
        for j in range(i,m_): o=z[:]; o[i]+=1; o[j]+=1; hs[i,j]=pr(o)
    return pr(z),np.stack(g,-1),hs                    # (N,K), (N,K,m), dict (N,K)
def exps(deg,idx,cost):                               # monomials in the loops idx, weighted degree <= deg
    out=[]
    for e in itertools.product(*[range(deg//cost[i]+1) if i in idx else (0,) for i in range(m)]):
        if 0<sum(a*c for a,c in zip(e,cost))<=deg: out.append(e)
    return out
cost=[1]*n+([2 if n>2 else 1]*(m-n)); GG=None
def feats(x,J,lap,ex):                                # Laplacian and horizontal gradient of monomials
    _,g,hs=poly(x,ex); G=np.einsum('nih,njh->nij',J,J); lp=np.einsum('nki,ni->nk',g,lap)
    for (i,j),H in hs.items(): lp+=(1 if i==j else 2)*H*G[:,i,j,None]
    return lp,np.einsum('nki,nih->nkh',g,J)
def logs(x,J,lap,idx):                                # u = log(1-t^2)/2
    lp=[];g=[]
    for i in idx:
        s=1-x[:,i]**2; G=(J[:,i]**2).sum(-1); d1=-x[:,i]/s; d2=-(1+x[:,i]**2)/s**2; lp.append(d1*lap[:,i]+d2*G); g.append(d1[:,None]*J[:,i])
    return np.stack(lp,1),np.stack(g,1)
Ntr,Nte={1:(1500,4000),2:(2600,9000),3:(2200,5000)}[n]; tr=geometry(fields(Ntr)); te=geometry(fields(Nte))
# geometry self-test by finite differences on one field
U0=haar(1,Lk); X0=rng.normal(size=(Lk,3)); ee=1e-3
def sh(e): a=e*X0; r=np.linalg.norm(a,axis=1,keepdims=True); return mul(np.concatenate([np.cos(r/2),np.sin(r/2)*a/r],1)[None],U0)
def full_h(U):
    x,dx=geometry(U,False); return x[0]
fd2=(full_h(sh(ee))+full_h(sh(-ee))-2*full_h(sh(0)))/ee**2; fd1=(full_h(sh(ee))-full_h(sh(-ee)))/(2*ee); g0=geometry(U0,False)[1][0]@X0.ravel()
hd=[]
for i,w in enumerate(loops):                          # Hessian of the trace, same formula as in geometry
    q=np.array([[1.,0,0,0]]); ys=[]
    for l,s in w:
        if s>0: ys.append((rot(q)@X0[l])[0]); q=mul(q,U0[:,l])
        else: q=mul(q,U0[:,l]*cj); ys.append((-rot(q)@X0[l])[0])
    Y=np.array(ys); s_=Y.sum(0); hd.append(-.25*q[0,0]*s_@s_-.5*sum(np.cross(Y[a],Y[c])@q[0,1:] for a in range(len(Y)) for c in range(a+1,len(Y))))
print(f'n={n} links {Lk} loops {m} | gradient test {np.abs(fd1-g0).max():.1e} Hessian formula {np.abs(fd2-np.array(hd)).max():.1e}',end=' ')
xh,Jh,lh,Ah,_,_=geometry(np.repeat(U0,1,0)); print('blocks',np.abs(np.array([X0.ravel()@H[0]@X0.ravel() for H in LAST])-np.array(hd)).max().round(12),'| Laplacian of single loops',np.abs(lh[0,:n]+3*xh[0,:n]).max().round(12))
Dphi={1:18,2:11,3:6}[n]; exf=exps(Dphi,range(m),cost); Ftr=feats(*tr[:3],exf); sc=1/np.sqrt((Ftr[0]**2).mean(0)+1e-30)
def vacuum(xc,c,pot=None,it=30):
    x=tr[0]; src=-2*xc*x[:,:n].sum(1) if pot is None else pot(x); LP=Ftr[0]*sc; GP=Ftr[1]*sc[None,:,None]
    for k in range(it):
        gp=np.einsum('nkh,k->nh',GP,c[:-1]); r=LP@c[:-1]-(gp**2).sum(1)+src-c[-1]; Jm=np.concatenate([LP-2*np.einsum('nkh,nh->nk',GP,gp),-np.ones((len(x),1))],1)
        d=np.linalg.lstsq(np.concatenate([Jm,1e-7*np.eye(len(c))]),np.concatenate([-r,np.zeros(len(c))]),rcond=None)[0]; c=c+d
        if np.abs(d).max()<1e-9: break
    return c,np.sqrt((r**2).mean())
def hessphi(G,c):
    x,J,lap,A,_,_=G; _,g,hs=poly(x,exf); cc=c[:-1]*sc; H=np.einsum('nki,k,nihj->nhj',g,cc,A)
    for (i,j),q in hs.items(): z=(q@cc)[:,None,None]*J[:,i,:,None]*J[:,j,None,:]; H+=z if i==j else z+np.swapaxes(z,1,2)
    return H,np.einsum('nki,k,nih->nh',g,cc,J)
def gap(c,exg,N=30000):                               # Rayleigh-Ritz on Haar samples
    x,dx=geometry(haar(N,Lk),False); v_,g,_=poly(x,exg); fv=poly(x,exf)[0]@(c[:-1]*sc); w=np.exp(-2*(fv-fv.min())); w/=w.sum()
    v_=v_-w@v_; gr=np.einsum('nki,nij->nkj',g,dx) if False else None; G=np.einsum('nia,nja->nij',dx,dx); K=np.zeros((len(exg),)*2)
    gG=np.einsum('nki,nij->nkj',g,G); K=np.einsum('n,nki,nli->kl',w,gG,g,optimize=True); Mm=np.einsum('n,nk,nl->kl',w,v_,v_,optimize=True)
    s=1/np.sqrt(np.diag(Mm)); e=np.linalg.eigvalsh(Mm*s*s[:,None]); return geigh(K*s*s[:,None],Mm*s*s[:,None]+1e-10*np.eye(len(s)),eigvals_only=True)[:2]
cls=[[*range(0)] for _ in range(0)]
cap=lambda i:[b(i),t(i)]; groups=[cap(i) for i in range(n)]+[[v(i)] for i in range(n+1)]          # rails of plaquette i, rungs
if n==1: groups=[[0,1,2,3]]
own=[[i] for i in range(n)]+[[q for q in (i-1,i) if 0<=q<n] for i in range(n+1)]
if n==1: own=[[0]]
def near(o,r): lo,hi=max(min(o)-r,0),min(max(o)+r,n-1); return list(range(lo,hi+1))
loopsupp=[[i] for i in range(n)]+[list(range(i,j+1)) for i in range(n) for j in range(i+1,n)]+([[0,1,2]] if n==3 else [])
def weightfeats(G,r,deg):
    out=[]
    for o in own:
        pl=near(o,r); idx=[i for i in range(m) if set(loopsupp[i])<=set(pl)]; ex=exps(deg,idx,cost); a,g=feats(*G[:3],ex); la,lg=logs(*G[:3],pl); out.append((np.concatenate([a,la],1),np.concatenate([g,lg],1)))
    return out
def pieces(G,c,WF,scal=None):
    H,gp=hessphi(G,c); R=.5*np.eye(h)+G[5]+2*H; out=[]
    for gi,(a,g) in enumerate(WF): out.append((-a+2*np.einsum('nkh,nh->nk',g,gp),g,G[4][:,groups[gi]].sum(1)))
    return R,out
def value(R,pc,al,sg=1):
    M=R.copy(); q=0; gus=[]
    for LB,g,Pg in pc: a=al[q:q+LB.shape[1]]; q+=LB.shape[1]; gu=np.einsum('nkh,k->nh',g,a); M+=sg*(LB@a-(gu**2).sum(1))[:,None,None]*Pg; gus.append(gu)
    return M,gus
def solve(R,pc,al=None,taus=(.5,.15,.05,.02),maxit=250):
    K=sum(p[0].shape[1] for p in pc); s=np.concatenate([1/np.sqrt((p[0]**2).mean(0)) for p in pc]); al=np.zeros(K) if al is None else al/s
    for tau in taus:
        def f(z):
            M,gus=value(R,pc,z*s); e,V=np.linalg.eigh(M); mn=e.min(); p=np.exp(-(e-mn)/tau); Z=p.sum(); p/=Z; gr=np.zeros(K); q=0
            for (LB,g,Pg),gu in zip(pc,gus):
                rho=np.einsum('ni,nai,nab,nbi->n',p,V,Pg,V,optimize=True); k=LB.shape[1]; gr[q:q+k]=rho@LB-2*np.einsum('n,nh,nkh->k',rho,gu,g,optimize=True); q+=k
            return -(mn-tau*np.log(Z)),-gr*s
        al=minimize(f,al,jac=True,method='L-BFGS-B',options=dict(maxiter=maxit,maxcor=30)).x
    return al*s
if __name__=='__main__':
    deg={1:8,2:5,3:3}[n]; g2s={1:(1e6,8,4,2,1,.5),2:(1e6,8,4,2,1.4,1),3:(1e6,4,2)}[n]; c=np.zeros(len(exf)+1); xo=0.
    if len(sys.argv)>2: g2s=[float(z) for z in sys.argv[2].split(',')]
    WFr={r:(weightfeats(tr,r,deg),weightfeats(te,r,deg)) for r in range(n)}
    for g2 in g2s:
        xc=4/g2**2
        for z in np.linspace(xo,xc,1+int(np.ceil((xc-xo)/.5)))[1:]: c,rs=vacuum(z,c)
        xo=xc; lam=gap(c,exps({1:6,2:3,3:2 if n<3 else 3}[n],range(m),cost)); s=f'g^2={g2:9.4g} x={xc:.4g} residual {rs:.1e} e0 {c[-1]:.5f} gap {lam[0]:.4f},{(lam[1] if len(lam)>1 else 0):.3f} |'
        for r in range(n):
            R,pc=pieces(tr,c,WFr[r][0]); Rt,pt=pieces(te,c,WFr[r][1]); al=solve(R,pc); a=np.linalg.eigvalsh(value(R,pc,al)[0]).min(); bt=np.linalg.eigvalsh(value(Rt,pt,al)[0]).min(axis=1)
            s+=f' range {r}: mu {a:.3f} fresh {bt.min():.3f} (0.1% {np.quantile(bt,.001):.3f})'
            if r==0: s=s.replace('|',f'| no weights {np.linalg.eigvalsh(Rt).min():.3f};',1)
        print(s,f'[{time.time()-t00:.0f}s]',flush=True)
