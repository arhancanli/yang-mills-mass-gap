"""Referee 1, own code (nothing imported from the author): SU(2) as unit quaternions, midpoint blocking, words, Hessians, heat bath.
Fields: U has shape (4, D1, D2, D3, D4, 4). u -> exp(sY) u for a fluctuation variable."""
import numpy as np
def mul(a,b):
    a0,a1,a2,a3=np.moveaxis(a,-1,0); b0,b1,b2,b3=np.moveaxis(b,-1,0)
    return np.stack([a0*b0-a1*b1-a2*b2-a3*b3,a0*b1+a1*b0+a2*b3-a3*b2,a0*b2-a1*b3+a2*b0+a3*b1,a0*b3+a1*b2-a2*b1+a3*b0],-1)
C=np.array([1.,-1,-1,-1])
inv=lambda a:a*C
unit=lambda a:a/np.linalg.norm(a,axis=-1,keepdims=True)
haar=lambda rng,sh:unit(rng.normal(size=tuple(sh)+(4,)))
def exp(X):
    t=np.linalg.norm(X,axis=-1,keepdims=True); return np.concatenate([np.cos(t),np.sinc(t/np.pi)*X],-1)
def Ad(q):   # rotation matrix of X -> q X q^-1
    a,b,c,d=np.moveaxis(q,-1,0)
    return np.stack([np.stack([1-2*(c*c+d*d),2*(b*c-a*d),2*(b*d+a*c)],-1),np.stack([2*(b*c+a*d),1-2*(b*b+d*d),2*(c*d-a*b)],-1),np.stack([2*(b*d-a*c),2*(c*d+a*b),1-2*(b*b+c*c)],-1)],-2)
sl=lambda e,s:tuple([slice(None)]*e+[s])          # slice in axis e of a site array
sh=lambda A,m:np.roll(A,-1,axis=m)                # value at x+m
def plaq(U,m,n): return mul(mul(U[m],sh(U[n],m)),inv(mul(U[n],sh(U[m],n))))
def S(U): return sum((1-plaq(U,m,n)[...,0]).sum(axis=(-1,-2,-3,-4)) for m in range(4) for n in range(m+1,4))
def block(U,e):
    ev,od=sl(e,slice(0,None,2)),sl(e,slice(1,None,2)); a=U[e][ev]; V=[None]*4; u=[None]*4; V[e]=mul(a,U[e][od]); one=np.zeros_like(a); one[...,0]=1; u[e]=one
    for m in range(4):
        if m==e: continue
        P=U[m][ev]; Q=mul(mul(a,U[m][od]),inv(sh(a,m))); V[m]=unit(P+Q); u[m]=mul(inv(V[m]),P)
    return np.stack(V),np.stack(u),a
def merge(A,B,e):  # interleave two half lattices: A at even, B at odd positions of axis e
    s=list(A.shape); s[e]*=2; R=np.empty(s,A.dtype); R[sl(e,slice(0,None,2))]=A; R[sl(e,slice(1,None,2))]=B; return R
def unblock(V,u,e):
    one=np.zeros_like(V[e]); one[...,0]=1
    return np.stack([merge(one,V[e],e) if m==e else merge(mul(V[m],u[m]),mul(V[m],inv(u[m])),e) for m in range(4)])
def cycle(U,dirs=(0,1,2,3)):
    """returns final V and gauge-rotated u's so that unblocking gives a gauge copy of U"""
    lev=[]; X=U
    for e in dirs: X,u,a=block(X,e); lev.append([e,u,a])
    V=X; g=np.zeros(V.shape[1:]); g[...,0]=1; out=[]
    for e,u,a in reversed(lev):
        ut=np.stack([mul(mul(inv(sh(g,m)),u[m]),sh(g,m)) if m!=e else u[m] for m in range(4)]); out.append((e,ut)); g=merge(g,mul(inv(a),g),e)
    return V,out          # out: coarsest level first
def rebuild(V,lev):
    U=V
    for e,u in lev: U=unblock(U,u,e)
    return U
def words(V,lev):
    """every fine link = product of V (or 1) and u^(+-1): ids, signs, values"""
    D=V.shape[1:5]; ids=[np.full((4,)+D,-1)]; sg=[np.ones((4,)+D,int)]; val=[V]; n=0
    for e,u in lev:
        D=u.shape[1:5]; i=np.full((4,)+D,-1); k=int(np.prod(D))
        for m in range(4):
            if m!=e: i[m]=np.arange(n,n+k).reshape(D); n+=k
        s=np.ones((4,)+D,int); I=[];G=[];W=[]
        for w,(a,b,c) in enumerate(list(zip(ids,sg,val))+[(i,s,u)]):
            ia,ga,wa=[],[],[]
            for m in range(4):
                new=w==len(ids)
                if m==e:
                    one=np.zeros_like(c[m]); one[...,0]=1; ia.append(merge(np.full(D,-1),a[m],e)); ga.append(merge(b[m],b[m],e)); wa.append(merge(one,c[m],e))
                else:
                    ia.append(merge(a[m],a[m],e)); ga.append(merge(b[m],-b[m] if new else b[m],e)); wa.append(merge(c[m],inv(c[m]) if new else c[m],e))
            I.append(np.stack(ia)); G.append(np.stack(ga)); W.append(np.stack(wa))
        ids,sg,val=I,G,W
    return ids,sg,val,n
def hessian(V,lev):
    """matrix of S'' for u_l -> exp(sY_l)u_l: sum over plaquettes of c|sum X|^2 + 2v.sum_{a<b} X_a x X_b"""
    ids,sg,val,n=words(V,lev); H=np.zeros((3*n,3*n)); tot=0.
    cross=lambda v:np.stack([np.stack([0*v[:,0],-v[:,2],v[:,1]],-1),np.stack([v[:,2],0*v[:,0],-v[:,0]],-1),np.stack([-v[:,1],v[:,0],0*v[:,0]],-1)],-2)
    for m in range(4):
        for k in range(m+1,4):
            seq=[]
            for (d,h,f) in ((m,None,1),(k,m,1),(m,k,-1),(k,None,-1)):
                t=[(x[d] if h is None else sh(x[d],h),y[d] if h is None else sh(y[d],h),z[d] if h is None else sh(z[d],h)) for x,y,z in zip(ids,sg,val)]
                seq+= [(a.ravel(),b.ravel(),c.reshape(-1,4)) for a,b,c in t] if f==1 else [(a.ravel(),-b.ravel(),inv(c.reshape(-1,4))) for a,b,c in reversed(t)]
            N=len(seq[0][0]); q=np.zeros((N,4)); q[:,0]=1; R=[];I=[]
            for a,b,c in seq:
                q2=mul(q,c)
                if (a>=0).any(): R.append(np.where((b>0)[:,None,None],Ad(q),-Ad(q2))*(a>=0)[:,None,None]); I.append(np.where(a>=0,a,0))
                q=q2
            tot+=(1-q[:,0]).sum(); K=len(R); R=np.stack(R,1); I=np.stack(I,1); c=q[:,0][:,None,None]*np.eye(3); w=cross(q[:,1:])
            up=np.einsum('naji,njk,nbkl->nabil',R,c-w,R); lo=np.einsum('naji,njk,nbkl->nabil',R,c+w,R); di=np.einsum('naji,njk,nbkl->nabil',R,c,R)
            s=np.sign(np.arange(K)[:,None]-np.arange(K)[None])[None,:,:,None,None]; B=np.where(s<0,up,np.where(s>0,lo,di))
            r=(3*I)[:,:,None,None,None]+np.arange(3)[:,None]; cc=(3*I)[:,None,:,None,None]+np.arange(3)
            f=(r*(3*n)+cc)*np.ones(B.shape,int); H+=np.bincount(f.ravel(),B.ravel(),minlength=9*n*n).reshape(3*n,3*n)
    return tot,H
def heat(rng,D,b,sweeps,U=None):
    D=tuple(D)
    if U is None: U=np.zeros((4,)+D+(4,)); U[...,0]=1
    par=sum(np.indices(D))%2; bk=lambda A,m:np.roll(A,1,axis=m)
    for it in range(sweeps):
        for m in range(4):
            for p in (0,1):
                A=0
                for n in range(4):
                    if n==m: continue
                    A=A+mul(sh(U[n],m),inv(mul(U[n],sh(U[m],n)))) + bk(mul(inv(mul(U[m],sh(U[n],m))),U[n]),n)
                k=np.linalg.norm(A,axis=-1); al=b*k; M=par==p; a0=np.zeros(D); todo=M.copy()
                while todo.any():
                    z=1-rng.random((4,int(todo.sum()))); x=(-np.log(z[0])-np.log(z[1])*np.cos(2*np.pi*z[2])**2)/al[todo]; acc=z[3]**2<=1-x/2
                    v=a0[todo]; v[acc]=1-x[acc]; a0[todo]=v; w=np.zeros(D,bool); w[todo]=~acc; todo=w
                n3=unit(rng.normal(size=D+(3,))); X=np.concatenate([a0[...,None],np.sqrt(np.clip(1-a0**2,0,None))[...,None]*n3],-1)
                U[m]=np.where(M[...,None],mul(X,inv(A/k[...,None])),U[m])
        U=unit(U)
    return U
