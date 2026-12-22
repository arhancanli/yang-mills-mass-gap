# Adversarial searches behind STAGE2.md (floating point, upper bounds on true minima; evidence only).
import numpy as np, sys, time
rng=np.random.default_rng(3)
d=4;n=8
E=[(i,j) for i in range(n) for j in range(i+1,n) if i//2!=j//2]
L=[(i,j) for i in range(n) for j in range(n) if i//2!=j//2];lid={l:k for k,l in enumerate(L)}   # 48 links
F=[(lid[i,j],lid[i,k],i) for i in range(n) for j in range(n) for k in range(j+1,n) if i//2 not in(j//2,k//2) and j//2!=k//2] # 96
nv=3*(n+48)
def cr(v): # matrix M: a.(M b) = v.(a x b)
    return np.array([[0,v[2],-v[1]],[-v[2],0,v[0]],[v[1],-v[0],0]])
Cx=np.zeros((3,3,3))
for t in range(3): Cx[t]=cr(np.eye(3)[t])
def sel(k): 
    P=np.zeros((3,nv));P[:,3*k:3*k+3]=np.eye(3);return P
# each edge of S4: quadratic form c*A + v.B ; precompute sparse blocks: list of tensors T_e[4,nv,nv] restricted -> use low rank evaluation
def ops():
    T4=[];
    for (i,j) in E:
        y,yp,Y,Yp=sel(i),sel(j),sel(8+lid[i,j]),sel(8+lid[j,i]);a=y+Y;ap=yp+Yp
        t=[(a-ap).T@(a-ap)]
        for k in range(3):
            M=2*(y.T@Cx[k]@Y+Yp.T@Cx[k]@yp+a.T@Cx[k]@ap);t.append((M+M.T)/2)
        T4.append(t)
    T3=[]
    for (p,q,i) in F:
        Y,Yp=sel(8+p),sel(8+q);t=[(Y-Yp).T@(Y-Yp)]
        for k in range(3):
            M=2*(Y.T@Cx[k]@Yp);t.append((M+M.T)/2)
        T3.append(t)
    return np.array(T4),np.array(T3)
T4,T3=ops()
# horizontal basis
def hor():
    C=[]
    for t in range(3):
        r=np.zeros(nv);r[[3*i+t for i in range(n)]]=1;C.append(r)
        for i in range(n):
            r=np.zeros(nv);r[[3*(8+lid[i,j])+t for j in range(n) if j//2!=i//2]]=1;C.append(r)
    C=np.array(C);yb=[];Yb=[]
    u,s,vt=np.linalg.svd(C);N=vt[len(C):]
    # separate y and Y
    Cy=C[:, :24];Cy=Cy[np.abs(Cy).sum(1)>0];CY=C[:,24:];CY=CY[np.abs(CY).sum(1)>0]
    By=np.linalg.svd(Cy)[2][len(Cy):];BY=np.linalg.svd(CY)[2][len(CY):]
    return np.hstack([By,np.zeros((len(By),144))]),np.hstack([np.zeros((len(BY),24)),BY])
By,BY=hor();Bas=np.vstack([By,BY]);ny=len(By)
R4=np.einsum('ia,etab,jb->etij',Bas,T4,Bas,optimize=True);R3=np.einsum('ia,etab,jb->etij',Bas,T3,Bas,optimize=True)
def graph(d):
    return [(i,j) for i in range(2*d) for j in range(i+1,2*d) if i//2!=j//2]
def lam_true(d,h,starts=400,it=300,dim=3):
    E=graph(d);I=np.array([e[0] for e in E]);J=np.array([e[1] for e in E]);n=2*d;m=len(E)
    # batch: q_e = (c,v). alternate: Y=min eigvec of form ; q = optimal for Y with sum s = h
    B=starts
    s=rng.dirichlet(np.ones(m)*0.15,size=B)*h
    s=np.minimum(s,2)
    v=rng.normal(size=(B,m,3));v/=np.linalg.norm(v,axis=2,keepdims=True)
    c=1-s; v=v*np.sqrt(np.maximum(0,1-c**2))[...,None]
    P=np.kron(np.eye(n)-np.ones((n,n))/n,np.eye(3))
    w,Q=np.linalg.eigh(P);Q=Q[:,3:]
    best=None
    for t in range(it):
        H=np.zeros((B,n,3,n,3));b=np.arange(B)
        for k in range(m):
            i,j=I[k],J[k];C=c[:,k,None,None]*np.eye(3)
            H[:,i,:,i,:]+=C;H[:,j,:,j,:]+=C
            H[:,i,:,j,:]-=C;H[:,j,:,i,:]-=C
            vv=v[:,k]  # 2 v.(yi x yj) = 2 yi.(yj x v)= 2 yi^T M yj , (yj x v)_a = -eps(v)_ab yj_b
            M=np.zeros((B,3,3));M[:,0,1]=vv[:,2];M[:,0,2]=-vv[:,1];M[:,1,0]=-vv[:,2];M[:,1,2]=vv[:,0];M[:,2,0]=vv[:,1];M[:,2,1]=-vv[:,0]
            H[:,i,:,j,:]+=M;H[:,j,:,i,:]+=M.transpose(0,2,1)
        H=H.reshape(B,3*n,3*n)
        HH=Q.T@H@Q
        ev,ec=np.linalg.eigh(HH)
        Y=(ec[:,:,0]@Q.T).reshape(B,n,3)
        cur=ev[:,0].min()
        yi=Y[:,I];yj=Y[:,J];A=((yi-yj)**2).sum(2);X=np.cross(yi,yj);Bn=2*np.linalg.norm(X,axis=2)+1e-300
        # s(mu): minimise (A-mu)c + ... : c=-(A-mu)/R, sin=B/R
        lo=np.full(B,-50.);hi=np.full(B,1e4)
        for _ in range(80):
            mu=(lo+hi)/2;R=np.sqrt((A-mu[:,None])**2+Bn**2);ss=(1+(A-mu[:,None])/R).sum(1)
            g=ss>h;lo=np.where(g,mu,lo);hi=np.where(g,hi,mu)
        mu=hi;R=np.sqrt((A-mu[:,None])**2+Bn**2);c=-(A-mu[:,None])/R
        v=-X*2/R[...,None]
    k=ev[:,0].argmin()
    return ev[k,0],np.sort(1-c[k])[::-1],Y[k]
Bs=np.concatenate([R4,R3]);wt=np.r_[np.ones(24),np.full(96,.5)];m=120
def solve_w(A,Bn,h):
    lo,hi=-1e3,1e7
    for _ in range(100):
        mu=(lo+hi)/2;R=np.sqrt((A-mu)**2+Bn**2)+1e-300;g=(wt*(1+(A-mu)/R)).sum()
        if g>h:lo=mu
        else:hi=mu
        if hi-lo<1e-12*(1+abs(hi)):break
    R=np.sqrt((A-hi)**2+Bn**2)+1e-300;return 1+(A-hi)/R
def run2(h,starts=8,it=120):
    best=9e9
    for r in range(starts):
        al=rng.choice([.02,.1,.5]);t=rng.dirichlet(np.ones(m)*al)*h;s=np.minimum(t/wt,2);v=rng.normal(size=(m,3));v/=np.linalg.norm(v,axis=1)[:,None]
        q=np.hstack([(1-s)[:,None],v*np.sqrt(np.maximum(0,s*(2-s)))[:,None]]);old=9
        for t in range(it):
            M=np.tensordot(q*wt[:,None],Bs,axes=([0,1],[0,1]));X=np.linalg.solve(M[:ny,:ny],M[:ny,ny:]);S=M[ny:,ny:]-M[ny:,:ny]@X
            ev,ec=np.linalg.eigh((S+S.T)/2);Y=ec[:,0];z=np.concatenate([-X@Y,Y])
            f=np.einsum('etij,j->eti',Bs,z,optimize=True)@z;A=f[:,0];Bn=np.linalg.norm(f[:,1:],axis=1)+1e-300
            s=solve_w(A,Bn,h);q=np.hstack([(1-s)[:,None],-f[:,1:]/Bn[:,None]*np.sqrt(np.maximum(0,s*(2-s)))[:,None]])
            if abs(ev[0]-old)<1e-6:break
            old=ev[0]
        if ev[0]<best:best=ev[0];info=(s[:24].max().round(3),s[24:].max().round(3),(wt*s)[:24].sum().round(3))
    return 2*best,info
def mulq(a,b):
    return np.stack([a[...,0]*b[...,0]-(a[...,1:]*b[...,1:]).sum(-1),*(np.moveaxis(a[...,:1]*b[...,1:]+b[...,:1]*a[...,1:]+np.cross(a[...,1:],b[...,1:]),-1,0))],-1)
cj=lambda a:a*np.array([1,-1,-1,-1.])
Ia=np.array([e[0] for e in E]);Ja=np.array([e[1] for e in E])
T4y=T4[:,:,:24,:24]
def expq(y):
    t=np.linalg.norm(y,axis=-1,keepdims=True)+1e-300;return np.concatenate([np.cos(t),np.sin(t)/t*y],-1)
def relax(q):
    q=q.copy()
    for sw in range(60):
        g=np.zeros((8,3))      # S = sum 1-Re(e^{y_i} q e^{-y_j}) ; dS/dy_i = v_ij, dS/dy_j = -v_ij
        np.add.at(g,Ia,q[:,1:]);np.add.at(g,Ja,-q[:,1:]);nr=np.linalg.norm(g)
        if nr<1e-11:break
        H_=np.tensordot(q,T4y,axes=([0,1],[0,1]));w,V=np.linalg.eigh((H_+H_.T)/2);w=np.where(np.abs(w)<1e-6,np.inf,np.maximum(np.abs(w),.5))
        d=-(V@((V.T@g.ravel())/w)).reshape(8,3);d*=min(1,.5/np.abs(d).max());u=expq(d);q=mulq(mulq(u[Ia],q),cj(u[Ja]))
    return q
def spec(q):
    M=np.tensordot(q,R4,axes=([0,1],[0,1]));X=np.linalg.solve(M[:ny,:ny],M[:ny,ny:]);S=M[ny:,ny:]-M[ny:,:ny]@X
    ev,ec=np.linalg.eigh((S+S.T)/2);Y=ec[:,0];z=np.concatenate([-X@Y,Y]);return ev[0],z
def scale(q,h):            # push the angles until m = h
    lo,hi=0.,1.;th=np.arccos(np.clip(q[:,0],-1,1));nv_=q[:,1:]/(np.linalg.norm(q[:,1:],axis=1)[:,None]+1e-300)
    f=lambda t:relax(np.hstack([np.cos(t*th)[:,None],np.sin(t*th)[:,None]*nv_]))
    while (1-f(hi)[:,0]).sum()<h and hi<50:hi*=1.5
    for _ in range(22):
        t=(lo+hi)/2
        if (1-f(t)[:,0]).sum()<h:lo=t
        else:hi=t
    return f(lo)

t0=time.time();lab=lambda s:print(s,flush=True)
lab('A. smallest horizontal eigenvalue of S found at S = h (Theorem A gives lower bounds)')
for d_,hs in ((4,(.5,1,2,3,4)),(3,(.5,1,2)),(2,(.25,.5,.75))):
    lab('   d=%d '%d_+'  '.join('h=%g: %.4f'%(h,lam_true(d_,h,40,60)[0]) for h in hs))
lab('B1. joint form: smallest stage-2 constant over all values of the plaquettes with G_c = h (Bianchi identities ignored)')
for h in (.1,.25,.5,.8,1.):
    e,i=run2(h,3,60);lab('   G_c <= %.2f: %.4f   (largest s in S4, in S3; share of S4: %s %s %s)'%((h,e)+i))
lab('B2. coupling lemma as proposed in STEP.md, at b = infinity: walls with m(W) = h, 2 x smallest eigenvalue of Hess m(W)')
for h in (.05,.2,.25,.5,1.):
    best=9
    for r in range(3):
        q=rng.normal(size=(24,4))*rng.choice([.1,1,3],size=(24,1),p=[.6,.3,.1]);q[:,0]=3;q/=np.linalg.norm(q,axis=1)[:,None];q=scale(relax(q),h);cur,z=spec(q);st=.3
        for it in range(60):
            g=np.einsum('etij,i,j->et',R4,z,z,optimize=True);g-= (g*q).sum(1)[:,None]*q
            p=q-st*g/np.abs(g).max();p/=np.linalg.norm(p,axis=1)[:,None];p=scale(relax(p),h) if abs((1-relax(p)[:,0]).sum()-h)>1e-9 else relax(p)
            c,zz=spec(p)
            if c<cur-1e-7:q,cur,z=p,c,zz;st*=1.3
            else:
                st*=.5
                if st<1e-3:break
        best=min(best,cur)
    print('   m(W)=%.2f : 2 min eig Hess m <= %.4f'%(h,2*best),'%.0fs'%(time.time()-t0),flush=True)
