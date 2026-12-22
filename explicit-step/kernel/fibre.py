"""Shared code: midpoint step in direction e, loops written in the letters V (block links) and u (fluctuation), exact Hessian.
Quaternions (w,x,y,z). Block lattice with sides D; Bloch phases allowed in directions of side 1 (used by oneloop.py)."""
import numpy as np
def mul(a,b):
    w=a[...,0]*b[...,0]-(a[...,1:]*b[...,1:]).sum(-1)
    v=a[...,0,None]*b[...,1:]+b[...,0,None]*a[...,1:]+np.cross(a[...,1:],b[...,1:]); return np.concatenate([w[...,None],v],-1)
def inv(a): return a*np.array([1.,-1,-1,-1])
def exp(X):
    t=np.sqrt((X**2).sum(-1,keepdims=True)); return np.concatenate([np.cos(t),np.sinc(t/np.pi)*X],-1)
def rot(q):                     # matrix of X -> q X q^-1
    w,x,y,z=np.moveaxis(q,-1,0)
    return np.stack([np.stack([1-2*(y*y+z*z),2*(x*y-w*z),2*(x*z+w*y)],-1),np.stack([2*(x*y+w*z),1-2*(x*x+z*z),2*(y*z-w*x)],-1),np.stack([2*(x*z-w*y),2*(y*z+w*x),1-2*(x*x+y*y)],-1)],-2)
def crossm(v): 
    o=np.zeros(v.shape[:-1]); a,b,c=np.moveaxis(v,-1,0)
    return np.stack([np.stack([o,-c,b],-1),np.stack([c,o,-a],-1),np.stack([-b,a,o],-1)],-2)
def omega(n,th): 
    th=np.asarray(th,float); x=(np.pi-th)/n; return np.where(x<1e-9,n*1.,np.sin(th)/np.tan(np.where(x<1e-9,1,x)))
class Lat:
    def __init__(s,D): s.D=tuple(D); s.N=int(np.prod(D)); s.co=np.stack(np.unravel_index(np.arange(s.N),s.D),-1)
    def hop(s,n):               # index of y+n and number of windings
        c=s.co+np.asarray(n); w=np.floor_divide(c,np.array(s.D)); return np.ravel_multi_index(tuple((c-w*np.array(s.D)).T),s.D),w
def weights(a): 
    pa=np.prod([float(x) for x in a]); return lambda m,n: pa/(a[m]*a[n])**2
def loops(e):                   # (kind, plane, list of letters (field, direction, offset, power))
    un=np.eye(4,dtype=int); z=np.zeros(4,int); P=[m for m in range(4) if m!=e]; out=[]
    for m in P:
        out.append(('pin',(e,m),[('u',m,z,1),('u',m,z,1)]))
        out.append(('odd',(e,m),[('V',e,z,1),('V',m,un[e],1),('u',m,un[e],1),('V',e,un[m],-1),('u',m,z,1),('V',m,z,-1)]))
    for i,m in enumerate(P):
        for n in P[i+1:]:
            for s in (1,-1): out.append(('pm',(m,n),[('V',m,z,1),('u',m,z,s),('V',n,un[m],1),('u',n,un[m],s),('u',m,un[n],-s),('V',m,un[n],-1),('u',n,z,-s),('V',n,z,-1)]))
    return out
def evaluate(lat,e,V,u,a=(1,1,1,1),k=None,hess=True):
    """V,u: arrays (4,N,4) (u[e] unused). Returns action, list of (kind,plane,theta,link ids), Hessian (dim 9N) or Bloch Hessians."""
    P=[m for m in range(4) if m!=e]; pos={m:i for i,m in enumerate(P)}; w=weights(a); S=0; rec=[]; n9=9*lat.N
    if hess: H=np.zeros(((len(k),) if k is not None else ())+(n9,n9),complex if k is not None else float)
    for kind,pl,let in loops(e):
        pre=np.tile(np.array([1.,0,0,0]),(lat.N,1)); ins=[]
        for f,m,off,pw in let:
            j,wd=lat.hop(off); g=(V if f=='V' else u)[m][j]; g=g if pw==1 else inv(g)
            if f=='u' and pw==1: ins.append((j,wd,m,1.,rot(pre)))
            pre=mul(pre,g)
            if f=='u' and pw==-1: ins.append((j,wd,m,-1.,rot(pre)))
        c=pre[:,0]; v=pre[:,1:]; W=w(*pl); S+=W*(1-c).sum(); th=np.arccos(np.clip(c,-1,1)); rec.append((kind,pl,th,[(pos[x[2]]*lat.N+x[0]) for x in ins]))
        if not hess: continue
        cI=c[:,None,None]*np.eye(3); up=cI-crossm(v); lo=cI+crossm(v)
        for x,(ja,wa,ma,sa,Ra) in enumerate(ins):
            for y,(jb,wb,mb,sb,Rb) in enumerate(ins):
                B=W*sa*sb*np.einsum('nji,njk,nkl->nil',Ra,cI if x==y else (up if x<y else lo),Rb)
                ia=3*(pos[ma]*lat.N+ja); ib=3*(pos[mb]*lat.N+jb)
                I=(ia[:,None,None]+np.arange(3)[None,:,None]); J=(ib[:,None,None]+np.arange(3)[None,None,:]); I,J=np.broadcast_arrays(I,J)
                if k is None: np.add.at(H,(I,J),B)
                else:
                    ph=np.exp(1j*(k@(wb-wa).T))          # (K,N)
                    flat=(I*n9+J).ravel(); val=(ph[:,:,None,None]*B[None]).reshape(len(k),-1)
                    HH=H.reshape(len(k),-1); 
                    for col in range(0,1): np.add.at(HH.T,flat,val.T)
    return S,rec,(H if hess else None)
def diag_bound(lat,rec,e,a=(1,1,1,1),scale4=1.):
    """D_l of Theorem 2"""
    w=weights(a); D=np.zeros(3*lat.N)
    for kind,pl,th,ids in rec:
        W=w(*pl)
        if kind=='pin': D[ids[0]]+=4*W*np.cos(th)
        elif kind=='odd':
            for i in ids: np.add.at(D,i,-W*(1-np.cos(th)))
        else:
            for i in ids: np.add.at(D,i,-W*scale4*omega(4,th))
    return D
