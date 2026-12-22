#!/usr/bin/env python3
"""Floating-point test of Theorem 2 and of the size of the caps on a 4^4 block torus, nonabelian fields: minimiser by Newton, maximum norm of the
inverse Hessian, lower bound Lambda, and the true one-loop second derivatives of Gamma_1 = (1/2) log det H* - 2 sum log cos t* at V = 1."""
import sys,os,time; sys.dont_write_bytecode=True; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np; np.seterr(all="ignore")
from nested import Chain
t0=time.time(); ok=True; C=Chain(4,[0]); side=np.array([4]*4); NB=256; co=np.stack(np.unravel_index(np.arange(NB),side),-1); n=C.n
def mul(a,b): w=a[...,0]*b[...,0]-(a[...,1:]*b[...,1:]).sum(-1); return np.concatenate([w[...,None],a[...,0,None]*b[...,1:]+b[...,0,None]*a[...,1:]+np.cross(a[...,1:],b[...,1:])],-1)
inv=lambda a:a*np.array([1.,-1,-1,-1])
def ex(X): t=np.sqrt((X**2).sum(-1,keepdims=True)); return np.concatenate([np.cos(t),np.sinc(t/np.pi)*X],-1)
def rot(p): 
    e=[np.array([0,1.,0,0]),np.array([0,0,1.,0]),np.array([0,0,0,1.])]; return np.stack([mul(mul(p,np.broadcast_to(x,p.shape)),inv(p))[...,1:] for x in e],-1)
def cr(v): o=0*v[...,0]; a,b,c=np.moveaxis(v,-1,0); return np.stack([np.stack([o,-c,b],-1),np.stack([c,o,-a],-1),np.stack([-b,a,o],-1)],-2)
def ev(W,u):
    N=3*NB*n; H=np.zeros((N,N)); g=np.zeros(N); cV=0; S=0.
    for i in range(C.nl):
        pre=np.tile([1.,0,0,0],(NB,1)); pv=pre.copy(); ins=[]
        for a in range(C.start[i],C.start[i+1] if i+1<C.nl else len(C.lo)):
            j=np.ravel_multi_index(tuple(((co+C.of[a])%side).T),side); l=C.id[a]; q=u[j,l] if l>=0 else W[j,-1-l]; s=C.sg[a]
            if l<0: pv=mul(pv,q if s>0 else inv(q))
            if s<0 and l>=0: ins.append((j*n+l,-1.,rot(pre)))
            pre=mul(pre,q if s>0 else inv(q))
            if s>0 and l>=0: ins.append((j*n+l,1.,rot(pre)))
        c,v=pre[:,0],pre[:,1:]; S+=(1-c).sum(); cV=max(cV,np.sqrt(np.maximum(2-2*pv[:,0],0)).max()); I=c[:,None,None]*np.eye(3); up,lo=I-cr(v),I+cr(v)
        for x,(ia,sa,Ra) in enumerate(ins):
            np.add.at(g,(3*ia[:,None]+np.arange(3)),sa*np.einsum('nji,nj->ni',Ra,v))
            for y,(ib,sb,Rb) in enumerate(ins):
                B=sa*sb*np.einsum('nji,njk,nkl->nil',Ra,I if x==y else (up if x<y else lo),Rb); np.add.at(H,((3*ia[:,None,None]+np.arange(3)[None,:,None]),(3*ib[:,None,None]+np.arange(3)[None,None,:])),B)
    return S,g,H,cV
def mini(W):
    u=np.zeros((NB,n,4)); u[...,0]=1
    for _ in range(12):
        S,g,H,cV=ev(W,u)
        if abs(g).max()<1e-13: break
        u=mul(u,ex(-np.linalg.solve(H,g).reshape(NB,n,3)))
    return u,H,cV,S
def mnorm(A): m=A.shape[0]//3; return np.sqrt((A.reshape(m,3,m,3)**2).sum((1,3))).sum(0).max()     # Frobenius norm of 3x3 blocks, so an upper bound / sqrt3 a lower one
rng=np.random.default_rng(5); lim={'0.005':(1.82,.908),'0.009':(2.94,1.47)}
for d in ('0.005','0.009'):
    for kind in ('random','constant flux'):
        Z=rng.normal(size=(NB,4,3)); Z/=np.sqrt((Z**2).sum(-1,keepdims=True))
        if kind!='random': Z=np.zeros((NB,4,3)); Z[:,1,2]=np.where(co[:,0]<2,co[:,0],4-co[:,0])*2.; Z[:,2,1]=np.where(co[:,3]<2,co[:,3],4-co[:,3])*2.
        W=ex(Z*float(d)/4); cV=ev(W,np.concatenate([np.ones((NB,n,1)),np.zeros((NB,n,3))],-1))[3]; W=ex(Z*float(d)/4*float(d)/cV*.999); u,H,cV,_=mini(W)
        x=np.arccos(np.clip(u[...,0],-1,1)); x=np.sqrt((u[...,1:]**2).sum(-1)).max(); r=mnorm(np.linalg.inv(H))/np.sqrt(3); g=x<=lim[d][0]*float(d) and r<=lim[d][1]; ok&=g
        print('delta %s, %-13s: largest plaquette %.5f, |xi*| = %.3f delta (bound %.2f), |H*^-1| = %.4f (bound %.3f), smallest eigenvalue %.3f'%(d,kind,cV,x/float(d),lim[d][0],r,lim[d][1],np.linalg.eigvalsh(H)[0]),'PASS' if g else 'FAIL')
def G1(W): u,H,_,S=mini(W); return .5*np.linalg.slogdet(H)[1]-2*np.log(u[...,0]).sum(),S
W0=np.zeros((NB,4,4)); W0[...,0]=1; g0,_=G1(W0); h=.02
for nm,m in (('e-link',0),('m-link',1)):
    Z=np.zeros((NB,4,3)); Z[0,m,2]=h; a,Sa=G1(ex(Z)); b,Sb=G1(ex(-Z)); print('V = 1, one %s moved: second derivative of the one-loop term %.3f, of S_cl %.3f'%(nm,(a+b-2*g0)/h**2,(Sa+Sb)/h**2))
print('RESULT','OK' if ok else 'NOT OK','%.0f s'%(time.time()-t0))
