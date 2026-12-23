# 2D O(4) model, weight exp(beta s.s'): block amplitude (tensor) with at most chi states per side; P(T)=2 log Z(T,2T)-log Z(2T,2T), T=2^k.
import os; os.environ['OMP_NUM_THREADS']='3'; os.environ['VECLIB_MAXIMUM_THREADS']='3'
import numpy as np, sys, time, itertools
from scipy.special import ive
def basis(lm,deg):
    n=deg+1; x,w=np.polynomial.legendre.leggauss(deg//2+1); u=(x+1)/2; w=w/2   # u=sin^2 eta uniform on S^3
    a=2*np.pi*np.arange(n)/n; P=[];W=[]
    for ui,wi in zip(u,w):
        for p in a:
            for q in a: P.append((np.sqrt(1-ui)*np.cos(p),np.sqrt(1-ui)*np.sin(p),np.sqrt(ui)*np.cos(q),np.sqrt(ui)*np.sin(q)));W.append(wi/n/n)
    P=np.array(P);W=np.array(W);sw=np.sqrt(W);Q=np.zeros((len(W),0));ls=[]
    for l in range(lm+1):
        mon=[e for e in itertools.product(range(l+1),repeat=4) if sum(e)==l]
        B=np.stack([np.prod(P**np.array(e),axis=1) for e in mon],1)*sw[:,None]
        for _ in range(2): B=B-Q@(Q.T@B)
        U,s,_=np.linalg.svd(B,full_matrices=False); r=(l+1)**2; assert s[r-1]>1e-8 and (len(s)==r or s[r]<1e-10)
        Q=np.concatenate([Q,U[:,:r]],1); ls+= [l]*r
    return Q/sw[:,None],W,np.array(ls)
def init(beta,lm):
    Y,W,ls=basis(lm,4*lm); lam=np.array([2*ive(l+1,beta)/beta for l in range(lm+1)]); lam=lam/lam[0]
    Z=Y*np.sqrt(lam[ls]); chi=len(ls); M=(Z[:,:,None]*Z[:,None,:]).reshape(len(W),-1); T=(M*W[:,None]).T@M
    return T.reshape(chi,chi,chi,chi).astype(np.float32 if chi>40 else float)      # x x' y y'
def cut(ev,chi):
    ev=np.maximum(ev,0)
    if len(ev)<=chi: return len(ev)
    for c in range(chi,0,-1):
        if ev[c-1]-ev[c]>1e-4*ev[c-1]: return c
    return chi
def half(A,chi):    # stack two in y, truncate the doubled x leg
    X,_,Yd,_=A.shape
    a=A.transpose(0,3,1,2).reshape(X*Yd,-1); G=(a@a.T).reshape(X,Yd,X,Yd)       # x1 m ; x3 m'
    h=A.transpose(0,2,1,3).reshape(X*Yd,-1); H=(h@h.T).reshape(X,Yd,X,Yd)       # x2 m ; x4 m'
    R=(G.transpose(0,2,1,3).reshape(X*X,-1)@H.transpose(0,2,1,3).reshape(X*X,-1).T).reshape(X,X,X,X).transpose(0,2,1,3).reshape(X*X,X*X)
    e,U=np.linalg.eigh((R+R.T)/2); e=e[::-1];U=U[:,::-1]; c=cut(e,chi); disc=max(0,1-e[:c].sum()/e.sum()); U=U[:,:c].reshape(X,X,c)
    B=np.zeros((c,c,Yd,Yd)); A2=A.transpose(0,2,1,3).reshape(X*Yd,-1)              # (x2 m),(x2' y')
    for y in range(Yd):
        C=np.tensordot(U,A[:,:,y,:],axes=(0,0))              # x2 x x1' m
        D=(C.transpose(1,2,0,3).reshape(c*X,X*Yd)@A2).reshape(c,X,X,Yd)   # x x1' x2' y'
        B[:,:,y,:]=np.tensordot(D,U,axes=([1,2],[0,1])).transpose(0,2,1)
    return B,disc
def PT(A):
    t=np.einsum('abcc->ab',A); z1=(t*t.T).sum(); X,_,Y,_=A.shape
    a=A.transpose(2,3,0,1).reshape(Y*Y,-1); b=A.transpose(2,3,1,0).reshape(Y*Y,-1); M=(a@b.T).reshape(Y,Y,Y,Y).transpose(0,2,1,3).reshape(Y*Y,Y*Y)
    return 2*np.log(z1)-np.log((M*M.T).sum())
if __name__=='__main__':
    for beta in map(float,sys.argv[2].split(',')):
        for lm,chi in [tuple(map(int,z.split(':'))) for z in sys.argv[1].split(',')]:
            t0=time.time();A=init(beta,lm);out=['T=1 %.6f'%PT(A)]
            for k in range(1,int(sys.argv[3])+1):
                A,d1=half(A,chi);A=A.transpose(2,3,0,1);A,d2=half(A,chi);A=A.transpose(2,3,0,1);A/=np.abs(A).max()
                out.append('T=%d %.6f [%.0e]'%(2**k,PT(A),d1+d2))
            print('beta=%g lmax=%d chi<=%d'%(beta,lm,chi),' '.join(out),'%.0fs'%(time.time()-t0),flush=True)
