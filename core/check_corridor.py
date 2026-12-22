# Checks for CORE.md section 5: Gaussian limit Gamma(l,L) of the sector-resolved test on a twisted thin torus,
# and the spin analogue (twisted circle) for O(2), O(4). Floating point; not proofs.
import numpy as np
def Gam(l,L,shifts):
    # minus sum over colours of 4 logdet(L)-logdet(2L); 2D boxes L x L over the l x l torus, closed form in direction 2
    tot=0.
    for (s0,s1) in shifts:
        k0=2*np.pi*(np.arange(l)+s0)/l; k1=2*np.pi*(np.arange(l)+s1)/l
        M2=(4*np.sin(k0/2)**2)[:,None]+(4*np.sin(k1/2)**2)[None,:]
        def ld(n):
            k3=2*np.pi*np.arange(n)/n; w=M2[...,None]+4*np.sin(k3/2)**2; e=2*np.arcsinh(np.sqrt(w)/2)
            return np.sum(n*e+2*np.log1p(-np.exp(-n*e)))
        tot+=4*ld(L)-ld(2*L)
    return -tot
tw=[(.5,0),(.5,.5),(0,.5)]
print("A. SU(2), twist in the l x l torus: Gamma(l,L) (two polarisations, three colours); target 1/88 =",1/88)
for l in (1,2,4,8,16):
    row=[]
    for K in (1,2,3,4,5):
        row.append(f"K={K}: {Gam(l,K*l,tw):.3e}")
    print(f"  l={l:2d} "+"  ".join(row))
print("   untwisted colour (0,0) has a zero mode: smallest eigenvalue 0, Gamma = +infinity, the test must fail (also U(1)).")
# spin analogue: circle of l sites, s(x+l)=R s(x)
from scipy.sparse.linalg import LinearOperator,eigsh
def spin(nc,l,beta):
    if nc==2:
        q=24; a=2*np.pi*(np.arange(q)+.5)/q; S=np.stack([np.cos(a),np.sin(a)],1); w=np.ones(q)/q; R=np.diag([1.,-1.])
    else:
        # S^3: s=(c, sqrt(1-c^2) n): Gauss-Chebyshev II in c, Gauss-Legendre x uniform on S^2
        n1=8; k=np.arange(1,n1+1); c=np.cos(k*np.pi/(n1+1)); wc=2/(n1+1)*np.sin(k*np.pi/(n1+1))**2
        z,wz=np.polynomial.legendre.leggauss(6); f=2*np.pi*(np.arange(10)+.5)/10
        S=[];w=[]
        for ci,wi in zip(c,wc):
            for zi,wj in zip(z,wz):
                for fi in f:
                    r=np.sqrt(1-ci*ci); rr=np.sqrt(1-zi*zi); S.append([ci,r*rr*np.cos(fi),r*rr*np.sin(fi),r*zi]); w.append(wi*wj/2/10)
        S=np.array(S); w=np.array(w); R=np.diag([1.,-1.,-1.,-1.])
    q=len(w); K=np.sqrt(w)[:,None]*np.exp(beta*(S@S.T-1))*np.sqrt(w)[None,:]
    neg=np.array([np.argmin(np.sum((S+s)**2,1)) for s in S])          # grid is symmetric under s -> -s
    assert np.allclose(S[neg],-S)
    V=1.
    for x in range(l):
        y=(x+1)%l; M=S@(R if y==0 else np.eye(nc))@S.T
        if l==1: V=np.exp(beta/2*np.diag(S@R@S.T)); break
        sh=[1]*l; B=np.exp(beta/2*M)
        if x<y: sh[x]=q; sh[y]=q; V=V*B.reshape(sh)
        else: sh[y]=q; sh[x]=q; V=V*B.T.reshape(sh)
    V=np.asarray(V); V=V/V.max(); N=q**l
    def mv(v,sg):
        v=v.reshape([q]*l)
        def flip(z):
            for ax in range(l): z=np.take(z,neg,axis=ax)
            return z
        v=(v+sg*flip(v))/2; v=v*V
        for ax in range(l): v=np.moveaxis(np.tensordot(K,v,axes=([1],[ax])),0,ax)
        v=v*V; return ((v+sg*flip(v))/2).ravel()
    out=[]
    for sg in (1,-1):
        e=eigsh(LinearOperator((N,N),matvec=lambda v:mv(v,sg),dtype=float),k=3,which='LA',return_eigenvectors=False,tol=1e-9); out.append(np.sort(e)[::-1])
    return out
print("B. spin analogue on a circle of l sites with twist R=diag(1,-1,..): odd/even top ratio <= tanh(beta l); gaps x l")
for nc,ls,bs in ((2,(1,2,3,4),(1.,2.)),(4,(1,2),(1.,2.,3.))):
    for b in bs:
        for l in ls:
            e,o=spin(nc,l,b)
            print(f"  O({nc}) beta={b} l={l}: odd/even={o[0]/e[0]:.6f} <= {np.tanh(b*l):.6f} {o[0]/e[0]<=np.tanh(b*l)}; -log ratio*l={-l*np.log(o[0]/e[0]):.4f}; even-sector gap*l={-l*np.log(e[1]/e[0]):.4f}")
