# Agmon distance phi from the vacuum on SU(2) lattices, d=3, period L: psi_0 ~ exp(-b phi), |grad phi|^2 = V/2, V = sum_p (1 - tr U_p/2),
# phi = min over paths of int sqrt(V/2) |dx|, |dx| = 2 |d alpha| per link (U = exp(i alpha n.sigma)). Path = K steps of unit quaternions, energy form of the length.
import numpy as np, sys
from scipy.optimize import minimize
def qm(a,b):
    a0,a1,a2,a3=np.moveaxis(a,-1,0); b0,b1,b2,b3=np.moveaxis(b,-1,0)
    return np.stack([a0*b0-a1*b1-a2*b2-a3*b3,a0*b1+a1*b0+a2*b3-a3*b2,a0*b2-a1*b3+a2*b0+a3*b1,a0*b3+a1*b2-a2*b1+a3*b0],-1)
cj=lambda a:a*np.array([1,-1,-1,-1.])
def sh(q,mu,s): return np.roll(q,-s,axis=1+mu)   # value at x + s mu ; arrays (K,L,L,L,...)
def action(q):   # q (K,L,L,L,3,4): V per node and dV/dq
    K=q.shape[0]; V=np.zeros(K); g=np.zeros_like(q)
    for m in range(3):
        for n in range(m):
            a,b,c,d=q[...,m,:],sh(q[...,n,:],m,1),sh(q[...,m,:],n,1),q[...,n,:]   # a b c* d*
            ab=qm(a,b); dc=qm(d,c); V+=(1-(ab*dc).sum(-1)).reshape(K,-1).sum(1)
            g[...,m,:]-=qm(dc,cj(b)); g[...,n,:]-=qm(ab,cj(c))
            gb=-qm(cj(a),dc); gc=-qm(cj(d),ab); g[...,n,:]+=np.roll(gb,1,axis=1+m); g[...,m,:]+=np.roll(gc,1,axis=1+n)
    return V,g
def pure(h):  # h (1,L,L,L,4) unit: U_mu(x)=h(x) h(x+mu)^*
    return np.stack([qm(h,cj(sh(h,m,1))) for m in range(3)],-2)
def length(q):
    V,_=action(q); f=np.sqrt(np.maximum(V,0)*2); d=np.sqrt(((q[1:]-q[:-1])**2).sum(axis=(1,2,3,4,5))); s=2*np.arcsin(np.minimum(d/2,1)) if q[0].size==4 else d
    return ((f[1:]+f[:-1])/2*d).sum()
def solve(q0,end,free_end=None,it=400,n0=None):
    # nodes 0..K; node 0 = 1 (gauge of the end is free through a pure-gauge factor: we move the END by a gauge transformation h instead)
    K=q0.shape[0]-1; L=q0.shape[1]; sp=q0.shape[1:]; nint=(K-1)*int(np.prod(sp)); nh=L**3*4
    def unpack(z):
        P=z[:nint].reshape((K-1,)+sp); nP=np.linalg.norm(P,axis=-1,keepdims=True); Q=P/nP
        if free_end is None:
            h=z[nint:].reshape(1,L,L,L,4); nh_=np.linalg.norm(h,axis=-1,keepdims=True); H=h/nh_
            e=np.stack([qm(qm(H,end[...,m,:]),cj(sh(H,m,1))) for m in range(3)],-2); return Q,nP,e,(H,nh_)
        E=z[nint:].reshape((1,)+sp); nE=np.linalg.norm(E,axis=-1,keepdims=True); return Q,nP,E/nE,(None,nE)
    one=np.zeros((1,)+sp); one[...,0]=1
    def fg(z):
        Q,nP,e,(H,nn)=unpack(z); q=np.concatenate([one,Q,e]); V,gV=action(q); w=2*V; D=q[1:]-q[:-1]; d2=(D**2).reshape(K,-1).sum(1); fm=(w[1:]+w[:-1])/2
        J=K*(fm*d2).sum(); G=np.zeros_like(q); c=(2*K*fm).reshape((K,)+(1,)*5)*D; G[1:]+=c; G[:-1]-=c
        dw=np.zeros(K+1); dw[1:]+=K*d2/2; dw[:-1]+=K*d2/2; G+=(2*dw).reshape((K+1,)+(1,)*5)*gV
        if free_end is not None: pj,pg=free_end(q[-1:]); J+=pj; G[-1:]+=pg
        gi=G[1:-1]; gi=(gi-(gi*Q).sum(-1,keepdims=True)*Q)/nP; ge=G[-1:]
        if free_end is None:
            gh=np.zeros_like(H)
            for m in range(3):
                Hm=sh(H,m,1); gm=ge[...,m,:]; em=end[...,m,:]
                gh+=qm(gm,cj(qm(em,cj(Hm)))); t=qm(cj(gm),qm(H,em)); gh+=np.roll(t,1,axis=1+m)
            gh=(gh-(gh*H).sum(-1,keepdims=True)*H)/nn; tail=gh.ravel()
        else: tail=((ge-(ge*e).sum(-1,keepdims=True)*e)/nn).ravel()
        return J,np.concatenate([gi.ravel(),tail])
    if free_end is None: h0=np.zeros((L**3,4)); h0[:,0]=1; z0=np.concatenate([q0[1:-1].ravel(),h0.ravel()])
    else: z0=np.concatenate([q0[1:-1].ravel(),q0[-1].ravel()])
    if n0 is not None: z0=z0+n0*np.random.default_rng(1).normal(size=z0.size)
    if '-check' in sys.argv:
        rg=np.random.default_rng(0); z1=z0+.3*rg.normal(size=z0.size); v=rg.normal(size=z0.size); ep=1e-5; print("gradient check",(fg(z1+ep*v)[0]-fg(z1-ep*v)[0])/(2*ep),fg(z1)[1]@v)
    r=minimize(fg,z0,jac=True,method='L-BFGS-B',options=dict(maxiter=it,maxfun=it*2,maxcor=20)); Q,_,e,_=unpack(r.x); return np.concatenate([one,Q,e]),np.sqrt(r.fun),r.nit
def straight(ang,K):  # ang (L,L,L,3) end angles along su(2) direction 3 ; returns path
    t=np.linspace(0,1,K+1).reshape(-1,1,1,1,1); a=t*ang; q=np.zeros(a.shape+(4,)); q[...,0]=np.cos(a); q[...,3]=np.sin(a); return q
def endof(ang): return straight(ang,1)[1:]
if __name__=='__main__':
    # A*: all plaquettes -1
    for L,K,it in ((2,16,500),(2,32,700),(4,16,250)):
        x=np.indices((L,)*3); a=np.zeros((L,)*3+(3,)); sg=lambda k:np.where(k%2==0,1,-1); a[...,1]=np.pi*(x[0]%2)*sg(x[1]+x[2]); a[...,2]=np.pi*((x[0]+x[1])%2)*sg(x[2])
        q0=straight(a,K); V=action(q0[-1:])[0][0]; q,phi,n=solve(q0,q0[-1:],it=it,n0=0.05)
        print(f"A* L={L} K={K}: V/sites {V/L**3:.3f} straight path {length(q0)/L**3:.3f}, minimised phi/sites {phi/L**3:.3f} (length formula {length(q)/L**3:.3f}, it {n}); 2 phi/N_h = {2*phi/L**3/6:.4f}",flush=True)
