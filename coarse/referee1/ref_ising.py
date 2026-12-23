# referee1: exact Ising rings, full kernels (no truncation of levels). Own code.
import numpy as np, time, sys
def states(N):
    return 1-2*((np.arange(2**N)[:,None]>>np.arange(N))&1)
def perm(x,f):                       # index of the image configuration
    return ((1-f(x))//2)@(1<<np.arange(x.shape[1]))
def kauf(N,K,m):                     # log Z of an N x m torus (Kaufman)
    g=lambda l:np.arccosh(np.cosh(2*K)/np.tanh(2*K)-np.cos(np.pi*l/N)); o=np.array([g(2*r+1) for r in range(N)]); e=np.array([g(2*r) if r else 2*K+np.log(np.tanh(K)) for r in range(N)])
    lc=lambda v:np.log(2*np.cosh(m*v/2)).sum(); a=[lc(o),np.log(2*np.sinh(m*o/2)).sum(),lc(e)]; s=np.sign(e[0]); b=np.log(np.abs(2*np.sinh(m*e/2))).sum() if abs(e[0])>1e-12 else -np.inf
    t=max(a); return N*m/2*np.log(2*np.sinh(2*K))-np.log(2)+t+np.log(sum(np.exp(np.array(a)-t))+s*np.exp(b-t))
def run(N,K,Ks,l,L,chunk=256):
    x=states(N).astype(np.int64); h=N//2; W1=np.array([[np.exp(K),np.exp(-K)],[np.exp(-K),np.exp(K)]]); W=np.ones((1,1))
    for _ in range(h): W=np.kron(W1,W)
    W=W.astype(np.float32); sc=1/(2*np.cosh(K))**N; V=np.exp(.5*Ks*(x*np.roll(x,1,1)).sum(1)-.5*abs(K)*N).astype(np.float32)[:,None]
    z=np.zeros(2**N,int)
    for b in range(N//l): z=z*(l+1)+(x[:,b*l:(b+1)*l].sum(1)+l)//2
    ims=[]
    for sh in range(0,N,l):
        for fl in (1,-1):
            for rf in (0,1): ims.append(perm(x,lambda y:fl*np.roll(y[:,::-1] if rf else y,sh,1)))
    rep=np.min(ims,0); reps=np.unique(rep); c=np.zeros(2**N); tot=np.zeros(2**N); lg=0
    for i in range(0,len(reps),chunk):
        y=reps[i:i+chunk]; v=np.zeros((2**N,len(y)),np.float32); v[y,np.arange(len(y))]=1
        for _ in range(L):
            v*=V; v=np.einsum('ab,bcd->acd',W,v.reshape(2**h,2**h,-1),optimize=True); v=np.matmul(W,v).reshape(2**N,-1); v*=V*np.float32(4*sc)
        v=v.astype(np.float64)**2; tot[y]=v.sum(0); c[y]=(v*(z[:,None]==z[y][None,:])).sum(0); c[y]+=0
        d=np.sqrt(v[y,np.arange(len(y))]); diag[y]=d
    return np.bincount(z,weights=c[rep]),tot[rep].sum(),diag[rep].sum()
def report(N,K,Ks,l,L,tag):
    global diag; diag=np.zeros(2**N); t=time.time(); n2,hs,tr=run(N,K,Ks,l,L); P=2*np.log(tr)-np.log(hs); D=2*np.log(np.sqrt(n2).sum()/np.sqrt(hs))
    q="" if Ks<0 else f" [Kaufman P={2*kauf(N,K,L)-kauf(N,K,2*L):.5f}]"
    print(f"{tag} N={N} K={K:.4f} l={l} L={L} (l/L={l/L:.2f}): P={P:.5f} Dc={D:.5f} fine={P-D:.5f}{q} {time.time()-t:.0f}s",flush=True)
Kc=np.log(1+2**.5)/2
if sys.argv[1]=='a':
    report(8,Kc,Kc,4,4,'critical'); report(8,Kc,Kc,2,4,'critical'); report(12,Kc,Kc,6,6,'critical'); report(12,Kc,Kc,3,6,'critical')
    report(12,Kc,-Kc,2,6,'ANTIFERRO'); report(12,.8,-.8,2,6,'ANTIFERRO'); report(12,.55,.55,6,6,'ordered'); report(16,Kc,Kc,2,8,'critical'); report(16,Kc,Kc,4,8,'critical')
else: report(16,Kc,Kc,8,8,'critical')
