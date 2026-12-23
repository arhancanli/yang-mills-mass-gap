# Referee program for Theorem C. Oscillator basis of the lowered reference, Gauss-Hermite quadrature (author: position grid).
# T' ~ e^{-Hc/2} e^{-U} e^{-Hc/2}, U = V + delta phi D1 phi/2, for GENERAL D1 >= 0 (author tested D1 = 1 only).
import numpy as np, time
rng=np.random.default_rng(11); t0=time.time()
def herm(nq,nb):
    z,w=np.polynomial.hermite.hermgauss(nq)           # weight e^{-z^2}; h_n orthonormal for e^{-z^2}/sqrt(pi)
    h=np.zeros((nb,nq)); h[0]=1
    if nb>1: h[1]=np.sqrt(2)*z
    for n in range(1,nb-1): h[n+1]=np.sqrt(2/(n+1))*z*h[n]-np.sqrt(n/(n+1))*h[n-1]
    d=np.zeros_like(h); d[1:]=np.sqrt(2*np.arange(1,nb))[:,None]*h[:-1]
    return z,w/np.sqrt(np.pi),h,d
def setup(N,nb,nq):
    z,w,h,d=herm(nq,nb)
    if N==1: return z[:,None],w,h,[d],np.arange(nb)[:,None]
    i,j=np.meshgrid(range(nb),range(nb),indexing='ij'); k=(i+j<nb); i,j=i[k],j[k]
    kr=lambda a,b:(a[i][:,:,None]*b[j][:,None,:]).reshape(len(i),-1)
    Z=np.stack(np.meshgrid(z,z,indexing='ij'),-1).reshape(-1,2)
    return Z,np.outer(w,w).ravel(),kr(h,h),[kr(d,h),kr(h,d)],np.stack([i,j],1)
def model(N,kind):
    B=rng.normal(size=(N,N)); D=B@B.T+rng.uniform(.2,1.5)*np.eye(N)
    if N==1: D=np.array([[rng.uniform(.3,3)]])
    C=rng.normal(size=(N,N)); D1={'one':np.eye(N),'D':D,'psd':C@C.T}[kind]
    # largest delta with D - delta D1 > 0
    L=np.linalg.cholesky(D); Li=np.linalg.inv(L); top=np.linalg.eigvalsh(Li@D1@Li.T).max()
    return D,D1,rng.uniform(.2,.85)/top
def pot(N,D1,delta,flat):
    # V with Hess V >= -delta D1: cosines in directions q with sum a qq^T <= D1 delta, plus a convex part
    ev,Q=np.linalg.eigh(D1); R=Q*np.sqrt(np.clip(ev,0,None))      # D1 = R R^T
    J=rng.integers(1,4); p=rng.dirichlet(np.ones(J+1))[:J] if J>1 else np.array([1.]); 
    if J>1: p=p/p.sum()
    terms=[]
    for a in p:
        u=rng.normal(size=N); u/=np.linalg.norm(u); s=rng.uniform(.03,.15) if flat else rng.uniform(.4,3)
        terms.append((a*delta/s**2, s*(R@u), 0. if flat else rng.uniform(0,6.28)))
    q=0 if flat else rng.uniform(0,.1)
    # a cos(k.x+al): Hess = -a kk^T cos >= -a kk^T = -(p delta) (Ru)(Ru)^T >= -p delta D1
    return lambda x: sum(a*np.cos(x@k+al) for a,k,al in terms)+q*(x**4).sum(1)
def case(N,nb,nq,kind,flat,S,plant=1.0):
    Z,w,H,dH,idx=S; D,D1,de=model(N,kind); V=pot(N,D1,de,flat)
    G=D-plant*de*D1; lam,O=np.linalg.eigh(G); om=2*np.arcsinh(np.sqrt(lam)/2); c=np.sinh(om)      # vacuum of T_G: exp(-c xi^2/2), xi=O^T phi
    phi=(Z/np.sqrt(c))@O.T; U=V(phi)+plant*de*np.einsum('ij,jk,ik->i',phi,D1,phi)/2; U-=U.min()
    E=(idx*om).sum(1); W=(H*(w*np.exp(-U)))@H.T; M=np.exp(-E/2)[:,None]*W*np.exp(-E/2)[None,:]
    x=np.clip(np.linalg.eigvalsh(M)[::-1],1e-300,None); Ep=-np.log(x[1:]/x[0]); Eg=np.sort(E)[1:]
    return D,om,U,Ep,Eg,E,W,M
tot=0
def summary(N,nb,nq,kind,flat,num,plant=1.0,K=8):
    S=setup(N,nb,nq); a=[];b=[];c=[];m=[]
    for _ in range(num):
        _,om,U,Ep,Eg,E,W,M=case(N,nb,nq,kind,flat,S,plant); 
        a.append(np.min(np.cumsum(Ep[:K])-np.cumsum(Eg[:K]))); m.append(np.min(Ep[:K]-Eg[:K]))
        b.append(max(np.log(np.exp(-n*Ep).sum()/np.exp(-n*Eg).sum()) for n in (1,2,3,5,9)))
    print(f"N={N} D1={kind:3s} flat={int(flat)} plant={plant}: {num} cases, min over k of partial-sum excess {min(a):+.2e}, of single k {min(m):+.2e}, max log t'/t {max(b):+.2e}, violations of t'<=t: {sum(z>1e-7 for z in b)}")
for kind in ('one',): summary(1,60,140,kind,False,150); summary(1,60,140,kind,True,60); summary(1,60,140,kind,True,60,.9)
for kind in ('one','D','psd'): summary(2,22,44,kind,False,60)
for kind in ('D','psd'): summary(2,22,44,kind,True,20); summary(2,22,44,kind,True,20,.9)
print("time %.0f s"%(time.time()-t0))
# --- step (4) directly: Gram determinant for k+1 functions (step (3) itself: ref_C3.py)
S=setup(2,22,44); gram=[]
for it in range(12):
    D,om,U,Ep,Eg,E,W,M=case(2,22,44,('one','D','psd')[it%3],False,S); gram.append(max(-2*np.cumsum(Ep[:6])+2*np.cumsum(Eg[:6])))
print("step (4): max over 12 models, k<=6 of log det G_1 + 2 sum_{j<=k} E_j^G = %.2e (must be <= 0)"%max(gram))
# --- is the restriction to partial sums needed in discrete time?  search for E_k' < E_k^G at a single k (strongly convex-shaped U, large U)
S=setup(2,26,60); Z,w,H,dH,idx=S; best=(9,)
for it in range(400):
    om=np.array([rng.uniform(.05,.6),rng.uniform(.3,2.5)]); s=rng.uniform(.3,30); q=rng.normal(size=2); q/=np.linalg.norm(q); q2=rng.normal(size=2); q2/=np.linalg.norm(q2)
    y=Z/np.sqrt(om); U=s*np.logaddexp(0,rng.uniform(1,6)*(y@q-rng.normal()))+ (rng.random()<.5)*rng.uniform(0,10)*np.logaddexp(0,3*(y@q2-rng.normal())); U-=U.min()
    E=(idx*om).sum(1); M=np.exp(-E/2)[:,None]*((H*(w*np.exp(-U)))@H.T)*np.exp(-E/2)[None,:]
    x=np.clip(np.linalg.eigvalsh(M)[::-1],1e-300,None); Ep=-np.log(x[1:]/x[0]); Eg=np.sort(E)[1:]; d=(Ep-Eg)[:5]; pr=np.min(np.cumsum(Ep[:5])-np.cumsum(Eg[:5]))
    if d.min()<best[0]: best=(d.min(),int(np.argmin(d))+1,om.round(3),pr)
print("single k, 400 convex U: smallest E_k'-E_k^G = %.4f at k=%d, om=%s (smallest partial-sum excess there %.4f)"%best)
print("time %.0f s"%(time.time()-t0))
