# Theorem C: T' = e^{-V/2}T_G e^{-V/2}, Hess V >= -delta  =>  prod_{j<=k} x'_j <= prod x_j(D-delta), t'(n) <= t_{D-delta}(n)
import numpy as np
rng=np.random.default_rng(5)
def run(N,case,fac=1.0,kmax=6):
    M=420 if N==1 else 44
    D=np.array([[rng.uniform(.3,3)]]) if N==1 else (lambda m,g:np.array([[m+g,-g],[-g,m+g]]))(rng.uniform(.3,2),rng.uniform(0,2))
    lo=np.linalg.eigvalsh(D)[0]
    X=8.5 if N==1 else 6.2
    g=np.linspace(-X,X,M); h=g[1]-g[0]
    pts=g[:,None] if N==1 else np.stack(np.meshgrid(g,g,indexing='ij'),-1).reshape(-1,2)
    J=rng.integers(1,4); V=0; H=np.zeros((len(pts),N,N))
    target=rng.uniform(.2,.85)*lo
    for _ in range(J):
        q=rng.normal(size=N)*(rng.uniform(.05,.3) if case=='flat' else rng.uniform(.5,2.0)); a=rng.uniform(.3,1); al=0 if case=='flat' else rng.uniform(0,6.28)
        u=pts@q+al; V=V+a*np.cos(u); H=H-a*np.cos(u)[:,None,None]*np.outer(q,q)
    if case=='conv': V=V+0.05*(pts**4).sum(1); H=H+0.6*np.einsum('ij,jk->ijk',pts**2,np.eye(N))
    d=-np.linalg.eigvalsh(H)[:,0].min()
    if d<=0: return None
    s=target/d; V=V*s; d=d*s
    A=np.exp(-((pts[:,None,:]-pts[None,:,:])**2).sum(-1)/2)*(h/np.sqrt(2*np.pi))**N
    ex=np.einsum("ij,jk,ik->i",pts,D,pts)/4+V/2; q=np.exp(ex.min()-ex)
    x=np.linalg.eigvalsh(q[:,None]*A*q[None,:])[::-1]; x=x/x[0]; x=np.clip(x[1:],0,None)
    om=2*np.arcsinh(np.sqrt(np.linalg.eigvalsh(D-fac*d*np.eye(N)))/2)
    n=np.arange(400); E=np.sort((n[:,None]*om[0]+n[None,:]*(om[1] if N==2 else 1e9)).ravel())[1:200] if N==2 else np.arange(1,200)*om[0]
    K=8
    r=np.max(np.cumsum(np.log(x[:K]))+np.cumsum(E[:K]))
    lt=max(np.log((x**n).sum()/ (np.exp(-n*E).sum())) for n in (2,3,5,9))
    # against the reference itself with the exponent sqrt(1-delta/w0^2) in place of the exact Gaussian
    return r,lt
for N,case,num in ((1,'any',300),(1,'conv',150),(1,'flat',150),(2,'any',40),(2,'flat',20)):
    R=[z for z in (run(N,case) for _ in range(num)) if z]
    print(N,case,len(R),"max log(prod x'/prod x) %.2e"%max(z[0] for z in R),"max log(t'/t) %.2e"%max(z[1] for z in R),"median %.3f"%np.median([z[1] for z in R]))
R=[z for z in (run(1,'flat',0.9) for _ in range(150)) if z]
print("PLANTED delta*0.9:",len(R),"violations",sum(z[1]>1e-6 for z in R),"max %.3f"%max(z[1] for z in R))
