# step (3) once more, position space, no truncated expansions: nu_t computed with exact Mehler kernels on a grid; form (1/2)E|grad|^2 by polynomials
import numpy as np
rng=np.random.default_rng(4)
def run(it,plant=False,deg=9,M=61):
    B=rng.normal(size=(2,2)); D=B@B.T+rng.uniform(.3,1.5)*np.eye(2); C=rng.normal(size=(2,2)); D1=(np.eye(2),D,C@C.T)[it%3]
    L=np.linalg.inv(np.linalg.cholesky(D)); de=rng.uniform(.2,.8)/np.linalg.eigvalsh(L@D1@L.T).max()
    lam,O=np.linalg.eigh(D-de*D1); om=2*np.arcsinh(np.sqrt(lam)/2); c=np.sinh(om)
    ev,Q=np.linalg.eigh(D1); R=Q*np.sqrt(np.clip(ev,0,None)); u=rng.normal(size=2); u/=np.linalg.norm(u); s=rng.uniform(.4,3); al=rng.uniform(0,6.28); q=rng.uniform(0,.1)
    # coordinates z = sqrt(c) xi; box |z|<=5.2
    g=np.linspace(-5.2,5.2,M); h=g[1]-g[0]; Z=np.stack(np.meshgrid(g,g,indexing='ij'),-1).reshape(-1,2); phi=(Z/np.sqrt(c))@O.T
    U=de/s**2*np.cos(s*phi@(R@u)+al)+q*(phi**4).sum(1)+de*np.einsum('ij,jk,ik->i',phi,D1,phi)/2
    if plant: U=U-1.6*de*np.einsum('ij,jk,ik->i',phi,D1,phi)/2
    U-=U.min()
    def heat(t,f):                                  # e^{-t Hc} on functions of z (Mehler, per mode); f as M x M
        for i in range(2):
            if t>0:
                a=om[i]*t; K=np.exp(-((g[:,None]**2+g**2)/np.tanh(a)-2*g[:,None]*g/np.sinh(a))/2+a/2)/np.sqrt(2*np.pi*np.sinh(a))*h
                f=np.moveaxis(np.tensordot(K,f,(1,i)),0,i)
        return f
    e=np.exp(-U/2).reshape(M,M); psi=np.exp(-(Z**2).sum(1)/2).reshape(M,M)
    for _ in range(400):
        p=e*heat(1.,e*psi); p/=np.sqrt((p**2).sum()); dd=abs(p-psi).max(); psi=p
        if dd<1e-13: break
    T=np.polynomial.chebyshev.chebvander(g/5.2,deg); dT=np.stack([np.polynomial.chebyshev.chebval(g/5.2,np.polynomial.chebyshev.chebder(np.eye(deg+1)[k]))/5.2 for k in range(deg+1)],1)
    out=[]; E=np.sort((np.arange(12)[:,None]*om[0]+np.arange(12)*om[1]).ravel())[1:7]
    for t in (0.,.25,.5,1.):
        nu=(heat(t,e*psi)*heat(1-t,e*psi)).ravel(); nu/=nu.sum(); sq=np.sqrt(nu)[:,None]
        kr=lambda a,b:np.einsum('ik,jl->ijkl',a,b).reshape(M*M,-1)
        _,sv,Vt=np.linalg.svd(kr(T,T)*sq,full_matrices=False); kp=sv>1e-9*sv[0]; Ri=(Vt[kp].T/sv[kp])
        A=.5*sum(om[i]*(lambda G:G.T@G)((kr(dT,T) if i==0 else kr(T,dT))*sq@Ri) for i in range(2)); lamk=np.linalg.eigvalsh(A)
        out.append((lamk[1:7]-E).min())
    return out
r=np.array([run(i) for i in range(15)]); print(r.min(1).round(4)); print("position space, 15 models (D1 = 1, D, general): min_k lambda_k(nu_t)-E_k^G for t=0,.25,.5,1:",r.min(0).round(5))
r=np.array([run(i,True) for i in range(15)]); print("PLANTED (U not convex): models with a violation %d of 15, min %.3f"%((r.min(1)<-1e-6).sum(),r.min()))
