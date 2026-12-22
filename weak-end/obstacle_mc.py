"""Floating-point test (MODEL) of the the working log obstacle: weight exp(kappa sum Re tr(h_x U h_y^-1 U^-1)+ b sum Re tr U_p),
h_x Haar. Is |tr h|/2 generic (Haar mean 4/(3pi)=.424, start 0) or pushed to 1?"""
import numpy as np,sys
rng=np.random.default_rng(7)
def mul(a,b):
    return np.stack([a[...,0]*b[...,0]-a[...,1]*b[...,1]-a[...,2]*b[...,2]-a[...,3]*b[...,3],
     a[...,0]*b[...,1]+a[...,1]*b[...,0]+a[...,2]*b[...,3]-a[...,3]*b[...,2],
     a[...,0]*b[...,2]-a[...,1]*b[...,3]+a[...,2]*b[...,0]+a[...,3]*b[...,1],
     a[...,0]*b[...,3]+a[...,1]*b[...,2]-a[...,2]*b[...,1]+a[...,3]*b[...,0]],-1)
def inv(a): return a*np.array([1,-1,-1,-1.])
def near1(sh,s):
    v=rng.normal(size=sh+(4,))*s; v[...,0]=1; return v/np.linalg.norm(v,axis=-1,keepdims=True)
def run(N,kap,b,sweeps,start):
    S=(N,)*4; U=np.zeros((4,)+S+(4,)); U[...,0]=1; h=np.zeros(S+(4,))
    if start=='generic': h[...,3]=1
    else: h[...,0]=1
    par=np.indices(S).sum(0)%2
    f=lambda a,m:np.roll(a,-1,m); g=lambda a,m:np.roll(a,1,m)
    su=.6/np.sqrt(kap/4+b); sh=.6/np.sqrt(kap); rec=[]
    for sw in range(sweeps):
        A=0
        for m in range(4):
            A=A+mul(mul(U[m],f(h,m)),inv(U[m]))+g(mul(mul(inv(U[m]),h),U[m]),m)
        for p in (0,1):
            A=0
            for m in range(4): A=A+mul(mul(U[m],f(h,m)),inv(U[m]))+g(mul(mul(inv(U[m]),h),U[m]),m)
            for _ in range(3):
                n=mul(near1(S,sh),h); d=2*kap*((n-h)*A).sum(-1)
                ok=(par==p)&(np.log(rng.random(S))<d); h[ok]=n[ok]
        for m in range(4):
            for p in (0,1):
                st=0
                for v in range(4):
                    if v==m: continue
                    st=st+mul(mul(f(U[v],m),inv(f(U[m],v))),inv(U[v]))
                    w=g(U[v],v); st=st+mul(mul(inv(f(w,m)),inv(g(U[m],v))),w)
                hy=inv(f(h,m))
                for _ in range(3):
                    n=mul(near1(S,su),U[m])
                    E=lambda u:2*b*mul(u,st)[...,0]+2*kap*mul(mul(mul(h,u),hy),inv(u))[...,0]
                    ok=(par==p)&(np.log(rng.random(S))<E(n)-E(U[m])); U[m][ok]=n[ok]
        rec.append(np.abs(h[...,0]).mean())
    rec=np.array(rec); k=len(rec)
    return [round(float(rec[i:i+k//5].mean()),3) for i in range(0,k,k//5)][:5]
for N,kap,b,sw in((3,5,3,600),(3,20,3,900),(3,20,10,900),(3,80,10,900)):
    print(N,'kappa',kap,'b',b,'generic start:',run(N,kap,b,sw,'generic'),' central start:',run(N,kap,b,sw,'one'),flush=True)
