"""Evaluates the tail bound (Lemma 1 of ROUTES2.md) with Monte Carlo input tail.log, and counts gauge-invariant states. Evidence only.
eps(R) = min over b' of (u(b)/u(b'))^(R0) * [Z(bt=b',bs=b)/Z(b,b)]^(1/n), normalised weights, R0 = first label sum above the cut R;
log of the bracket / n = 3 w^3 * int_b^b' ( <s_time>(bt) - u(bt) ) dbt ,  u = I_2/I_1."""
import numpy as np, sys
from scipy.special import iv
from scipy.integrate import quad
u=lambda b: iv(2,b)/iv(1,b); c0=lambda b: 2*iv(1,b)/b
rng=np.random.default_rng(5)
# number of spin networks with label sum E on the w^3 torus: N(z) = int prod dg_x prod_links h_z, h_z = sum_n z^n chi_n(g)chi_n(g')
def count(w,zs,chains=1500,sweeps=160):
    V=w**3; idx=np.arange(V).reshape(w,w,w); nb=[[] for _ in range(V)]
    for d in range(3):
        f=np.roll(idx,-1,axis=d)
        for a,b in zip(idx.ravel(),f.ravel()): nb[a].append(b); nb[b].append(a)
    P=lambda z,c:(1-z*z)/(1-2*z*c+z*z)   # sum over n in Z of z^|n| cos(n x)
    def h(z,a,b): return 0.25*(P(z,np.cos(a-b))-P(z,np.cos(a+b)))/(z*np.sin(a)*np.sin(b))
    def dl(z,a,b,e=1e-4): return (np.log(h(z*(1+e),a,b))-np.log(h(z*(1-e),a,b)))/(2*e)
    th=np.arccos(rng.uniform(-1,1,(V,chains))); E=[];Var=[]
    for z in zs:
        acc=[];
        for t in range(sweeps):
            for x in range(V):
                new=np.abs((th[x]+rng.normal(size=chains)*0.9)); new=np.where(new>np.pi,2*np.pi-new,new); new=np.clip(new,1e-6,np.pi-1e-6)
                r=2*np.log(np.sin(new)/np.sin(th[x]))
                for y in nb[x]: r=r+np.log(h(z,new,th[y])/h(z,th[x],th[y]))
                th[x]=np.where(np.log(rng.uniform(size=chains))<r,new,th[x])
            if t>=sweeps//4: acc.append(sum(dl(z,th[x],th[nb[x][2*d]]) for x in range(V) for d in range(3)))
        E.append(np.mean(acc))
    return np.array(E)
zs=np.array([0.02,0.05,0.1,0.15,0.2,0.25,0.3,0.35,0.4,0.45,0.5,0.55,0.6,0.65,0.7]); CNT={}
for w in (2,3):
    E=count(w,zs); lz=np.log(zs); lN=np.concatenate([[0],np.cumsum(0.5*(E[1:]+E[:-1])*np.diff(lz))])
    from scipy.interpolate import PchipInterpolator as I
    e=I(lz,E); n=I(lz,lN); g=np.linspace(np.log(0.08),lz[-1],4000); par=2 if w==2 else 1
    ent=n(g)-e(g)*g-0.5*np.log(2*np.pi*np.maximum(e.derivative()(g),1e-3))+np.log(par)
    CNT[w]=lambda R,eg=e(g),en=ent: float(np.interp(R,eg,en))/np.log(10)
    print(f"states on {w}^3, log10 of the number at label sum E (saddle point):"," ".join(f"{R}:{CNT[w](R):.1f}" for R in range(8,42,4) if R<e(g[-1])), "| E at z=0.7: %.1f"%E[-1])
print("  known for 2^3, all sectors, E = 10: 605772 = 10^5.8 (../seeds)")
for line in open(sys.argv[1]):
    if not line.startswith('TAIL'): continue
    f=line.split(); w=int(f[1][2:]); nt=int(f[2][3:]); b=float(f[3][2:]); a=np.array([[float(x) for x in y.split(':')] for y in f[4:]])
    d=a[:,1]-u(a[:,0]); from scipy.interpolate import PchipInterpolator as I
    J=I(a[:,0],d).antiderivative(); g=np.linspace(b*1.001,a[-1,0],3000); L=3*w**3*(J(g)-J(b)); lz=np.log(u(g)/u(b))
    step=2 if w==2 else 1
    def eps(R0): i=np.argmin(L-R0*lz); return np.exp((L-R0*lz)[i]),np.exp(lz[i]),L[i]
    out=[]
    for tgt in (5e-3,3e-4):
        R0=step
        while eps(R0)[0]>tgt: R0+=step
        out.append((R0-step,eps(R0)))
    rho=c0(2*b)/c0(b)**2; old=2
    while u(b)**old*rho**(3*w**3)*(1)>5e-3: old+=step
    print(f"slice {w}^3, n={nt}, b={b}: old bound keeps labels up to {old-step}; Lemma 1: up to {out[0][0]} (loss 5e-3), {out[1][0]} (loss 3e-4; z={out[1][1][1]:.2f}, log bracket={out[1][1][2]:.2f}); states there 10^{CNT[w](max(out[1][0],6)):.1f}")
