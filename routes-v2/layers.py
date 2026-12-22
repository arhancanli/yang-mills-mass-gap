"""Number of multiplets of one w x w layer with an open spin at every site (the bond of a layer-by-layer contraction, ../seeds/v2 section 9),
at label sum E of the links of the layer.  N(z) = int prod dg_x prod_links h_z(g_x,g_y) prod_x 1/(2-2cos th_x); saddle point. Estimate only."""
import numpy as np
from scipy.interpolate import PchipInterpolator as I
rng=np.random.default_rng(8)
P=lambda z,c:(1-z*z)/(1-2*z*c+z*z)
h=lambda z,a,b:0.25*(P(z,np.cos(a-b))-P(z,np.cos(a+b)))/(z*np.sin(a)*np.sin(b))
def run(w,zs,opened,chains=2000,sweeps=240):
    V=w*w; idx=np.arange(V).reshape(w,w); nb=[[] for _ in range(V)]; L=[]
    for d in range(2):
        for a,b in zip(idx.ravel(),np.roll(idx,-1,axis=d).ravel()): nb[a].append(b); nb[b].append(a); L.append((a,b))
    f=(lambda t:-np.log(2-2*np.cos(t))) if opened else (lambda t:0*t)
    th=np.arccos(rng.uniform(-1,1,(V,chains))); E=[]
    for z in zs:
        acc=[]
        for t in range(sweeps):
            for x in range(V):
                new=np.abs(th[x]+rng.normal(size=chains)*0.9); new=np.where(new>np.pi,2*np.pi-new,new); new=np.clip(new,1e-6,np.pi-1e-6)
                r=2*np.log(np.sin(new)/np.sin(th[x]))+f(new)-f(th[x])
                for y in nb[x]: r=r+np.log(h(z,new,th[y])/h(z,th[x],th[y]))
                th[x]=np.where(np.log(rng.uniform(size=chains))<r,new,th[x])
            if t>=sweeps//4: acc.append(np.mean(sum((np.log(h(z*1.0001,th[a],th[b]))-np.log(h(z*0.9999,th[a],th[b])))/2e-4 for a,b in L)))
        E.append(np.mean(acc))
    E=np.array(E); lz=np.log(zs); lN=np.concatenate([[E[0]],E[0]+np.cumsum(0.5*(E[1:]+E[:-1])*np.diff(lz))])
    e=I(lz,E); n=I(lz,lN); g=np.linspace(lz[0],lz[-1],4000); par=1 if opened or w%2 else 2
    return lambda R:float(np.interp(R,e(g),n(g)-e(g)*g-0.5*np.log(2*np.pi*np.maximum(e.derivative()(g),1e-3))+np.log(par)))/np.log(10)
zs=np.array([0.01,0.02,0.04,0.07,0.1,0.14,0.18,0.23,0.28,0.34,0.4,0.46,0.52,0.58,0.64])
c=run(2,zs,True); print("2x2 open, log10 at E=4,5,6: %.2f %.2f %.2f ; exact (../seeds/v2) %.2f %.2f %.2f"%(c(4),c(5),c(6),*np.log10([1988,8808,35752])))
c=run(3,zs,True); print("3x3 open, log10 at E:"," ".join(f"{R}:{c(R):.1f}" for R in (6,8,10,12,14,16,18,20)))
