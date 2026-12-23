# Free fields on a slice (2L)^3, isotropic lattice, time distance L. Exact split P = Dc + fine for linear block averages.
# kernel of T^L: exp(-x s coth(wL) x/2 - y s coth(wL) y/2 + x s/sinh(wL) y), s = sinh w, 2 sinh(w/2) = |p^|.
import numpy as np, itertools
def mom(N):
    p = 2*np.pi*np.arange(N)/N
    return p, 2-2*np.cos(p)
def fold(a, nb, M):   # sum over j of p = q + 2 pi j/M, index n = q + nb*j
    return a.reshape(M,nb,M,nb,M,nb).sum(axis=(0,2,4))
def setup(nb, M, L):
    N = nb*M; p, h = mom(N)
    D2 = np.array([abs(np.exp(1j*q*np.arange(M)).sum()/M)**2 for q in p])
    x = h[:,None,None]+h[None,:,None]+h[None,None,:]
    w = 2*np.arcsinh(np.sqrt(x)/2); s = np.sinh(w)
    m = np.ones(x.shape,bool); m[0,0,0]=False
    th = np.where(m, np.tanh(w*L/2), 1.0); s1 = np.where(m, s, 1.0)
    return D2, m, w, s1, th
def scalar(nb, M, L, kind='avg'):
    D2,m,w,s,th = setup(nb,M,L)
    B = D2[:,None,None]*D2[None,:,None]*D2[None,None,:] if kind=='avg' else np.full(m.shape, 1.0/M**3)
    Aq, Bq = fold(np.where(m,B/(s*th),0),nb,M), fold(np.where(m,B*th/s,0),nb,M)
    k = np.ones(Aq.shape,bool); k[0,0,0]=False
    Dc = .5*np.log(Aq[k]/Bq[k]).sum()
    P = -np.log(th[m]).sum() if kind=='avg' else fold(-np.log(th),nb,M)[k].sum()
    lam = 2-2*np.cos(np.pi/M); c = 2*np.arcsinh(np.sqrt(3))/(2*np.sqrt(3))
    bd = ((s[m]/np.sinh(w[m]*L))*(1-B[m])).sum()/(np.sqrt(lam)*np.tanh(c*np.sqrt(lam)*L/2))
    return P, Dc, P-Dc, bd
def photon(nb, M, L, kind='avg'):
    D2,m,w,s,th = setup(nb,M,L)
    B = D2[:,None,None]*D2[None,:,None]*D2[None,None,:]
    Dt = [D2[:,None,None], D2[None,:,None], D2[None,None,:]]
    g=[[fold(np.where(m,(B if kind=='avg' else 1.0)*Dt[i]/(s*th**sg),0),nb,M) for i in range(3)] for sg in (1,-1)]
    q = 2*np.pi*np.arange(nb)/nb; cq = 2-2*np.cos(q)
    c = [cq[:,None,None], cq[None,:,None], cq[None,None,:]]; cs = c[0]+c[1]+c[2]
    k = np.ones(cs.shape,bool); k[0,0,0]=False
    def ld(a): return np.log((a[0]*a[1]*a[2]*(c[0]/a[0]+c[1]/a[1]+c[2]/a[2]))[k]/cs[k])
    Dc = .5*(ld(g[0])-ld(g[1])).sum()
    P = -2*np.log(th[m]).sum() if kind=='avg' else fold(-2*np.log(th),nb,M)[k].sum()
    return P, Dc, P-Dc
print("=== A1 scalar, block averages, slice (2L)^3 : l/L, M=l/a, P(p!=0), Dc, fine, proved bound, fine/(l/L)^3")
for nb in (4,8,16):
    for M in (2,3,4,6,8)+((12,) if nb<16 else ()):
        P,D,f,b = scalar(nb,M,nb*M//2); r=2/nb
        print(f"1/{nb//2} M={M:2d} P={P:.5f} Dc={D:.5f} fine={f:.6f} bound={b:.5f} coef={f/r**3:.4f}")
print("=== A2 photons (2 polarisations), gauge covariant averages of A over cube x segment")
for nb in (4,8,16):
    for M in (2,3,4,6,8)+((12,) if nb<16 else ()):
        P,D,f = photon(nb,M,nb*M//2); r=2/nb
        print(f"1/{nb//2} M={M:2d} P={P:.5f} Dc={D:.5f} fine={f:.6f} share={f/P:.5f} coef={f/r**3:.4f}")
print("=== A3 larger slices at fixed L: l/L=1/4, M=4, L=16, slice 2L,4L,(8L): fine per (2L)^3")
for v in (1,2,4):
    f1=scalar(8*v,4,16)[2]; f2=photon(8*v,4,16)[2]
    print(v, f"scalar {f1/v**3:.6f}  photon {f2/v**3:.6f}")
print("=== A4 PLANTED BAD MAPS: point values (scalar), straight single lines (photon): fine part, l/L=1/4 (q!=0 only)")
for M in (2,4,8,12):
    a=scalar(8,M,4*M,'pt'); b=photon(8,M,4*M,'line')
    print(f"M={M:2d} scalar point: P={a[0]:.4f} fine={a[2]:.5f} ({a[2]/a[0]:.2f})   photon line: P={b[0]:.4f} fine={b[2]:.5f} ({b[2]/b[0]:.2f})")
print("=== A5 kappa = l * lowest eigenvalue of |p| compressed to the fine space (continuous time), minimum over q")
def kappa(nb,M,ph):
    best=9e9
    for q in itertools.combinations_with_replacement(range(nb//2+1),3):
        js=list(itertools.product(range(M),repeat=3))
        P=np.array([[2*np.pi*(q[i]+nb*j[i])/(nb*M) for i in range(3)] for j in js])
        W=np.array([[np.exp(1j*t*np.arange(M)).sum()/M for t in p] for p in P])
        D=W.prod(axis=1); om=np.sqrt((2-2*np.cos(P)).sum(1)); n=len(P)
        if not ph:
            B=(D/np.linalg.norm(D))[:,None]; O=np.diag(om).astype(complex)
        else:
            if sum(q)==0: continue
            dh=np.exp(1j*P)-1; cq=np.exp(1j*np.array(q)*2*np.pi/nb)-1
            Tb=np.zeros((3*n,2*n),complex); G=np.zeros((3*n,n),complex)
            for a in range(n):
                u,_,_=np.linalg.svd(dh[a][:,None]); Tb[3*a:3*a+3,2*a:2*a+2]=u[:,1:]; G[3*a:3*a+3,a]=dh[a]
            u,_,_=np.linalg.svd(cq[:,None]); beta=u[:,1:]
            V=np.stack([np.conj(D[a]*W[a,i])*beta[i] for a in range(n) for i in range(3)])
            r=abs(G.conj().T@V).max(); assert r<1e-9, r
            B,_=np.linalg.qr(Tb.conj().T@V); O=np.diag(np.repeat(om,2)).astype(complex)
        Q=np.eye(len(O))-B@B.conj().T
        best=min(best,np.linalg.eigvalsh(Q@O@Q+1e6*B@B.conj().T)[0])
    return best*M
for nb,M in ((4,2),(4,3),(4,4),(8,2),(8,3)):
    print(nb,M,f"scalar kappa={kappa(nb,M,False):.4f} (proved >= {M*2*np.sin(np.pi/2/M):.4f})  photon kappa={kappa(nb,M,True):.4f}")
