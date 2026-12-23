# Exact checks for the lemmas "volume growth" and "surface identity" of OPERATOR.md. One process.
import numpy as np, math, itertools
rng=np.random.default_rng(1)
print("== E1. Lemma 1 on Ising strips (width 4, 16 states per row), exact chi^2 on n consecutive rows, c=coth(m/2)")
W=4; S=np.array(list(itertools.product([1,-1],repeat=W)))
def chain(b,h,pert=None):
    e=b*(S*np.roll(S,1,1)).sum(1)+h*S.sum(1)
    if pert is not None: e=e+pert
    T=np.exp(e[:,None]/2+e[None,:]/2+b*S@S.T); w,v=np.linalg.eigh(T); v0=np.abs(v[:,-1])
    return T*v0[None,:]/(w[-1]*v0[:,None]), v0**2, w/w[-1], v
worst=9
for b in (.2,.35,.5,.7):
    P,p,w,v=chain(b,0.); lam=max(abs(w[:-1])); m=-math.log(lam); c=1/math.tanh(m/2)
    for k in range(12):
        if k==0: P2,p2,_,_=chain(b,1e-3)                      # slow mode, small
        elif k==1: P2,p2,_,_=chain(b,1.)
        else: P2,p2,_,_=chain(b*(1+rng.normal()*.2),rng.normal()*.2,rng.normal(size=16)*.2)
        x=p2**2/p; chi1=x.sum()-1; M=P2**2/P
        for n in range(1,41):
            r=(x.sum()-1)/(n/c*chi1); worst=min(worst,r); x=x@M
            if k==0 and n in (5,40): print("  b=%.2f m=%.3f n=%2d ratio chi2_n/((n/c)chi2_1)=%.3f"%(b,m,n,r))
print("  smallest ratio over all 48 pairs, n<=40: %.4f (Lemma 1 says >=1)"%worst)

print("== E2. Lemma 2: 2D Ising, 4x4 free spins, outer boundary + or -, Q=3x3 block")
for b in (.3,.6):
    def dist(s):
        A=np.array(list(itertools.product([1,-1],repeat=16)),dtype=np.int8).reshape(-1,4,4)
        E=(A[:,1:,:]*A[:,:-1,:]).sum((1,2))+(A[:,:,1:]*A[:,:,:-1]).sum((1,2))+s*(A[:,0,:].sum(1)+A[:,-1,:].sum(1)+A[:,:,0].sum(1)+A[:,:,-1].sum(1))
        w=np.exp(b*E.astype(float)); return A,w/w.sum()
    A,wp=dist(1);_,wm=dist(-1); B=(A[:,:3,:3].reshape(-1,9)<0)
    def chi(cols):
        k=(B[:,cols]*(1<<np.arange(len(cols)))).sum(1); a=np.bincount(k,wp,1<<len(cols)); d=np.bincount(k,wm,1<<len(cols)); return (d*d/a).sum()-1
    print("  b=%.1f chi2(Q)=%.10g chi2(surface, 8 spins)=%.10g chi2(7 spins)=%.6g"%(b,chi(list(range(9))),chi([0,1,2,3,5,6,7,8]),chi([0,1,2,3,5,6,7])))

print("== E3. Gaussian field of mass mu shifted by a constant: H(A)=1.(G_A)^-1.1 (chi^2 for small shift). s=side of small cube, L=(2n-1)s")
def green(d,N,mu2):
    k=2-2*np.cos(2*np.pi*np.arange(N)/N); K=mu2
    for i in range(d): K=K+k.reshape([-1 if j==i else 1 for j in range(d)])
    return np.fft.ifftn(1/K).real
def H(G,pts):
    d=pts.shape[1];N=G.shape[0]; D=(pts[:,None,:]-pts[None,:,:])%N
    return np.linalg.solve(G[tuple(D[...,i] for i in range(d))],np.ones(len(pts))).sum()
def cube(d,L): return np.array(list(itertools.product(range(L),repeat=d)))
def surf(d,L): c=cube(d,L); return c[((c==0)|(c==L-1)).any(1)]
print("   d  mu   s  n  L   H(Q)    H(dQ)  H(Q)/H(dQ)  Lemma1 ratio  K=H(dQ)/(n^(d-1)H(Q_s))")
for d,N,mus,cases in ((2,256,(.1,.5,1.),((3,3),(3,5))),(3,64,(.2,.7,1.5),((2,2),(2,3),(3,2))),(4,24,(.5,1.,2.),((2,2),))):
    for mu in mus:
        G=green(d,N,mu*mu); m=math.acosh(1+mu*mu/2)
        for s,n in cases:
            L=(2*n-1)*s; h=H(G,cube(d,s)); hq=H(G,cube(d,L)); hs=H(G,surf(d,L)); c=1+1/math.sinh(m*s)
            # exact correlation between slabs separated by s empty layers is exp(-m(s+1)); c uses the weaker exp(-m s)
            print("   %d %.1f  %2d %2d %3d %8.3f %8.3f  %6.3f      %6.3f        %.3f"%(d,mu,s,n,L,hq,hs,hq/hs,hq/((n/c)**d*h),hs/(n**(d-1)*h)))

print("== E4. flat box P x [0,n), P=R^(d-1): H(dQ)/sum of H(faces) (K' of (Q'), subadditive capacity: <=1) and H(Q)/H(P) against n/c, c=coth(m/2)")
def flat(d,R,n): return np.array(list(itertools.product(*([range(R)]*(d-1)+[range(n)]))))
for d,N,R,mu in ((2,256,40,.5),(3,64,12,1.0),(3,64,12,.2)):
    G=green(d,N,mu*mu); m=math.acosh(1+mu*mu/2); c=1/math.tanh(m/2); hp=H(G,flat(d,R,1))
    for n in (2,4,8,12):
        q=flat(d,R,n); on=[(q[:,i]==0) for i in range(d)]+[(q[:,i]==R-1) for i in range(d-1)]+[q[:,-1]==n-1]
        hq=H(G,q); hs=H(G,q[np.any(on,0)]); hf=sum(H(G,q[o]) for o in on)
        print("  d=%d mu=%.1f R=%d n=%2d c=%.2f: K'=%.3f  H(Q)/H(P)=%.3f n/c=%.3f  H(dQ)/H(P)=%.3f  shift allowed by surface identity: %s"%(d,mu,R,n,c,hs/hf,hq/hp,n/c,hs/hp,"no, defect %.1f%%"%(100*(1-hs/hq))))
print("== E5. planted wrong case: Lemma 1 with c=1 (no correlations) must fail for the slow mode")
P,p,w,v=chain(.5,0.);P2,p2,_,_=chain(.5,1e-3); x=p2**2/p; M=P2**2/P; c1=x.sum()-1
for _ in range(39): x=x@M
print("  ratio with c=1 at n=40: %.4f (<1 as it must be)"%((x.sum()-1)/(40*c1)))
