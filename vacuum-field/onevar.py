# VACUUM lane, one variable. A = velocity field of the vacuum law (d nu/ds + div(nu A) = 0), S = strain.
# (1) line, tilted double well (RESPONSE.md kill test): A is unique. (2) S^3 class functions: one plaquette, one link with 4 plaquettes. (3) O(2) rotor.
import numpy as np, mpmath as mp
from scipy.linalg import eigh_tridiagonal
from scipy.integrate import cumulative_simpson
def cumS(y,h): return cumulative_simpson(y,dx=h,initial=0)
def cum(y,h): return np.concatenate([[0],np.cumsum((y[1:]+y[:-1])/2)*h])
def formcert(M,E,pre,add,taus):   # C(tau) = add + 2 pre [ lmax(M - tau E) + tau E1 ]
    return [add+2*pre*(np.linalg.eigvalsh((M+M.T)/2-t*np.diag(E))[-1]+t*E[0]) for t in taus]
def line(mu,sgn):
    x=np.linspace(-6,6,12001); h=x[1]-x[0]; U=(x**2-mu)**2/2+0.02*x; v=-0.08*x*sgn
    n=60; e,f=eigh_tridiagonal(1/h**2+U,-0.5/h**2*np.ones(len(x)-1),select='i',select_range=(0,n)); f=f/np.sqrt(h)
    nu=f[:,0]**2; E=e[1:]-e[0]; v0=(v*nu).sum()*h; j=len(x)//2
    def tail(q): L=cum(q,h); R=cum(q[::-1],h)[::-1]; return np.where(np.arange(len(x))<np.argmax(cum(nu,h)>0.5),L,-R)
    m=nu>1e-13*nu.max(); d=np.where(m,nu,1)
    gp=np.where(m,-2*tail((v-v0)*nu)/d,0); g=cum(gp,h); g-=(g*nu).sum()*h
    A=np.where(m,2*tail(g*nu)/d,0); S=np.gradient(A,h); ok=nu>1e-9*nu.max(); S=np.where(ok,S,0)
    r=f[:,1:]/np.where(m,f[:,0],1)[:,None]; X=np.gradient(r,h,axis=0)*np.where(ok,f[:,0],0)[:,None]; X/=np.sqrt(2*E)
    M=X.T@(S[:,None]*X)*h; Ep=np.array([(v*(f[:,k]**2-nu)).sum()*h for k in range(1,n+1)])
    true=max(-Ep[:8]/E[:8]); T=[0,.01,.1,1,10,.1/E[0],1/E[0],10/E[0]]
    print(f"line mu={mu} sign {sgn:+d}: E1={E[0]:.4f} | -E1'/E1 direct {-Ep[0]/E[0]:+.4f} lemma {2*M[0,0]:+.4f} | max_k {true:.4f} | 2 sup A' = {2*S.max():.3f} at x={x[S.argmax()]:+.2f}, 2 sup|A'| = {2*abs(S).max():.2f} | form tau=0,.01,.1,1,10,.1/E1,1/E1,10/E1:"," ".join("%.3g"%c for c in formcert(M,E,1,0,T)))
for mu in (2,3,4):
    for s in (1,-1): line(mu,s)
mp.mp.dps=60
def ground(b,R,c,n):  # S^3 radius R, H=(4/b)(-Lap/2)+b c(1-cos t), basis sin(k t); returns coefficients c0, dc0/db and float spectrum
    b=mp.mpf(b); D=[(4/b)*mp.mpf(k*k-1)/(2*R*R)+b*c for k in range(1,n+1)]; O=-b*c/mp.mpf(2)
    dD=[-(4/b**2)*mp.mpf(k*k-1)/(2*R*R)+c for k in range(1,n+1)]; dO=-mp.mpf(c)/2
    w,V=eigh_tridiagonal(np.array([float(z) for z in D]),float(O)*np.ones(n-1)); lam=mp.mpf(w[0]); x=[mp.mpf(1)]*n
    def solve(sh,rhs):
        cp=[None]*n; dp=[None]*n; cp[0]=O/(D[0]-sh); dp[0]=rhs[0]/(D[0]-sh)
        for i in range(1,n): q=D[i]-sh-O*cp[i-1]; cp[i]=O/q; dp[i]=(rhs[i]-O*dp[i-1])/q
        y=[None]*n; y[-1]=dp[-1]
        for i in range(n-2,-1,-1): y[i]=dp[i]-cp[i]*y[i+1]
        return y
    ap=lambda DD,OO,y:[DD[i]*y[i]+(OO*y[i-1] if i else 0)+(OO*y[i+1] if i<n-1 else 0) for i in range(n)]
    for it in range(12):
        y=solve(lam-mp.mpf(10)**(-20 if it>2 else -8),x); nn=mp.sqrt(sum(z*z for z in y)); x=[z/nn for z in y]; lam=sum(p*q for p,q in zip(x,ap(D,O,x)))
    if x[0]<0: x=[-z for z in x]
    q=ap(dD,dO,x); dl=sum(p*z for p,z in zip(x,q)); y=solve(lam-mp.mpf(10)**(-40),[dl*p-z for p,z in zip(x,q)]); ov=sum(p*z for p,z in zip(x,y)); return x,[z-ov*p for z,p in zip(y,x)],w,V
def sphere(b,R,c,name,n=90,G=1500):
    x,dx,w,V=ground(b,R,c,n); t=np.linspace(0,np.pi,G+1); h=t[1]; p=np.zeros(G+1); dp=np.zeros(G+1)
    for i in range(1,G):
        c2=2*mp.cos(mp.pi*i/G); s0=mp.mpf(0); s1=mp.sin(mp.pi*i/G); a=mp.mpf(0); d=mp.mpf(0)
        for k in range(n): a+=x[k]*s1; d+=dx[k]*s1; s0,s1=s1,c2*s1-s0
        p[i]=float(a); dp[i]=float(d)
    nu=p**2; dn=2*p*dp; L=-cumS(dn,h); Rr=cumS(dn[::-1],h)[::-1]; mid=np.argmax(cum(nu,h)>0.5*nu.sum()*h)
    a=np.zeros(G+1); i=np.arange(1,G); a[i]=np.where(i<mid,L[i],Rr[i])/nu[i]; Sr=np.gradient(a,h); Sa=np.zeros(G+1); Sa[i]=a[i]/np.tan(t[i]); Sr[0]=Sr[1]; Sr[-1]=Sr[-2]
    q0=sum((k+1)*(-1)**k*x[k] for k in range(n)); q1=sum((k+1)*(-1)**k*dx[k] for k in range(n)); Spi=float(-2*q1/q0/3)  # exact: S(pi) = -(1/3) d log nu(pi)/db
    e=(w[1:13]-w[0]); k=np.arange(1,n+1); F=np.sin(np.outer(t,k))@V; F[:,0]=p*np.sign(F[mid,0]) ; ok=(np.arange(G+1)>0)&(np.arange(G+1)<G)
    good=nu>1e-22*nu.max(); r=np.where((ok&good)[:,None],F[:,1:13]/np.where(p==0,1,p)[:,None],0); X=np.gradient(r,h,axis=0); X[~good]=0; X[:3]=0; X[-3:]=0
    lam=e*b/4; Y=X*np.sqrt(nu)[:,None]; N=(Y**2).sum(0)*h; Y/=np.sqrt(N); M=Y.T@(np.where(good,Sr,0)[:,None]*Y)*h
    db=1e-4; ww=lambda B:eigh_tridiagonal((4/B)*(k*k-1)/(2*R*R)+B*c,-B*c/2*np.ones(n-1),eigvals_only=True)
    fd=-(np.log(ww(b+db)[1:5]-ww(b+db)[0])-np.log(ww(b-db)[1:5]-ww(b-db)[0]))/(2*db)
    q=1/b+2*np.array([M[j,j] for j in range(4)])
    print(f"{name} b={b:5.1f}: C true k=1..4 "+" ".join("%.4f/%.4f"%z for z in zip(fd,q))+f" | sup radial {Sr[2:-2].max():.4f} at {t[Sr[2:-2].argmax()+2]:.2f}, sup angular {Sa[2:-4].max():.4f}, S(pi) exact {Spi:.4f} | C pointwise {1/b+2*max(Sr[2:-2].max(),Spi):.4f} | C form tau=1/b^2,10/b^2,.1/e1,1/e1: "+" ".join("%.3f"%z for z in formcert(M,lam,1,1/b,[1/b**2,10/b**2,.1/lam[0],1/lam[0]])))
for b in (1,2,4,8,16): sphere(b,1,1,"one plaquette, 4 links  ")
for b in (1,2,4,8): sphere(b,2,4,"one link, 4 plaquettes  ")
