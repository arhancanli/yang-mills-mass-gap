# referee1: Theorem E and the reading "one-slice errors are free"; Theorems A, B, E on random kernels; the old demand
import numpy as np
rng=np.random.default_rng(5)
def Hs(r): r=r/r.sum(); return -2*np.log(np.linalg.eigvalsh(np.sqrt(r))[-1])
print("== 1 two coarse states, k = [[1,.02],[.02,.1]]: one-slice error a = (0, c)")
k=np.array([[1,.02],[.02,.1]]); r=k**2
for c in (0,1,np.log(10),2*np.log(10)):
    e=np.exp(np.array([0,c])); w,U=np.linalg.eigh(np.sqrt(r)); th=np.abs(U[:,-1]); X=np.sqrt(r)/np.outer(th,th); q=th**2*e; q/=q.sum(); Q=np.outer(q,q); m=(Q*X).sum()
    print(f" c={c:.3f}: H*(rho')={Hs(r*np.outer(e,e)):.4f}  bound of Theorem E={np.log((Q*X*X).sum()/m**2):.4f}")
N=12; x=(1-2*((np.arange(2**N)[:,None]>>np.arange(N))&1)).astype(float)
def kern(K,extra=None,L=6):
    W1=np.array([[np.exp(K),np.exp(-K)],[np.exp(-K),np.exp(K)]])/(2*np.cosh(K)); W=np.ones((1,1))
    for _ in range(N): W=np.kron(W1,W)
    v=np.exp(.5*K*(x*np.roll(x,1,1)).sum(1)-.5*K*N) if extra is None else np.exp(.5*extra)
    T=v[:,None]*W*v[None,:]; T2=T@T; T3=T2@T; del T,T2; return T3@T3
def Pn(k): return 2*np.log(np.trace(k))-np.log((k**2).sum())
K0=.28747; k=kern(K0); P0=Pn(k)
lab=np.zeros(2**N,int)
for b in range(4): lab=lab*4+((x[:,3*b:3*b+3].sum(1)+3)/2).astype(int)
S=np.zeros((256,2**N)); S[lab,np.arange(2**N)]=1; R=S@(k**2)@S.T; R/=R.sum(); del k
u=np.array([[(i//4**(3-b))%4*2-3 for b in range(4)] for i in range(256)]).astype(float)
w,U=np.linalg.eigh(np.sqrt(R)); th=np.abs(U[:,-1]); q0=th**2
print(f"== 2 Ising ring N=12, L=6, K={K0}: P={P0:.5f}, blocks of 3, Dc={2*np.log(np.sqrt(np.diag(R)).sum()):.5f}, H*={Hs(R):.6f}")
print("   one-slice error a(u) = c x (sum over neighbouring blocks u_b u_b'), one sign; rms of a(u)+a(v) in the exact product law | uniform over pictures")
for c in (0,.05,.1,.2,.4,.8):
    a=c*(u*np.roll(u,1,1)).sum(1); e=np.exp(a-a.max()); r2=R*np.outer(e,e); m=(q0*a).sum(); s=np.sqrt(2*(q0*(a-m)**2).sum())
    print(f"   c={c:.2f}: rms {s:.2f} | {np.sqrt(2)*a.std():.2f}, per block {c}: H*={Hs(r2):.4f}  Dc={2*np.log(np.sqrt(np.diag(r2/r2.sum())).sum()):.4f}")
print("== 3 old demand: P(K) and change per site eps (nearest neighbours: 2 bonds per site, eps = 2 dK)")
h=.002; Pp,Pm=Pn(kern(K0+h)),Pn(kern(K0-h)); g=(Pp-Pm)/2/h; print(f"   dP/dK={g:.3f}, per eps {g/2:.3f}; 0.029/that = {.058/g:.4f}; 0.029/(2 x 144) = {.029/288:.6f}; ratio {.058/g/(.029/288):.0f}")
for d in (.009,.014,.018): print(f"   K0+{d}: P={Pn(kern(K0+d)):.4f} (eps={2*d:.3f})")
f=np.sqrt(np.exp(.0435)-1); a=-f+np.sqrt(f*f+.058); print(f"   TWO_ENDS Theorem 3 form (Theorem 2 + second order) for a short term, P up to 0.087: factor {f:.3f}, eps <= {a/144:.2e}; ratio to 0.036: {.0361/(a/144):.0f}, to 0.078: {.0776/(a/144):.0f}")
print("== 4 random: Theorem A (two channels in a chain), B, E")
bad=[0]*5; mx=0
for t in range(400):
    n=rng.integers(4,12); A=rng.normal(size=(n,n))*np.exp(rng.normal(size=n)*1.5); k=A@A.T; ev,V=np.linalg.eigh(k); hs=np.linalg.norm(k); tr=np.trace(k)
    w2=rng.dirichlet(np.ones(6)*.3,n).T; c=rng.dirichlet(np.ones(3)*.3,6).T; w1=c@w2
    no=lambda w:np.array([np.linalg.norm(k*np.sqrt(np.outer(z,z))) for z in w]); d1,d2,P=(2*np.log(no(w1).sum()/hs),2*np.log(no(w2).sum()/hs),2*np.log(tr/hs))
    psi=V[:,-1]; keep=sum((ev*((psi*z)@V)**2).sum()/(z@psi**2) for z in w2); B=-2*np.log(keep/tr)
    bad[0]+=d1<-1e-10; bad[1]+=d2<d1-1e-10; bad[2]+=P<d2-1e-10; bad[3]+=P-d2>B+1e-9; mx=max(mx,(P-d2)/B)
    r=np.abs(k)**2; ww,U=np.linalg.eigh(np.abs(k)); th=np.abs(U[:,-1]); X=np.abs(k)/np.outer(th,th); a=rng.normal(size=n)*2; C=rng.normal(size=(n,n)); C=C+C.T; q=th**2*np.exp(a); q/=q.sum(); Q=np.outer(q,q); X=X*np.exp(C/2)
    bad[4]+=Hs(r*np.exp(a[:,None]+a[None,:]+C))>np.log((Q*X*X).sum()/(Q*X).sum()**2)+1e-9
print("   violations (Dc1>=0, chain, Dc2<=P, B, E):",bad,"largest (P-Dc)/bound B:",round(mx,3))
