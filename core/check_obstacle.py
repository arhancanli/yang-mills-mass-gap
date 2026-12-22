# Checks for CORE.md sections 1 and 2. Floating point; sanity checks, not proofs.
import numpy as np
from scipy.special import ive
def u(beta,jm):  # u_j=I_{2j+1}/I_1, index d=2j+1=1..jm
    d=np.arange(1,jm+1); return ive(d,beta)/ive(1,beta)
print("A. Period-2 plaquette-only array: one block = 2D model, edge kernel sum_j u_j^4 chi_j chi_j")
def block(beta,r,nq=48):
    k=np.arange(1,nq+1); th=k*np.pi/(nq+1); wt=2/(nq+1)*np.sin(th)**2   # Haar on classes, exact for low degree
    chi=np.array([np.sin(d*th)/np.sin(th) for d in range(1,r+1)])
    lam=u(beta,r)**4
    K=np.einsum('d,da,db->ab',lam,chi,chi)
    A=np.sqrt(lam)[:,None]*chi*np.sqrt(wt)
    AA=np.einsum('ia,ja->ija',A,A)                                   # [j,j',a]
    # row of 2 sites (two horizontal edges): matrix (j1 j2),(j1' j2')
    S2=np.einsum('ija,ab,klb->ikjl',AA,K**2,AA,optimize=True).reshape(r*r,r*r)
    e2=np.linalg.eigvalsh((S2+S2.T)/2)
    U,s,_=np.linalg.svd(K); q=r; G=U[:,:q]*np.sqrt(s[:q])            # K=G G^T (rank r)
    W=np.einsum('ija,ax,ay->ijxy',AA,G,G,optimize=True)
    H=np.einsum('ijxy,klyz->ikjlxz',W,W,optimize=True)
    T=np.einsum('abcdxz,efghzx->abefcdgh',H,H,optimize=True).reshape(r**4,r**4)
    e4=np.linalg.eigvalsh((T+T.T)/2)
    P=lambda e,m:np.sum(np.abs(e)**m)
    return P(e2,2),P(e2,4),P(e4,2),P(e4,4),P(e4,8),e4[-2]/e4[-1]
for beta in (1.,2.,4.,6.,8.,12.,16.,24.):
    r=5 if beta<=2 else (6 if beta<=6 else 7)
    Y22,Y24,Y42,Y44,Y48,ra=block(beta,r)
    print(f"  beta={beta:5.1f} r={r} D2(2)={4*np.log(Y22)-np.log(Y44):8.5f} p(2x2)={2*np.log(Y22)-np.log(Y24):8.5f} p(4x4)={2*np.log(Y44)-np.log(Y48):8.5f} lam2/lam1(width 4)={ra:.5f} sym {Y24/Y42-1:.1e}")
print(f"  [log2={np.log(2):.4f}, 3log2={3*np.log(2):.4f}; broken phase values]")
print("B. single-site laws with positive loops: weight of theta near pi/2 against near 0,pi")
N=200000; t=(np.arange(N)+.5)*np.pi/N; m=2/np.pi*np.sin(t)**2*np.pi/N
for lam in (10.,100.,1000.,10000.):
    w=m*np.exp(2*lam*(np.cos(4*t)-1)); mid=np.abs(t-np.pi/2)<np.pi/4
    print(f"  Re tr h^4, lambda={lam:7.0f}: P(class near pi/2)={w[mid].sum()/w.sum():.6f}  1-P={w[~mid].sum()/w.sum():.2e}")
print("C. 2D SU(2) exact: D(beta;n=4)=4logZ(16)-logZ(64): sign of the second difference in beta")
def lZ(beta,A,jm=400): return np.log(np.sum(u(beta,jm)**A))
for b in (1,2,4,8,16,32,64.):
    h=.05*b; D=lambda x:4*lZ(x,16)-lZ(x,64); d2=(D(b+h)-2*D(b)+D(b-h))/h**2
    print(f"  beta={b:5.0f} D={D(b):9.5f} D''={d2:+.3e}")
print("D. centre-flip lemma, 2D SU(2): Z_odd/Z_even <= tanh(beta)^L")
for b in (1.,3.,8.,20.):
    s=[]
    for L in (2,4,16):
        v=u(b,400)**(L*L); q=v[1::2].sum()/v[0::2].sum(); s.append(f"L={L}: {q:.3e}<={np.tanh(b)**L:.3e} {q<=np.tanh(b)**L}")
    print(f"  beta={b:4.0f} "+"; ".join(s))
print("E. 2D U(1) with theta: test, identity, P(Q odd), flip lemma at theta=pi")
ph,wq=np.polynomial.legendre.leggauss(400); ph=ph*np.pi; wq=wq/2
def um(b,th,M=60):
    mm=np.arange(-M,M+1); return mm,np.array([np.sum(wq*np.exp(b*(np.cos(ph)-1))*np.cos((th/(2*np.pi)-k)*ph)) for k in mm])
for b in (2.,6.):
    for n in (2,4,8,16):
        z={}
        for th in (0.,np.pi):
            mm,v=um(b,th); s=np.max(np.abs(v))
            for A in (n*n,4*n*n): z[th,A]=A*np.log(s)+np.log(np.sum((v/s)**A))
        D0=4*z[0.,n*n]-z[0.,4*n*n]; Dp=4*z[np.pi,n*n]-z[np.pi,4*n*n]
        R=np.exp(z[np.pi,4*n*n]-z[0.,4*n*n]); mm,vp=um(b,np.pi); vp=vp/np.max(vp); A=n*n
        ev=np.sum(vp[mm%2==0]**A); od=np.sum(vp[mm%2==1]**A)
        print(f"  beta={b:3.0f} n={n:3d} D_0={D0:.3e} D_pi={Dp:.4f} P_2n(Q odd)={(1-R)/2:.4f} | pi: odd/even={od/ev:.4f} tanh^n={np.tanh(b)**n:.4f}")
q=np.exp(-2*np.pi); t3=1+2*sum(q**(k*k) for k in range(1,6)); t2=2*sum(q**((k+.5)**2) for k in range(6)); eta=np.exp(-np.pi/12)*np.prod([1-np.exp(-2*np.pi*k) for k in range(1,20)])
print(f"F. SU(2)_1 (2D O(3), theta=pi, infrared): D={3*np.log((t3**2+t2**2)/eta**2):.5f}; lower bound of the 2D version log(4/3)={np.log(4/3):.4f}")
