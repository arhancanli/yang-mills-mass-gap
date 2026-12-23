# Referee program for Lemma T and Theorem L. Weights nu = e^{-W} are given analytically; L = -(1/2)Lap + (1/2)grad W.grad by Galerkin with polynomials.
# (author: finite differences for H). SU(2): exact matrix algebra in the Peter-Weyl basis, general (non class) functions.
import numpy as np, itertools, time
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
t0=time.time(); rng=np.random.default_rng(2)
def cheb(X,deg,M):
    z,w=np.polynomial.legendre.leggauss(M); C=np.polynomial.chebyshev; I=np.eye(deg+1)
    T=[np.stack([C.chebval(z,C.chebder(I[k],d) if d else I[k])/X**d for k in range(deg+1)],1) for d in range(3)]
    return z*X,w*X,T
def rn(W,v,N,X,deg,M,nm,hv=None,gv=None,HW=None,TW=None,kmax=5):
    x,w,T=cheb(X,deg,M); P=np.stack(np.meshgrid(*[x]*N,indexing='ij'),-1).reshape(-1,N); ww=w
    for _ in range(N-1): ww=np.multiply.outer(ww,w)
    ww=ww.ravel(); idx=[i for i in itertools.product(range(deg+1),repeat=N) if sum(i)<=deg]; idx=np.array(idx)
    def B(d):                                               # d = derivative order per axis
        out=T[d[0]][:,idx[:,0]]
        for a in range(1,N): out=(out[...,None,:]*T[d[a]][:,idx[:,a]]).reshape(-1,len(idx))
        return out
    nu=ww*np.exp(-(W(P)-W(P).min())); nu/=nu.sum(); sq=np.sqrt(nu)[:,None]
    e=np.eye(N,dtype=int); B0=B(0*e[0]); _,s,Vt=np.linalg.svd(B0*sq,full_matrices=False); k=s>1e-11*s[0]; R=Vt[k].T/s[k]
    F=B0@R; dF=[B(e[a])@R for a in range(N)]; L=.5*sum((g*nu[:,None]).T@g for g in dF); E,O=np.linalg.eigh(L)
    vv=v(P); vb=vv-(vv*nu).sum(); c=O.T@(F.T@(nu*vb)); inv=np.where(E>1e-9,1/np.maximum(E,1e-9),0); phi=-O@(inv**2*c)
    S=[[B(e[a]+e[b])@(R@phi) for b in range(N)] for a in range(N)]
    # a second field A: A = grad phi + nu^{-1} curl  (div_nu-free part)  for N=2: A2 = grad phi + (d_y - W_y, -(d_x - W_x)) q
    d=[];i1=[];cm=[]
    for j in range(1,kmax+1):
        r=F@O[:,j]; g=[G@O[:,j] for G in dF]; d.append((vb*r*r*nu).sum()); i1.append(-sum((S[a][b]*g[a]*g[b]*nu).sum() for a in range(N) for b in range(N))); cm.append(E[j])
    d,i1,cm=map(np.array,(d,i1,cm)); inn=(nu/ww>1e-9*(nu/ww).max()); Sm=np.stack([np.stack(s_,-1) for s_ in S],-2)[inn]; sS=2*np.abs(np.linalg.eigvalsh(Sm)).max()
    print(f"{nm}: residual of L phi eq {np.abs(L@(O@(inv*c))-F.T@(nu*vb)).max():.1e}; E' direct/identity "+" ".join("%.6f/%.6f"%z for z in zip(d,i1))+f" | max diff {np.abs(d-i1).max():.1e}, wrong sign diff {np.abs(d+i1).max():.2f}, factor 2 diff {np.abs(d-2*i1).max():.2f} | max|E'|/E {np.abs(d/cm).max():.4f} <= 2sup|S| {sS:.4f}",end="")
    if HW is not None:
        H=HW(P)/2; di=np.einsum('ijj->ij',H); kap=(2*di-np.abs(H).sum(2)).min() if N>1 else di.min(); tau=(np.abs(TW(P))/2).sum((1,2)).max(); h=np.abs(np.linalg.eigvalsh(hv(P))).max(); g=np.abs(gv(P)).max()
        print(f" <= Theorem L {h/(2*kap**2)+1.5*g*tau/kap**3:.4f} (kappa {kap:.3f} tau {tau:.3f} h {h:.3f} g {g:.3f})",end="")
    print()
rn(lambda p:.35*p[:,0]**4+.4*p[:,0]**3+.5*p[:,0]**2+.3*p[:,0],lambda p:np.sin(1.3*p[:,0])+.2*p[:,0]**2,1,4.6,34,400,"1D, asymmetric quartic")
rn(lambda p:1.2*p[:,0]**2+.9*p[:,1]**2+.7*p[:,0]*p[:,1]+.15*p[:,0]**4+.2*p[:,0]**2*p[:,1]**2+.3*p[:,0],lambda p:np.sin(p[:,0]+.5*p[:,1])+.3*p[:,0]*p[:,1],2,4.8,22,80,"2D, coupled, not Gaussian")
# Theorem L: W = x.C.x + 2 sum a log cosh(s x_l), v = sum cos + coupling; everything known at every field
def TL(N,C,a,s,q,X,deg,M,nm):
    W=lambda p:np.einsum('ij,jk,ik->i',p,C,p)+2*a*(np.logaddexp(s*p,-s*p)).sum(1)
    HW=lambda p:2*C[None]+2*a*s*s*np.einsum('ij,jk->ijk',1/np.cosh(s*p)**2,np.eye(N))
    def TW(p):
        t=np.zeros((len(p),N,N,N)); 
        for l in range(N): t[:,l,l,l]=-4*a*s**3*np.tanh(s*p[:,l])/np.cosh(s*p[:,l])**2
        return t                                             # sum over (l,b) for each a: axes (0:l,1:b)
    v=lambda p:np.cos(p).sum(1)+q*np.sin(p[:,0]-p[:,1]); g=lambda p:-np.sin(p)+q*np.cos(p[:,0]-p[:,1])[:,None]*np.array([1,-1]+[0]*(N-2))
    u=np.array([1,-1]+[0]*(N-2)); hv=lambda p:-np.einsum('ij,jk->ijk',np.cos(p),np.eye(N))-q*np.sin(p[:,0]-p[:,1])[:,None,None]*np.outer(u,u)
    rn(W,v,N,X,deg,M,nm,hv,g,HW,TW)
TL(2,np.array([[1.2,-.3],[-.3,1.]]),.5,1.2,.6,5.2,24,90,"Theorem L 2 variables")
TL(2,np.array([[.9,.2],[.2,.8]]),1.,.6,-.4,5.8,24,90,"Theorem L 2 variables, b")
TL(3,np.array([[1.2,-.3,0],[-.3,1.,-.2],[0,-.2,1.1]]),.4,1.,.5,4.6,13,34,"Theorem L 3 variables")
print("time %.0f s"%(time.time()-t0))
# --- "for ANY vector field A": 1D, A -> A + c/nu keeps (1/2)div_nu A = g. Claim fails by -c int W' r'^2 dx = -c E (r(+inf)^2 - r(-inf)^2)
W1=lambda x:1.4*x**3+1.2*x*x+x+.3; X=25.            # same quartic; r'' = W' r' - 2 E r, inward integration is stable
def side(E,sg,dense=False):
    f=lambda x,y:[y[1],W1(x)*y[1]-2*E*y[0],W1(x)*y[1]**2,0]
    y0=2*E/W1(sg*X); s=solve_ivp(lambda u,y:[sg*(-1)*z for z in f(sg*(X-u),y)],(0,X),[1.,y0,0.,0.],method='Radau',rtol=1e-9,atol=1e-12); return s.y[:,-1]
det=lambda E:(lambda a,b:a[0]*b[1]-a[1]*b[0])(side(E,1),side(E,-1))
g=np.linspace(.3,3.2,30); dv=[det(e) for e in g]; ro=[brentq(det,g[i],g[i+1],xtol=1e-11) for i in range(29) if dv[i]*dv[i+1]<0][:1]
for E in ro:
    a,b=side(E,1),side(E,-1); q=a[0]/b[0]                 # scale the left solution by q: r(-inf)=q*(1+..), r(+inf)=1+..
    I=-a[2]*(1)+b[2]*q*q*(1); I=(-a[2])+(b[2]*q*q)       # int_0^X and int_{-X}^0 (signs from the direction of integration)
    print(f"1D quartic: E_1={E:.6f}; int W' r'^2 dx over [-{X:.0f},{X:.0f}] = {I:.5f}, boundary formula E(r(X)^2-r(-X)^2)+[r'^2/2] = {E*(1-q*q):.5f} (r(X)=1, r(-X)={q:.4f}): not 0, so the identity fails for A + c/nu, c != 0")
print("time %.0f s"%(time.time()-t0))
