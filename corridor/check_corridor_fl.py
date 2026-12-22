# Sanity checks for CORRIDOR.md (floating point, one program; not a proof).
import numpy as np, time
from scipy.special import ive
from scipy.optimize import minimize
T0=time.time(); rng=np.random.default_rng(7)
SH=[(0.,.5),(.5,0.),(.5,.5)]                      # momentum shifts of the three colours in directions 0,1
def mesh(M,k,s): return [2*np.pi*(np.arange(M)+s[0])/M,2*np.pi*(np.arange(M)+s[1])/M,2*np.pi*np.arange(k*M)/(k*M),2*np.pi*np.arange(k*M)/(k*M)]
wrap=lambda p:(p+np.pi)%(2*np.pi)-np.pi
def grid(v): return sum(x.reshape([-1 if a==i else 1 for a in range(4)]) for i,x in enumerate(v))
# A. Gamma(l,4l) and the bound (6.3)
def gam(l):
    r=0
    for s in SH:
        L=[np.log(grid([4*np.sin(p/2)**2 for p in mesh(l,k,s)])).sum() for k in (4,8)]
        r-=4*L[0]-L[1]
    return r
def bnd(l):
    r=0
    for s in SH:
        m=mesh(l,4,s); w=sum(4*np.sin(x/2)**2 for x in np.meshgrid(m[0],m[1],m[2],indexing='ij'))
        r+=16*(-np.log1p(-np.exp(-4*l*2*np.arcsinh(np.sqrt(w)/2)))).sum()
    return r
for l in (2,3,4,6,8,12): print('A l=%d Gamma=%.4e bound(6.3)=%.4e ok=%s'%(l,gam(l),bnd(l),0<gam(l)<=bnd(l)))
n=np.arange(-12,13); c=0
for s in SH:
    a,b,k=np.meshgrid(n+s[0],n+s[1],np.arange(-60,61)/4,indexing='ij'); c+=16*(-np.log1p(-np.exp(-8*np.pi*np.sqrt(a*a+b*b+k*k)))).sum()
print('A continuum bound (6.4) = %.5e ; 1/88 = %.5e'%(c,1/88))
# B. unit-scale Gaussian number 4G_4-G_8 with the blocked metric (17.1)-(17.2), L=3, J=4, kappa=1, depth N
xt,wt=np.polynomial.legendre.leggauss(90); u=(xt+1)/2; wq=wt/2; tq=(u/(1-u)); wq=wq/(1-u)**2
def Bh(h,k):
    d=h*np.sin(k/2); return np.where(np.abs(d)<1e-13,1.,np.sin(h*k/2)/np.where(np.abs(d)<1e-13,1,d))
def G(m,N,J=4,kap=1.):
    P=3**N; out=[]
    def ones(Q,p,t=None):               # sums over the aliases of one coordinate: without / with the line filter
        l=np.arange(Q)-(Q-1)//2; k=(p[:,None]+2*np.pi*l)/Q; b=Bh(Q,k)**(2*J); f=b*(Q*Bh(Q,k))**2
        if t is None: return b.sum(1),f.sum(1)
        e=np.exp(-t[:,None,None]*Q*Q*4*np.sin(k/2)**2); return (b*e).sum(2),(f*e).sum(2)
    S=[ones(P,wrap(p),tq) for p in m]    # t rescaled by Q^2
    R=[[ones(3**r,wrap(p)) for p in m] for r in range(N)]
    for i in range(4):
        g=np.einsum('t,ta,tb,tc,td->abcd',wq*P*P,*[S[j][1 if j==i else 0] for j in range(4)],optimize=True)/P**4
        for r in range(N): g+=np.einsum('a,b,c,d->abcd',*[R[r][j][1 if j==i else 0] for j in range(4)])/3**(4*r)/kap
        out.append(g)
    return out
def D(M,N):
    r=0
    for s in SH:
        for k,c in ((4,4),(8,-1)):
            m=mesh(M,k,s); q=[4*np.sin(p/2)**2 for p in m]; De=grid(q); g=G(m,N)
            q=[x.reshape([-1 if a==i else 1 for a in range(4)]) for i,x in enumerate(q)]
            e3=De/(g[0]*g[1]*g[2]*g[3])/sum(q[i]/g[i] for i in range(4))   # product of the nonzero eigenvalues of K(p)
            r+=c*(0.5*np.log(De)-0.5*np.log(e3)).sum()
    return r
for M in (4,6,8):
    print('B M=%d'%M,' '.join('N=%d: %.4e'%(N,D(M,N)) for N in ((0,1,2) if M<8 else (0,1))),' Gamma(M)=%.4e'%gam(M),(' Gamma(3M)=%.4e'%gam(3*M)) if M<=6 else '')
# C. Lemma 5.1: sum of squared defects of the six twisted relations; its minimum S gives max defect >= sqrt(S/6)
def qm(a,b): return np.array([a[0]*b[0]-a[1:]@b[1:],*(a[0]*b[1:]+b[0]*a[1:]+np.cross(a[1:],b[1:]))])
def ssq(x,a):
    W=[y/np.linalg.norm(y) for y in x.reshape(4,4)]; r=0
    for i in range(4):
        for j in range(i): r+=((qm(W[i],W[j])-(-1 if (j,i)==(0,1) or (a and (j,i)==(2,3)) else 1)*qm(W[j],W[i]))**2).sum()
    return r
for a in (1,0):
    S=min(minimize(ssq,rng.normal(size=16),args=(a,),method='BFGS').fun for _ in range(40)); print('C a=%d min sum of squares %.4f, so max defect >= %.4f'%(a,S,np.sqrt(S/6)))
# D. 1x1 twisted torus: exact integral against the Gaussian formula with stabiliser factor 1/2
for b in (50.,200.,800.):
    ex=(2/b)*sum((-1)**(j-1)*ive(j,b) for j in range(1,400)); print('D beta=%g exact/Gaussian=%.6f'%(b,ex/(0.5/(2*np.pi**2)*(2*np.pi/b)**1.5)))
# E. 2D block average on a twisted 9x9 torus, L=3: cover reading against raw reading
P=9; L=3
def expq(v): t=np.linalg.norm(v); return np.array([np.cos(t),*(np.sinc(t/np.pi)*v)])
conj=lambda a:a*np.array([1,-1,-1,-1])
I,J_=np.array([0,1.,0,0]),np.array([0,0,1.,0])
eps=0.03; noise=np.array([[[expq(eps*rng.normal(size=3)) for d in range(2)] for y in range(P)] for x in range(P)])
def cov(x,y,d):                          # field on the cover: transition I in direction 0, J_ in direction 1, central commutator
    X,Y=divmod(x,P),divmod(y,P); q=noise[X[1],Y[1],d]
    def pw(u,n):
        r=np.array([1.,0,0,0])
        for _ in range(abs(n)): r=qm(r,u if n>0 else conj(u))
        return r
    om=lambda a,b:qm(pw(I,a//P),pw(J_,b//P))   # frame at site (a,b)
    e=(x+1,y) if d==0 else (x,y+1); return qm(qm(conj(om(x,y)),q),om(*e))
def raw_c(x,y,d): return (-1)**(sum(1 for j in range(0,x) if j%P==0) if (d==1 and y%P==0) else 0)  # dc = z on 0<=x
def tr(path,start,F):
    x,y=start; r=np.array([1.,0,0,0])
    for d,s in path:
        if s>0: r=qm(r,F(x,y,d)); x,y=(x+1,y) if d==0 else (x,y+1)
        else: x,y=(x-1,y) if d==0 else (x,y-1); r=qm(r,conj(F(x,y,d)))
    return r
def Q(X,Y,d,F):
    s=0
    for a in range(-1,2):
        for b in range(-1,2):
            p=[(0,np.sign(a))]*abs(a)+[(1,np.sign(b))]*abs(b); s=s+tr(p+[(d,1)]*L+[(k,-t) for k,t in p[::-1]],(L*X,L*Y),F)
    s=s/9; return np.linalg.norm(s)
c1=min(Q(X,Y,d,cov) for X in range(3,6) for Y in range(3,6) for d in (0,1))
# a periodic field with one plaquette near -1: U = c^-1 U~ in a gauge where it is periodic is emulated by inserting the sign field on the cover
F=lambda x,y,d:raw_c(x,y,d)*cov(x,y,d)
c2=min(Q(X,Y,d,F) for X in range(3,6) for Y in range(3,6) for d in (0,1))
print('E smallest norm of the 3x3 averaged transport: twisted reading %.4f, raw reading (plaquette near -1 inside a patch) %.4f'%(c1,c2))
print('time %.1f s'%(time.time()-T0))
