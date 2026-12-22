"""Checks for GROUPS.md. Floating point, one process, no proofs.
S1  2D SU(N) heat-kernel theory on the torus: box number P_N(A)=2 log Z(A)-log Z(2A), N=2..12 and N=infinity.
S2  the same from Lemoine's Casimir bound: a bound on h_N uniform in N.
S3  2D O(N) model at N=infinity on n x 2n lattices: lim P_N/N is positive at every size.
S4  the inequality p(1;4) <= 4 h(1;2) in a 4D free massive field (must hold), and constant 3 (must fail somewhere).
S5  groups: components of flat connections on T^3 against h^vee, weak-coupling exponent, G2 rank-zero component.
S6  the action ((1+s)/2)^P as Wilson action of the representation (2*1+V)^{tensor P}.
S7  one-site SU(3) and SU(2): beta<S> for the weak-coupling exponent.
S8  SU(N) at theta=pi, twist m=1: pairs e <-> 1-e, fixed point iff N odd.
"""
import numpy as np, math, itertools, sys, time
t0=time.time()
print("S1 2D SU(N): P_N at T with q=exp(-T/2); c2 normalised so that c2(fund)=1-1/N^2")
def weightsSU(N,cmax):
    """all highest weights (l1>=..>=l_{N-1}>=0) with c2<=cmax, by depth first on Dynkin labels"""
    # c2 = (1/N) <l,l+2rho>; inverse Cartan matrix
    r=N-1; Ainv=np.array([[min(i,j)*(N-max(i,j))/N for j in range(1,N)] for i in range(1,N)])
    res=[]
    def rec(i,a):
        v=np.array(a+[0]*(r-len(a)),float); c=(v@Ainv@v+2*(v@Ainv).sum())/N
        if c>cmax: return
        if i==r: res.append(c); return
        x=0
        while True:
            v[i]=x; c=(v@Ainv@v+2*(v@Ainv).sum())/N
            if c>cmax: break
            rec(i+1,a+[x]); x+=1
    rec(0,[]); return np.array(res)
Ts=np.array([1.,2.,3.,4.,5.,6.,8.])
def phi(q): return np.prod([1-q**m for m in range(1,400)],axis=0)
tab={}
for N,cm in [(2,60),(3,50),(4,34),(5,26),(6,21),(8,14.5),(10,11.5)]:
    c=weightsSU(N,cm); Z=lambda T:np.exp(-T*c/2).sum()
    P=[2*math.log(Z(T))-math.log(Z(2*T)) for T in Ts]; tab[N]=P
    print("  N=%2d weights %6d cut e^{-T c/2} at T=1: %.1e  P:"%(N,len(c),math.exp(-cm/2))," ".join("%.4f"%x for x in P))
Zi=lambda T:1/phi(np.exp(-T/2))**2
print("  N=oo                                          P:"," ".join("%.4f"%(2*math.log(Zi(T))-math.log(Zi(2*T))) for T in Ts))
def cross(Pf,lo=0.5,hi=30):
    for _ in range(80):
        m=(lo+hi)/2
        if Pf(m)>0.2306: lo=m
        else: hi=m
    return lo
print("  smallest area T with P <= 0.2306 (2D threshold of TARGET):",
  {N:round(cross(lambda T,c=weightsSU(N,18 if N<8 else 12):2*math.log(np.exp(-T*c/2).sum())-math.log(np.exp(-T*c).sum())),3) for N in (2,3,4,6,8)},
  "oo:",round(cross(lambda T:2*math.log(Zi(T))-math.log(Zi(2*T))),3))
print("S2 uniform bound: c2 >= k/2, k=|alpha|+|beta| gives h_N(T) <= -2 log phi(e^{-T/4}) :",
  " ".join("T=%g:%.4f"%(T,-2*math.log(float(phi(math.exp(-T/4))))) for T in (6,8,12,16,20)))
print("S3 2D O(N), N=oo, weight exp(N*bb*sum s.s'): p0(n)=2 f(n,2n)-f(2n,2n), F=N f")
def ph(n,m):
    k=2-2*np.cos(2*np.pi*np.arange(n)/n); l=2-2*np.cos(2*np.pi*np.arange(m)/m); return (k[:,None]+l[None,:]).ravel()
def fbox(n,m,bb):
    e=ph(n,m); V=n*m
    lo,hi=1e-14,1e6
    for _ in range(300):
        mu=math.sqrt(lo*hi); g=(1/(e+mu)).sum()/V
        if g>bb: lo=mu
        else: hi=mu
    return 0.5*bb*mu*V-0.5*np.log(e+mu).sum(), mu     # constants proportional to V dropped
for bb in (0.3,0.5):
    m=math.sqrt(fbox(512,512,bb)[1]); s=[]
    for n in (4,8,16,32,64,128):
        p=2*fbox(n,2*n,bb)[0]-fbox(2*n,2*n,bb)[0]; s.append("n=%d mn=%.2f p0=%.3e"%(n,m*n,p))
    print("  bb=%.1f m=%.4f :"%(bb,m),"; ".join(s))
print("S4 h(1;4,w')<=4h(1;2,w')")
def hfree(a,w,M):
    ks=[2*np.pi*np.arange(-12,13)/x for x in w]
    E=np.sqrt(M*M+sum(np.meshgrid(*[k**2 for k in ks],indexing='ij'))).ravel()
    return -np.log1p(-np.exp(-a*E)).sum()
worst=[0,0]
for M in (0.05,0.5,1,2,4,6,8):
    for w in ((2,2),(4,2),(4,4)):
        h2=hfree(1,(2,)+w,M); h4=hfree(1,(4,)+w,M); p4=2*h4-hfree(2,(4,)+w,M)
        worst=[max(worst[0],h4/h2),max(worst[1],p4/h2)]
print("  4D free scalar: largest h(1;4)/h(1;2) = %.4f, largest p(1;4)/h(1;2) = %.4f (<=4 required; constant 3 in place of 4 is violated: %s)"%(worst[0],worst[1],worst[1]>3))
print("S5 groups")
# components of commuting triples on T^3: (order k, number phi(k), rank) from Borel-Friedman-Morgan / Witten (from memory), test sum (rank+1)=h^vee
G={"SU(2)":(3,1,2,2,[(1,1,1)]),"SU(3)":(8,2,3,3,[(1,1,2)]),"Sp(2)":(10,2,3,2,[(1,1,2)]),"G2":(14,2,4,1,[(1,1,2),(2,1,0)]),"Spin(7)":(21,3,5,2,[(1,1,3),(2,1,0)]),
 "F4":(52,4,9,1,[(1,1,4),(2,1,1),(3,2,0)]),"E6":(78,6,12,3,[(1,1,6),(2,1,2),(3,2,0)]),"E7":(133,7,18,2,[(1,1,7),(2,1,3),(3,2,1),(4,2,0)]),
 "E8":(248,8,30,1,[(1,1,8),(2,1,4),(3,2,2),(4,2,1),(5,4,0),(6,2,0)])}
for g,(d,r,h,z,c) in G.items():
    print("  %-8s dim %3d rank %d h^v %2d |centre| %d  components %2d  sum(rank+1)=%2d %s  coefficient of log(beta) in P: max(dim/2,3r/2)=%.1f"%(g,d,r,h,z,sum(x[1] for x in c),sum(x[1]*(x[2]+1) for x in c),"ok" if sum(x[1]*(x[2]+1) for x in c)==h else "MISMATCH",max(d/2,1.5*r)))
R=60; n=np.arange(-R,R+1); s=0.;sev=0.
X=np.add.outer(np.add.outer(n**2,n**2),n**2).astype(float); X[R,R,R]=np.inf; S1=(1/X**2).sum()+4*np.pi/R*0.0
n2=n%2==0; Xe=X[np.ix_(n2,n2,n2)]; S2=(1/Xe**2).sum()
S1+=4*np.pi/(R+.5)*0.8   # crude cube tail
S2+=4*np.pi/(R+.5)*0.8/8
one=lambda S:S/(2*np.pi**2)   # -E L for one massless real scalar
dE=14*2*(one(S1)-(8*one(S2)-one(S1))/7)
print("  sum 1/n^4 = %.2f (16.53); G2 rank-zero triple (Z2^3, 14=7*2): one-loop energy above the trivial component, times side = %.1f"%(float(S1),float(dE)))
print("S6 (2+chi)^P: coefficients of chi_j are nonnegative integers and sum d_j m_j = 4^P")
for P in (1,3,8,20):
    # characters of SU(2) as Laurent polynomials in t: chi_{1/2}=t+1/t
    v={0:1}
    for _ in range(P):
        w={}
        for k,c in v.items():
            for dk,m in ((0,2),(1,1),(-1,1)): w[k+dk]=w.get(k+dk,0)+m*c
        v=w
    mult={k:v.get(k,0)-v.get(k+2,0) for k in range(0,P+1)}
    print("  P=%d min mult %d  dimension %d = 4^P: %s  odd (faithful) part present: %s"%(P,min(mult.values()),sum((k+1)*m for k,m in mult.items()),sum((k+1)*m for k,m in mult.items())==4**P,mult.get(1,0)>0))
print("S7 one site, four matrices: beta<S>, S=sum_p (1-Re tr U_p/N); prediction 3 dim/2 - dim/2 = dim if dim>3r (points), 3 dim/2 - 3r/2 if only generic flat fields count")
rng=np.random.default_rng(1)
def su(N,eps,M):
    A=rng.normal(size=(M,N,N))+1j*rng.normal(size=(M,N,N)); H=(A+A.conj().transpose(0,2,1))/2
    H-=np.trace(H,axis1=1,axis2=2).real[:,None,None]*np.eye(N)/N
    w,V=np.linalg.eigh(eps*H); return (V*np.exp(1j*w)[:,None,:])@V.conj().transpose(0,2,1)
def act(U,mu,X,N):
    s=0
    for nu in range(4):
        if nu!=mu:
            Y=U[nu]; s=s+1-np.einsum('mij,mji->m',X@Y,(Y@X).conj().transpose(0,2,1)).real/N
    return s
for N,betas in ((2,(1e2,1e4)),(3,(1e2,1e3,1e4))):
    for be in betas:
        M=400; U=[np.tile(np.eye(N,dtype=complex),(M,1,1)) for _ in range(4)]; eps=0.8*be**-0.25; tot=[];S_=700
        for sw in range(S_):
            acc=0
            for mu in range(4):
                for f in (1.0,0.35):
                    X=su(N,eps*f,M)@U[mu]; dS=act(U,mu,X,N)-act(U,mu,U[mu],N)
                    ok=rng.random(M)<np.exp(-be*np.clip(dS,-1e3/be,None)); U[mu]=np.where(ok[:,None,None],X,U[mu]); acc+=ok.mean()/8
            if sw>=S_//2: tot.append(be*sum(act(U,m,U[m],N).mean() for m in range(4))/2)
        d=N*N-1; tot=np.array(tot); err=tot.reshape(5,-1).mean(1).std()/2
        print("  SU(%d) beta=%.0e acc %.2f beta<S>=%.3f(%.3f)  dim/2 rule: %.1f, generic flat (3r/2): %.1f"%(N,be,acc,tot.mean(),err,1.5*d-d/2,1.5*d-1.5*(N-1)))
print("S8 theta=pi, SU(N), twist 1: some e with 2e=1 mod N:",{N:any((2*e-1)%N==0 for e in range(N)) for N in range(2,10)})
print("time %.0f s"%(time.time()-t0))
