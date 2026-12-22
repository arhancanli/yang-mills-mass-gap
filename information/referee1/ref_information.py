# Referee 1 of INFORMATION.md: own checks, written without the author's script. Floating point, not proofs.
import numpy as np, itertools, time
from scipy.linalg import eigh, eigvalsh
from scipy.optimize import brentq
from scipy.special import ive
t0=time.time(); rng=np.random.default_rng(20261222); allok=True
def ok(name,c):
    global allok; allok&=bool(c); print(f"  [{'ok' if c else 'FAIL'}] {name}",flush=True)
def bad(name,violated):            # planted wrong statement: a violation must be found
    global allok; allok&=bool(violated); print(f"  [{'caught' if violated else 'MISSED'}] wrong statement: {name}",flush=True)
def bc(P,Q): return np.sqrt(P*Q).sum()
def tv(P,Q): return .5*abs(P-Q).sum()
def kl(P,Q): m=P>1e-300; return (P[m]*np.log(P[m]/Q[m])).sum()
def rpsd(N,kind):
    B=rng.gamma(rng.uniform(.05,2),size=(N,N+3))+1e-9
    if kind==1: B[:N//2,:N//2]*=1e-2; B[N//2:,N//2:]*=1e-2
    if kind==2: B=np.diag(np.r_[1.,rng.uniform(.05,.9,N-1)])+1e-3*rng.random((N,N))
    T=B@B.T; e,U=eigh(T); return T/e[-1],e/e[-1],abs(U[:,-1])
mp=np.linalg.matrix_power

print("1. Theorem 1 and 2 on 600 random positive kernels")
g=dict.fromkeys("a eq b c M1 M2 mono two cond fid".split(),True); v=dict.fromkeys("circ marg best odd".split(),False); rmax=0
for k in range(600):
    N=int(rng.integers(2,12)); T,l,psi=rpsd(N,k%3); h=int(rng.integers(1,5)); n=2*h
    K=mp(T,h); Z=np.trace(mp(T,n)); L=max(np.log(Z),0.); J=K*K/Z; nu=J.sum(1); nn=np.outer(nu,nu)
    H=lambda q:-2*np.log(bc(J,np.outer(q,q)))
    q=rng.dirichlet(np.ones(N)*rng.uniform(.1,3)); g['a']&=H(q)>=L-1e-10; g['eq']&=abs(H(psi**2/(psi@psi))-L)<1e-9
    Hn=H(nu); I=kl(J,nn); b=tv(J,nn); g['b']&=L-1e-10<=Hn<=min(3*L,I)+1e-10; rmax=max(rmax,Hn/L if L>1e-6 else 0)
    g['c']&=1-np.exp(-L/2)-1e-10<=b<=np.sqrt(3*L)+1e-9 and 1-np.exp(-L/2)<=tv(J,np.outer(q,q))+1e-10
    v['circ']|=np.log(np.trace(K))>Hn+1e-6                                    # t at circumference n/2 instead of n
    # Theorem 2(a): identity, M, and laws with prescribed marginal q
    M=np.sqrt(J*np.outer(q,q)); M/=M.sum(); mM=M.sum(1); val=kl(M,np.outer(mM,mM))+kl(M,J)
    g['M1']&=H(mM)-1e-9<=val<=H(q)+1e-9; v['marg']|=abs(mM-q).max()>1e-2
    S=M.copy()
    for _ in range(400): d=np.sqrt(q/S.sum(1)); S=S*np.outer(d,d)              # projection of M on symmetric laws with marginal q
    if abs(S.sum(1)-q).max()<1e-9:
        vS=kl(S,np.outer(q,q))+kl(S,J); g['M2']&=abs(vS-H(q)-2*kl(S,M))<1e-7; v['best']|=vS>H(q)+1e-3
    A=rng.random((N,N))**3; A=A@A.T; s=lambda a:np.trace(A@mp(T,a)); Sa=[L+np.log(s(a)/s(a+n)) for a in range(0,7)]
    g['mono']&=min(Sa)>=L-1e-9 and all(np.diff(Sa)<=1e-9)
    # hermitian, not positive: even n, a
    W=rng.normal(size=(N,N)); W=W+W.T; e=eigvalsh(W); W/=abs(e).max(); Zw=np.trace(mp(W,n)); sw=lambda a:np.trace(A@mp(W,a))
    g['two']&=all(np.log(Zw*sw(a)/sw(a+n))>=np.log(Zw)-1e-9 for a in (0,2,4))
    if N>3 and sw(1)*sw(2)>0: v['odd']|=np.log(Zw*abs(sw(1)/sw(2)))<np.log(Zw)-1e-6
ok("(a) H(q) >= log(1+t), equality at the vacuum",g['a'] and g['eq']); ok("(b) log(1+t) <= H(nu) <= min(3 log(1+t), I)",g['b']); ok("(c) both bounds for beta, first one for any q x q",g['c'])
ok("2(a): H(marg M) <= I(M)+KL(M||J) <= H(q)",g['M1']); ok("2(a): value at a law with marginal q is H(q)+2KL(.||M)",g['M2']); ok("2(b): S_A >= log(1+t), decreasing in a",g['mono']); ok("2(b): hermitian T, even n and a",g['two'])
bad("H(nu) bounds log(1+t(n/2)) (wrong circumference)",v['circ']); bad("M has marginal nu~",v['marg']); bad("some law with marginal nu~ attains H(nu~)",v['best']); bad("(2.1) with odd exponents for hermitian T",v['odd'])
N,tau=200000,1e-6
for tt in (1.,.01):
    N=int(tt/tau); BC=(1+N*tau**1.5)/(1+tt)**1.5; print(f"  T = 1 + {N} equal weak levels in disjoint places: t={tt}, l_2^n={tau}: H(nu)/log(1+t) = {-2*np.log(BC)/np.log(1+tt):.4f}, random maximum {rmax:.3f}")
bad("constant 2.9 in place of 3 in (b)",-2*np.log(BC)/np.log(1+tt)>2.9)
c=(200/199)**2-1; print(f"  beta=1/200: t <= {c:.6f}, 90 t = {90*c:.4f}; exp(0.011)-1 = {np.exp(.011)-1:.6f} < 1/90 = {1/90:.6f}; fidelity >= {(np.exp(-.0055)-np.sqrt(np.exp(.011)-1))/(1-np.sqrt(np.exp(.011)-1)):.5f}")
u=1/90; ch=[]
for _ in range(3): u=brentq(lambda x:(1+x)**2/(1+x*x)-(1+u)**4,0,.999); ch.append(u)
print("  three sides from s = 1/90, best constants:",np.round(ch,5),"then squared:",round(ch[-1]**2,5),"<= 1/90"); ok("the doubling step closes at 1/90",ch[-1]**2<=1/90)
print("  90 t after j doublings from beta=1/200:",[f"{(90*c)**(2**j):.1e}" for j in (0,3,5,7)])

print("2. Coupling statements: which two fields")
g1=g2=True; f1=f2=False
for k in range(300):
    N=int(rng.integers(2,9)); T,l,psi=rpsd(N,k%3); h=int(rng.integers(1,4)); K=mp(T,h); J=K*K; J/=J.sum(); nu=J.sum(1); P=J/nu[:,None]
    b=tv(J,np.outer(nu,nu)); D=.5*abs(P[:,None,:]-P[None,:,:]).sum(2); E=nu@D@nu; g1&=b-1e-12<=E<=2*b+1e-12
    pv=psi**2/(psi@psi); Jv=np.outer(psi,psi)*K; Jv/=Jv.sum(); Pv=Jv/Jv.sum(1)[:,None]; Ev=pv@(.5*abs(Pv[:,None,:]-Pv[None,:,:]).sum(2))@pv
    f2|=Ev<1-np.trace(mp(T,2*h))**-.5-1e-6
ok("bridges of the torus from independent x, x': beta <= E TV(P_x,P_x') <= 2 beta",g1)
r=.4; Pj=np.zeros((2,2,2))                                                    # U_0, U'_0 independent signs, common end point Y
for a,b_,y in itertools.product((0,1),repeat=3): Pj[a,b_,y]=.25*.5*(1+(2*y-1)*r*((2*a-1)+(2*b_-1)))
Jx=Pj.sum(1); Jy=Pj.sum(0); be=tv(Jx,np.outer(Jx.sum(1),Jx.sum(0)))
print(f"  signs, correlation {r}: both pairs have law J ({abs(Jx-Jy).max():.0e}), slices 0 independent, P(ends differ) = 0, beta = {be:.3f}, J=K^2/Z with K>=0")
bad("any coupling of two torus fields with independent slices 0 bounds beta",be>.1)
bad("a coupling of two VACUUM chains bounds the torus test (1-(1+t)^-1/2 <= P(differ))",f2)

print("3. Theorem 4 on a ring of 8 slices with 4 blocks")
def ring(T,B,h=4):      # fine states x_0..x_7, block Y_j = kernel B[y | x_{2j},x_{2j+1}], returns P(x0,x4,Y0,Y1,Y2,Y3)
    # segment: from x_{2j} to x_{2j+2} with label y
    Q=np.einsum('ab,yab,bc->yac',T,B,T); P=np.einsum('yab,zbc,ucd,vda->acyzuv',Q,Q,Q,Q); return P/P.sum()
gA=True; vA=False
def theorem4(T,B):
    P=ring(T,B); N=T.shape[0]; ny=B.shape[0]; L=np.log(np.trace(mp(T,8)))-8*np.log(eigvalsh(T)[-1])
    Y=P.sum((0,1)); J0=P.sum((0,1,3,5)); n0=J0.sum(1); b0=tv(J0,np.outer(n0,J0.sum(0)))
    G=P.sum((1,3,4,5)); G=G/G.sum(0); G2=P.sum((0,2,3,5)); G2=G2/G2.sum(0)
    eps=.5*abs(P-np.einsum('ay,cu,yzuv->acyzuv',G,G2,Y)).sum(); return L,b0,eps
for k in range(200):
    N=int(rng.integers(2,5)); T,l,psi=rpsd(N,k%3); B=rng.gamma(.3,size=(2,N,N))+1e-6; B/=B.sum(0); L,b0,eps=theorem4(T,B)
    if b0+eps<1: gA&=L<=-2*np.log(1-b0-eps)+1e-10
ok("(a) log(1+t) <= -2 log(1 - beta_0 - eps), eps computed exactly",gA)
Ta=np.array([[1,.97],[.97,1]]); Tb=np.array([[1,.02],[.02,1]]); T=np.kron(Ta,Tb); B=np.zeros((2,4,4))
for a in range(4):
    for b_ in range(4): B[a//2,a,b_]=1.                                        # block sees the first spin only
L,b0,eps=theorem4(T,B); print(f"  block map blind to a nearly ordered spin: log(1+t) = {L:.3f}, -2 log(1-beta_0) = {-2*np.log(1-b0):.2e}, eps = {eps:.3f}"); bad("(a) without eps",L>-2*np.log(1-b0))
gb=True; vb=False
for k in range(200):
    N=int(rng.integers(2,5)); T,l,psi=rpsd(N,k%3); 
    if k%2: T=(1-(d:=rng.uniform(.6,.97)))*0+np.outer(psi,psi)/(psi@psi)*d+(1-d)*T; T/=eigvalsh(T)[-1]
    l=eigvalsh(T); l=l/l[-1]; S=mp(T,2); gap=int(rng.integers(1,3)); Kg=mp(T,gap)            # slabs of 2 steps (h=1), circumference 4+2gap
    P=np.einsum('ab,bc,cd,da->abcd',S,Kg,S,Kg); P/=P.sum(); p1=P.sum((2,3)); p2=P.sum((0,1)); be=tv(P,np.einsum('ab,cd->abcd',p1,p2))
    tau=(l[:-1]**(2*gap)).sum(); tauR=(l[:-1]**(4+2*gap)).sum(); gb&=be<=3*(np.sqrt(tau)+tau)+1e-10; vb|=be>3*(np.sqrt(tauR)+tauR)+1e-9
ok("(b) beta_0 <= 3 (sqrt tau + tau), tau at circumference R - 4h",gb); bad("(b) with t at circumference R itself",vb)

print("4. Continuum limit of log(1+t): free scalar on R x (2R)^3, M R = 2, and 2D SU(2) at fixed area")
def om(e): return 2*np.arcsinh(np.sqrt(e)/2)
def lat3(w): e=2-2*np.cos(2*np.pi*np.arange(w)/w); return (e[:,None,None]+e[None,:,None]+e[None,None,:]).ravel()
def gs(n,j=1): o=om(lat3(2*n)+(2./n)**2); return -np.log1p(-np.exp(-j*n*o)).sum()
seq=[gs(n) for n in (4,8,16,32)]; J_=(2,3,5,9); cj=[gs(32)-gs(32,j)/j for j in J_]; print("  g_N =",np.round(seq,5)," c_j at n=32:",np.round(cj,5))
ok("differences fall by about 4 per halving of a",3<(seq[1]-seq[2])/(seq[2]-seq[3])<5.5); ok("(1-1/j) Theta <= c_j <= Theta",all((1-1/j)*seq[-1]<=c<=seq[-1] for j,c in zip(J_,cj))); bad("Theta = -(1/2) log rho(2)",abs(cj[0]-seq[-1])>1e-3)

print("5. Cases that must fail, and cases that must pass")
for n in (8,16,32): o=om(lat3(2*n)[1:]); print(f"  photons n={n}: log(1+t) = {-2*np.log1p(-np.exp(-n*o)).sum():.4f}; ",end="")
m=np.arange(-12,13); r2=(m[:,None,None]**2+m[None,:,None]**2+m[None,None,:]**2).ravel(); r_=np.sqrt(r2[r2>0]); ph=-2*np.log1p(-np.exp(-np.pi*r_)).sum(); gl=-6*np.log1p(-np.exp(-np.pi*r_/2)).sum()
print(f"continuum {ph:.4f}\n  gluons (6 states) at R/2, continuum: {gl:.2f}; kappa^2 = exp(-pi) = {np.exp(-np.pi):.4f}; pressure 6 pi^2/90 = {6*np.pi**2/90:.3f}; 8/0.011 = {8/.011:.0f}")
ok("photons above 1/90",ph>.9)
def ising(K,w):
    s=1-2*((np.arange(2**w)[:,None]>>np.arange(w))&1); e=(s*np.roll(s,1,1)).sum(1); d=np.exp(K*e/2); E=np.ones((1,1))
    for _ in range(w): E=np.kron(E,np.array([[np.exp(K),np.exp(-K)],[np.exp(-K),np.exp(K)]]))
    return d[:,None]*E*d[None,:],e
Kc=np.log(1+2**.5)/2; vals=[]
for n in (2,3,4,5): e=eigvalsh(ising(Kc,2*n)[0]); vals.append(np.log(((e/e[-1])**n).sum()))
q=np.exp(-np.pi); k=np.arange(1,60); eta=q**(1/24)*np.prod(1-q**k); th3=1+2*(q**(k**2/2)).sum(); th4=1+2*((-1.)**k*q**(k**2/2)).sum(); th2=2*(q**((k-.5)**2/2)).sum()
cft=np.log((th2+th3+th4)/(2*eta))-np.pi*.5/12; print("  critical Ising n x 2n, n=2..5:",np.round(vals,4),f"conformal limit {cft:.4f}"); ok("limit 0.5816",abs(cft-.5816)<2e-4 and vals[-1]>.5)
ph_=np.linspace(-np.pi,np.pi,4001); wt=np.ones(4001); wt[[0,-1]]=.5
for b in (.5,8.):
    c=np.array([(wt*np.exp(b*(np.cos(ph_)-1))*np.cos((j+.5)*ph_)).sum() for j in range(40)]); l=np.r_[c,c]/abs(c).max(); print(f"  2D U(1), theta=pi, b={b}: negative eigenvalues {bool((c<-1e-9).any())}, log(1+t) at n=2,4: {[round(float(np.log((l**(2*n*n)).sum())),4) for n in (2,4)]} >= log 2")
    ok("theta = pi fails the test",(l**32).sum()>=2-1e-9)
x,wx=np.polynomial.legendre.leggauss(14); th=np.pi*(x+1)/2; mu=2/np.pi*np.sin(th)**2*np.pi/2*wx; b=12.; j=np.arange(1,60); uu=ive(j,b)/ive(1,b); ch=np.sin(np.outer(j,th))/np.sin(th); Kt=(ch*(uu**4)[:,None]).T@ch
from scipy.sparse.linalg import LinearOperator,eigsh
D=np.sqrt(mu); Ks=D[:,None]*Kt*D[None,:]; Vv=np.einsum('ab,bc,cd,da->abcd',*(4*[np.maximum(Kt,0)]))**.5
def ap(v):
    v=Vv*v.reshape(4*(14,))
    for ax in range(4): v=np.moveaxis(np.tensordot(Ks,v,(1,ax)),0,ax)
    return (Vv*v).ravel()
w2=eigsh(LinearOperator((14**4,14**4),matvec=ap,dtype=float),k=2,return_eigenvectors=False); r=min(w2)/max(w2); print(f"  patterned action, one tube, b=12, direction 1, n=2 on width 4: l_2 = {r:.4f}, t >= {r*r:.3f}"); ok("patterned action fails in direction 1",r*r>.19)
for nm,s2 in (("SU2",lambda b:ive(np.arange(2,300),b)/ive(1,b)),("U1",lambda b:np.repeat(ive(np.arange(1,300),b)/ive(0,b),2))):
    print(f"  2D {nm}: passes at n = "+", ".join(f"{n/np.sqrt(brentq(lambda b:(s2(b)**(2*n*n)).sum()-1/90,.05,9000)):.3f}" for n in (8,16,32))+" sqrt b")
def scal(n): return np.sqrt(brentq(lambda M2:np.exp(-np.log1p(-np.exp(-n*om(lat3(2*n)+M2))).sum())-1-1/90,1e-5,20.))*n
print(f"  4D scalar passes at n M = {scal(16):.3f}, {scal(32):.3f}")
print("  spectral gap against the test: t = N l_2^n with N = 10^4, l_2^n = 10^-4 gives t = 1"); bad("l_2^n <= 1/90 implies t <= 1/90",1e4*1e-4>1/90)

print("6. Theorem 6 in the 2D Ising model, n x 2n: slope = energy on the torus minus energy on the cylinder")
def gF(K,n): e=eigvalsh(ising(K,2*n)[0]); return np.log(((e/e[-1])**n).sum())
def En(K,n):
    T,e=ising(K,2*n); l,U=eigh(T); p=(l/l[-1])**(n); p/=p.sum(); d=1e-5; f=lambda KK:eigvalsh(ising(KK,2*n)[0])
    sp=e@(U**2@p); sv=e@U[:,-1]**2                                            # space-like bonds per layer
    w=2*n; s=1-2*((np.arange(2**w)[:,None]>>np.arange(w))&1); fl=np.arange(2**w)^1; # time-like bond at one site through its operator
    c=np.exp(2*K); F=np.sqrt(np.exp(-K*e)); 
    A=np.array([[np.exp(K),-np.exp(-K)],[-np.exp(-K),np.exp(K)]]); O=np.ones((1,1))
    for q in range(w): O=np.kron(O,A if q==w-1 else np.array([[np.exp(K),np.exp(-K)],[np.exp(-K),np.exp(K)]]))
    d_=np.exp(K*e/2); O=d_[:,None]*O*d_[None,:]; di=np.einsum('ai,ab,bi->i',U,O,U,optimize=True)/l
    tp=w*(di@p); tvv=w*di[-1]; return n*(sp-sv),n*(tp-tvv)
for K,n in ((.3,4),(Kc,4)):
    d=1e-4; num=(gF(K+d,n)-gF(K-d,n))/(2*d); a,b_=En(K,n); print(f"  K={K:.4f} n={n}: numerical {num:.6f}, space {a:.6f} + time {b_:.6f} = {a+b_:.6f}"); ok("formula",abs(num-a-b_)<1e-5); bad("time-like terms alone",abs(num-b_)>1e-3)
print(f"7. Exponents: 3 pi^2/11 = {3*np.pi**2/11:.4f}, times 3/2 = {4.5*np.pi**2/11:.4f}; plaquettes on n x (2n)^3 = 6*8 n^4 = 48 n^4")
print(f"RESULT all_ok={allok} time={time.time()-t0:.1f}s")
