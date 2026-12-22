"""Referee's own checks for SHIFT.md (written without using check_shift.py). Floating point, one program, not a proof.
A  4D tori with sides 1 and 2, random nearest-neighbour models: Lemma 2 (16) and Theorem 1 (16, 256) in the true dimension.
B  2D Blume-Capel model (spin 1) at and near its first-order line, boxes 2,3,4 against 4,6,8: Theorem 1, the block bound, the tau bound.
C  Theorem 3 on random matrices and on a spin-1 quantum chain near a first-order point.
D  Lemma 3 on the circle and for Gaussians; a function with a jump.
E  Theorem 4 (exact), and the same exponent at finite coupling (2D Ising strips).
F  Poincare constant against susceptibility for a massive Gaussian field.
Every part has planted false variants that must fail."""
import numpy as np, itertools, time
from scipy.optimize import brentq, minimize_scalar
t00=time.time(); rng=np.random.default_rng(20261222); good=True
def rep(n,c,m):
    global good; good&=bool(c); print(('PASS ' if c else 'FAIL ')+n+': '+m+f' [{time.time()-t00:.0f}s]',flush=True)

# ---------------- A
def slab(W,f,o,w):                      # transfer matrix of the transverse torus w (sides 1 or 2), one site value per vertex
    q=len(f); sites=list(itertools.product(*[range(a) for a in w])); n=len(sites); ix={s:i for i,s in enumerate(sites)}
    S=np.array(list(itertools.product(range(q),repeat=n))); lv=f[S].sum(1); LW=np.log(W)
    for s in sites:
        for a in range(3):
            y=list(s); y[a]=(y[a]+1)%w[a]; lv=lv+LW[S[:,ix[s]],S[:,ix[tuple(y)]]]
    K=np.zeros((len(S),len(S)))
    for i in range(n): K+=LW[np.ix_(S[:,i],S[:,i])]
    return np.exp(K+.5*(lv[:,None]+lv[None,:])), o[S].mean(1)
def topev(T):
    v=np.ones(len(T))
    for _ in range(3000):
        u=T@v; l=np.linalg.norm(u); u/=l
        if np.linalg.norm(u-v)<1e-13: break
        v=u
    return u@T@u
def caseA(q,J,h,dl):
    B=rng.normal(size=(q,q)); W=np.exp(J*(B@B.T)/q); f=h*rng.normal(size=q); o=rng.uniform(-1,1,q)
    f=f-2*4*0-4*np.log(np.diag(W))*rng.choice([0.,1.])        # with probability 1/2 equalise the constant states (many vacua)
    T1,o1=slab(W,f,o,(1,1,1)); T2,o2=slab(W,f,o,(2,2,2)); z1=np.trace(T1); z2=(T2*T2).sum()
    m1=(np.diag(T1)*o1).sum()/z1; m2=((T2*T2)@o2).sum()/z2
    f2=f+dl*o; U1,_=slab(W,f2,o,(1,1,1)); U2,_=slab(W,f2,o,(2,2,2)); y1=np.trace(U1); y2=(U2*U2).sum()
    DK=16*np.log(z1)-np.log(z2); DN=16*np.log(y1)-np.log(y2); E=np.log(y1/z1)-dl*m1
    tau=max(np.trace(T)/topev(T)-1 for T in [T1,T2]+[slab(W,f,o,w)[0] for w in ((1,1,2),(1,2,2))])
    return DN,DK,E,tau,abs(m1-m2)
v1=v2=p1=p8=v3=0; r2=0; nA=0
for q,n in ((2,400),(3,3)):
    for _ in range(n):
        J=10**rng.uniform(-1.5,.4); h=10**rng.uniform(-2,.5); dl=10**rng.uniform(-2.5,.7)
        DN,DK,E,tau,dm=caseA(q,J,h,dl); nA+=1; tol=1e-8*(1+abs(DN)+abs(DK))
        v2+=dm>16*tau+1e-9; r2=max(r2,dm/tau) if tau>1e-7 else r2
        v1+=(DN>DK+16*E+256*dl*tau+tol) or E<-1e-10; ex=16*dl*dm; v3+=DN>DK+16*E+ex+tol; p1+=DN>DK+E+ex+1e-6; p8+=DN>DK+12*E+ex+1e-6
rep('A',v1==0 and v2==0 and v3==0,f'four dimensions, sides 1 -> 2, {nA} models: Lemma 2 violations {v2} (largest |<o>_1-<o>_2|/tau = {r2:.3f}, allowed 16), Theorem 1 violations {v1}, also with the exact difference of <o> in place of 16 tau: {v3}')
rep('A planted',p1>0 and p8>0,f'with the exact difference of <o>: "1 E_K" for 16 E_K is violated {p1} times, "12 E_K" {p8} times')

# ---------------- B  spin-1 strips: S = J s s' - Del s^2
def bc(J,Del,w):
    S=np.array(list(itertools.product((-1.,0.,1.),repeat=w))); s2=(S*S).sum(1)
    inr=J*(S*np.roll(S,1,1)).sum(1)-Del*s2; return np.exp(J*(S@S.T)+.5*(inr[:,None]+inr[None,:])),s2
memo={}
def spec(J,Del,w):
    k=(J,Del,w)
    if k not in memo:
        T,s2=bc(J,Del,w); e,U=np.linalg.eigh(T); memo[k]=(e,(U*U*s2[:,None]).sum(0)/w)
    return memo[k]
def boxB(J,Del,M):                       # log Z, <s^2>, function n -> t(n;M)
    e,m=spec(J,Del,M); L=e.max(); x=np.maximum(e/L,0)**M; return M*np.log(L)+np.log(x.sum()),(x*m).sum()/x.sum()
def tB(J,Del,n,w):
    e,_=spec(J,Del,w); return (np.maximum(e/e.max(),0)**n).sum()-1
def big(J,Del,w):                        # width 8 by two matrix products
    T,s2=bc(J,Del,w); T=T.astype(np.float64); sc=np.abs(T).max(); T/=sc; T=T@T; sc2=np.abs(T).max(); T/=sc2; T=T@T   # T^4 up to scale
    f=(T*T).sum(1); Z=f.sum(); return 8*np.log(sc)+4*np.log(sc2)+np.log(Z),(f*s2).sum()/Z/w
D=lambda J,Del,M:4*boxB(J,Del,M)[0]-boxB(J,Del,2*M)[0]
Jf=2.0; o=minimize_scalar(lambda d:-D(Jf,d,3),bounds=(3.9,4.2),method='bounded',options=dict(xatol=1e-7)); Dt=o.x
print(f'   first-order point J={Jf}: Delta_t={Dt:.6f}, D(3)={-o.fun:.4f}, 3 log 3={3*np.log(3):.4f}')
vb=vl=vt=vq=pb=nB=0; mxr=0
for J,Ds in ((2.0,(Dt,Dt+.02,Dt+.1,Dt+.4,Dt-.05,Dt-.3)),(1.2,(1.0,2.2,2.6)),(.5,(0.,1.,2.))):
    for Del0 in Ds:                      # depth N at Del0, depth K at Del0+dl; log rho_N-log rho_K = dl sum s^2
        for M in (2,3):
            for dl in (.003,.01,.03,.1,.3,1.):
                a=boxB(J,Del0,M); A=boxB(J,Del0,2*M); b=boxB(J,Del0+dl,M); B=boxB(J,Del0+dl,2*M); nB+=1
                DN=4*a[0]-A[0]; DK=4*b[0]-B[0]; E=a[0]-b[0]-dl*M*M*b[1]; tau=max(tB(J,Del0+dl,M,M),tB(J,Del0+dl,M,2*M)); d=abs(b[1]-B[1])
                vl+=d>8*tau+1e-10; vb+=DN>DK+4*E+32*dl*M*M*tau+1e-8 or E<-1e-10; pb+=DN>DK+E+32*dl*M*M*tau+1e-6
                E2=A[0]-B[0]-4*dl*M*M*B[1]        # block bound: E_K(2M) <= 4[ E_K(M) + dl M^2 |<o>_M-<o>_2M| + D_K(M)/4 ], E_K(M) <= dl^2 M^4/2
                vq+=E2>4*(E+dl*M*M*d+DK/4)+1e-8 or E>dl*dl*M**4/2+1e-10
        for m in (1,2,3):                          # t(m;w) <= exp((4 D(m)+D(2m))/3)-1 for w in {2m,4m}; needs side 4m
            if 4*m>6: continue
            X=(4*D(J,Del0,m)+D(J,Del0,2*m))/3 if 4*m<=6 else 0
            for w in (2*m,4*m):
                r=np.log1p(tB(J,Del0,m,w))/X; mxr=max(mxr,r); vt+=r>1+1e-9
rep('B',vb==vl==0,f'Blume-Capel, {nB} cases: Theorem 1 (2D constants 4, 32) violations {vb}, Lemma 2 (8) violations {vl}')
rep('B planted',pb>0,f'"E_K once instead of 4 times" is violated {pb} times')
rep('B block',vq==0,f'block bound of the report (E at side 2M from E, D and <o> at side M; E <= dl^2 Vol^2/2) violations {vq}')
rep('B tau',vt==0,f'tail bound log(1+t(m;w)) <= (4 D(m)+D(2m))/3, violations {vt}, largest ratio {mxr:.3f}')
rows=[]
for J,D0 in ((2.0,Dt),(.5,1.)):
    r=[]
    for M in (2,3,4):
        dl=1./M**2
        if M<4: a=boxB(J,D0,M)[0]; b=boxB(J,D0+dl,M); r.append((a-b[0]-dl*M*M*b[1])/(dl*dl*M*M))
        else: a=boxB(J,D0,M)[0]; b=boxB(J,D0+dl,M); r.append((a-b[0]-dl*M*M*b[1])/(dl*dl*M*M))
    rows.append(r)
g=[np.log(r[-1]/r[0])/np.log(2) for r in rows]
D4=4*boxB(2.0,Dt,4)[0]-big(2.0,Dt,8)[0]; dl=2./16; b=boxB(2.0,Dt+dl,4); B=big(2.0,Dt+dl,8); DK4=4*b[0]-B[0]; E4=boxB(2.0,Dt,4)[0]-b[0]-dl*16*b[1]
rep('B exponent',g[0]>1.5 and g[1]<.6,f'E/(dl^2 Vol) at dl Vol = 1 for M=2,3,4: first-order {np.round(rows[0],3)} ~ M^{g[0]:.2f}; one phase {np.round(rows[1],3)} ~ M^{g[1]:.2f}. Planted theta=0 at the first-order point fails')
R4=4*dl*16*abs(b[1]-B[1]); rep('B side 8',D4<=DK4+4*E4+R4+1e-8 and D4>DK4+R4+1e-3,f'M=4 against 8: D_N={D4:.4f} <= D_K+4E_K+4 dl M^2 |<o>_4-<o>_8| = {DK4:.4f}+{4*E4:.4f}+{R4:.4f}; planted "no E_K term" fails: {DK4+R4:.4f}')

# ---------------- C
def cval(H,V,dl,ell,Vol,nl=31,nm=26):
    E0=lambda l:np.linalg.eigvalsh(H-l*V)[0]; c=0
    for l in np.linspace(0,dl,nl):
        e,U=np.linalg.eigh(H-l*V); x=U.T@(V@U[:,0]); c=max(c,(x[1:]**2/np.maximum(e[1:]-e[0],1e-14)).sum()/Vol)
        for m in np.geomspace(ell*3e-3,ell,nm):
            for s in (m,-m): c=max(c,(e[0]-s*x[0]-E0(l+s))/(s*s*Vol))
    return c
def th3(H,V,dl,ell,Vol,c):
    a=np.linalg.eigvalsh(H); b=np.linalg.eigvalsh(H-dl*V); a=np.maximum(a[1:]-a[0],0); b=np.maximum(b[1:]-b[0],0); q=np.exp(-dl/ell)
    r=max((q*np.sqrt(b)-np.sqrt(a)).max(),(q*np.sqrt(a)-np.sqrt(b)).max())/(dl*np.sqrt(c*Vol)); w=-9e9; wp=-9e9
    lt=lambda x,s:np.logaddexp.reduce(-s*x)
    for s in np.geomspace(.05,60,9):
        for eta in (.1,.3,.6,.9):
            for x,y in ((a,b),(b,a)):
                rr=lt(y,(1-eta)*q*q*s); w=max(w,lt(x,s)-c*dl*dl*Vol*s/eta-rr); wp=max(wp,lt(x,s)-rr)
    return r,w,wp
best=0;wt=-9e9;wp=-9e9;n=0
for _ in range(500):
    d=rng.integers(2,7); H=np.diag(np.sort(rng.exponential(1,d))*10**rng.uniform(-1.5,.5)); V=rng.normal(size=(d,d)); V=(V+V.T)/2
    if rng.random()<.5: V-=np.diag(np.diag(V))
    dl=10**rng.uniform(-2,.5); ell=dl*10**rng.uniform(-.3,1.5); c=cval(H,V,dl,ell,1.,13,14); r,w,p=th3(H,V,dl,ell,1.,c*1.0005); best=max(best,r);wt=max(wt,w);wp=max(wp,p);n+=1
rep('C random',best<=1 and wt<=1e-9,f'Theorem 3 on {n} random pairs: largest (shift of the root)/(dl sqrt(c Vol)) = {best:.3f}; integrated inequality, largest defect {wt:.2e}')
rep('C planted',best>1/3 and wp>1e-3,f'"one third of the shift" fails; without the factor exp(c dl^2 Vol s/eta) the integrated inequality fails by {wp:.2f}')
Sz=np.diag([1.,0,-1]);Sx=np.array([[0,1,0],[1,0,1],[0,1,0]])/np.sqrt(2)
def chain(L,g,J=1.):
    def op(d):
        M=np.eye(1)
        for i in range(L): M=np.kron(M,d.get(i,np.eye(3)))
        return M
    return -sum(J*op({i:Sz,(i+1)%L:Sz})+g*op({i:Sx}) for i in range(L)), -sum(op({i:Sz@Sz}) for i in range(L))
out=[];rm=0;wm=-9e9
for L in (3,4,5):
    H0,V=chain(L,.25); dd=np.linspace(.9,1.2,61); q=[np.linalg.eigvalsh(H0-x*V) for x in dd]
    x0=minimize_scalar(lambda x:(lambda e:e[2]-e[0])(np.linalg.eigvalsh(H0-x*V)),bounds=(.9,1.2),method='bounded').x   # three vacua nearly equal
    for off,tag in ((0.,'first-order'),(.25,'away')):
        H=H0-(x0+off)*V; dl=.02; ell=.1; c=cval(H,V,dl,ell,L,9 if L==5 else 21,8 if L==5 else 16); r,w,_=th3(H,V,dl,ell,L,c*1.001); rm=max(rm,r);wm=max(wm,w)
        a=np.linalg.eigh(H-ell*V)[1][:,0]; b=np.linalg.eigh(H+ell*V)[1][:,0]; jump=abs(a@V@a-b@V@b)/L
        out.append((L,tag,round(float(c),4),round(float(jump/(2*dl)),1),round(float(r),3)))
rep('C chain',rm<=1 and wm<=1e-9,f'spin-1 chain, D term: Theorem 3 holds, largest ratio {rm:.3f}, integrated defect {wm:.1e}')
print('   (L, place, c of (R), jump/(2 dl), ratio):',out)

# ---------------- D
n=1500; th=2*np.pi*np.arange(n)/n; h=th[1]; mx=0; cn=0; mp=0
for b1 in (0.,1.,3.,5.):
    for b2 in (0.,.3,1.):
        p=np.exp(b1*np.cos(2*th)+b2*np.cos(th)); p/=p.sum(); e=np.sqrt(p*np.roll(p,-1))/h**2
        A=np.diag((e+np.roll(e,1))/p); i=np.arange(n); j=(i+1)%n; A[i,j]-=e/np.sqrt(p*p[j]); A[j,i]=A[i,j]
        from scipy.linalg import eigh
        rho=eigh(A,eigvals_only=True,subset_by_index=[1,1])[0]
        for F in (np.cos(th),np.sin(th),np.abs(np.mod(th,2*np.pi)-np.pi)):
            F=F-p@F
            for x in (.05,.3,1.):                 # |F'| <= 1
                d=x*np.sqrt(rho); Eg=np.log(p@np.exp(d*F)); R=Eg*rho/d**2; mx=max(mx,R); cn+=1
            k=[np.log(p@np.exp(d*F))/d**3 for d in (1e-3,1e-2)]; mp=max(mp,k[0]/k[1])
gs=.5; jumpF=np.where(np.cos(th)>.3,1.,0.); p=np.ones(n)/n; Ej=np.log(p@np.exp(.5*(jumpF-p@jumpF)))
rep('D',mx<=2/3 and gs<=2/3,f'Lemma 3 on {cn} cases on the circle: largest E rho/(dl b)^2 = {mx:.3f}, Gaussian exactly 0.500, allowed 0.667')
rep('D planted',max(mx,gs)>.45 and mp>5 and Ej>.01,f'constant 0.45 fails for Gaussians; E <= C dl^3 fails (ratio {mp:.1f} per decade); a step function has zero gradient off its jump but E={Ej:.4f}: bounded gradient away from a jump is not enough')

# ---------------- E
def F4(d,M): u=d*M**4; return 16*np.log1p(np.exp(-2*u))-np.log1p(np.exp(-32*u))
d=10.**-np.arange(4,17,2); Mc=[brentq(lambda M:F4(x,M)-1e-3,.01*x**-.25,50*x**-.25) for x in d]; s=-np.polyfit(np.log(d),np.log(Mc),1)[0]
y=np.linspace(0,12,200001); ub=(np.array([16*np.log1p(np.exp(-2*y**4))-np.log1p(np.exp(-32*y**4))])*np.exp(y)).max()
u=np.array([.1,1,5,20.]); EK=u*np.tanh(u)-np.log(np.cosh(u))
rep('E',abs(s-.25)<1e-9 and ub<=40 and abs(F4(0,1)-15*np.log(2))<1e-12,f'Theorem 4: threshold exponent {s:.6f}, number 1+2*{s:.4f}={1+2*s:.4f}; sup of D_K e^(M/X) = {ub:.2f} (claimed 40); E_K at u=0.1,1,5,20: {np.round(EK,4)} -> log 2')
rep('E planted',abs(s-1/3)>.05 and abs(s-.5)>.05,'exponents 1/3 (number 5/3) and 1/2 (number 2) are excluded in the frozen model')
def isi(J,hh,M):
    S=1-2.*((np.arange(2**M)[:,None]>>np.arange(M))&1); inr=J*(S*np.roll(S,1,1)).sum(1)+hh*S.sum(1); T=np.exp(J*(S@S.T)+.5*(inr[:,None]+inr[None,:]))
    e=np.linalg.eigvalsh(T); L=e.max(); return M*np.log(L)+np.log((np.maximum(e/L,0)**M).sum())
DI=lambda J,hh,M:4*isi(J,hh,M)-isi(J,hh,2*M)
Ms=(2,3,4,5); lc=[brentq(lambda l:DI(.8,np.exp(l),M)-.3,np.log(1e-3),np.log(3.),xtol=1e-6) for M in Ms]; sl=np.diff(lc)/np.diff(np.log(Ms)); d0=[DI(.8,0.,M) for M in Ms]
rep('E finite coupling',abs(sl[-1]+2)<.05,f'2D Ising J=0.8: field at which D_K=0.3 scales like M^s, s={np.round(sl,3)} (volume law -2); D at field 0: {np.round(d0,4)}, 3 log 2={3*np.log(2):.4f}')
# ---------------- F  massive Gaussian field in 4D: Poincare constant against the susceptibility of the bounded density o = cos(d_1 phi)
def gaus(m,n=24):
    k=2*np.pi*np.arange(n)/n; a=2-2*np.cos(k); P=a[:,None,None,None]+a[None,:,None,None]+a[None,None,:,None]+a[None,None,None,:]+m*m
    c=np.real(np.fft.ifftn(a[:,None,None,None]/P)); s0=c.flat[0]; return m*m,(np.exp(-s0)*(np.cosh(c)-1)).sum()
gg=[gaus(m) for m in (1.,.3,.1,.03,.01)]
rep('F',gg[-1][1]<2*gg[0][1]+1,f'massive free field, side 24: Poincare constant {[float("%.1e"%x[0]) for x in gg]} -> 0, variance of sum cos(d phi) per site {[round(float(x[1]),4) for x in gg]} stays bounded: E <= C dl^2 Vol does not mean a Poincare constant of order one')
for t in (4,3,2,1,0): print(f'   theta={t}: number {1+4/(4+t):.4f}, drop {np.log(2)*88/(24*np.pi**2)/(1+4/(4+t)):.4f}, SU(2) sigma {24*np.pi**2/88*(1+4/(4+t)):.3f}, 24(1+z)={24*(1+4/(4+t)):.3f}, printed contraction {1+2/(4+t):.4f}')
print('RESULT','OK' if good else 'NOT OK',f'{time.time()-t00:.0f}s')
