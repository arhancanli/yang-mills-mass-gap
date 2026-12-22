# Checks for INFORMATION.md. Floating point. Each section has a planted wrong statement that must be caught.
import numpy as np, time, sys
from numpy.linalg import eigh, slogdet
from scipy.special import ive
from scipy.optimize import brentq
T0=time.time(); rng=np.random.default_rng(7)
ok=True
def say(s): print(s,flush=True)
def test(name,cond):
    global ok; ok&=bool(cond); say(f"   [{'ok' if cond else 'FAIL'}] {name}")
def caught(name,wrong_holds):
    global ok; ok&=(not wrong_holds); say(f"   [{'caught' if not wrong_holds else 'MISSED'}] planted wrong: {name}")
def numbers(K,mu,lamhalf):           # K = T^{n/2} kernel wrt weights mu; lamhalf = lambda_1^{n/2}
    J=K*K*np.outer(mu,mu); Z=J.sum(); J/=Z; nu=J.sum(1)
    q=np.outer(nu,nu); L=np.log(Z)-2*np.log(lamhalf)
    BC=np.sqrt(J*q).sum(); m=J>1e-300
    return dict(L=L,H=-2*np.log(BC),I=(J[m]*np.log(J[m]/q[m])).sum(),beta=.5*abs(J-q).sum(),J=J,nu=nu,Z=Z)
def ineq(r,e=1e-9):
    L,H,I,b=r['L'],r['H'],r['I'],r['beta']
    return L<=H+e and H<=3*L+e and H<=I+e and L<=-2*np.log(1-b)+e and b<=np.sqrt(max(1-np.exp(-H),0))+1e-6 and b<=np.sqrt(max(3*L,0))+1e-6
# ---------------------------------------------------------------- A random positive kernels
say("A. Theorems 1, 2 on 400 random positive kernels (T entrywise > 0 and positive semidefinite)")
good=True; w1=w2=w3=True; r2=0; collapse=True; cyl=True; p2=True; mono=True
for k in range(400):
    N=rng.integers(3,14); B=rng.random((N,N+2))**rng.integers(1,9)
    if k%4==0: B[:N//2,:N//2]*=.02; B[N//2:,N//2:]*=.02        # two weakly coupled parts: near degeneracy
    T=B@B.T; ev,U=eigh(T); T/=ev[-1]; ev/=ev[-1]; h=int(rng.integers(1,5)); K=np.linalg.matrix_power(T,h)
    r=numbers(K,np.ones(N),1.0); good&=ineq(r); L=r['L']
    if L<1e-9: continue
    w1&=L<=r['H']/2+1e-12; w2&=r['beta']<=L+1e-12; w3&=r['H']<=L+1e-12; r2=max(r2,r['H']/L)
    q=rng.random(N)**3; q/=q.sum(); Hq=np.log(r['Z'])-2*np.log(np.sqrt(q)@K@np.sqrt(q)); good&=L<=Hq+1e-10
    X=rng.random((N,N))**2; X=X+X.T; X/=X.sum(); mx=X.sum(1)       # arbitrary symmetric pair law J~
    val=(X*np.log(X/np.outer(mx,mx))).sum()+(X*np.log(X/r['J'])).sum()
    Hm=np.log(r['Z'])-2*np.log(np.sqrt(mx)@K@np.sqrt(mx)); collapse&=(L<=Hm+1e-10 and Hm<=val+1e-10)
    A=rng.random((N,N)); A=A@A.T; n=2*h; s=lambda a:np.trace(A@np.linalg.matrix_power(T,a)); S=[np.log(r['Z'])+np.log(s(a)/s(a+n)) for a in (0,1,3,9)]
    cyl&=min(S)>=L-1e-10; mono&=all(S[i]>=S[i+1]-1e-10 for i in range(3))
    p=2*np.log(r['Z'])-np.log((ev**(2*n)).sum()); p2&=(L<=p+1e-12 and p<=2*L+1e-12)
test("log(1+t) <= H(nu) <= min(I, 3 log(1+t)); beta bounds; log(1+t) <= H(q) for random q",good)
test("trial pair laws: log(1+t) <= H(marginal) <= I(J~)+KL(J~||J)",collapse)
test("cylinder test S_A(n,a) >= log(1+t), decreasing in a",cyl and mono); test("log(1+t) <= p <= 2 log(1+t)",p2)
say(f"   largest H(nu)/log(1+t) = {r2:.3f}"); caught("log(1+t) <= H(nu)/2",w1); caught("beta <= log(1+t)",w2); caught("H(nu) <= log(1+t)",w3)
sl_=True; bad=False
for k in range(60):
    N=int(rng.integers(2,6)); B=rng.random((N,N+1))**4; T=B@B.T; ev,U=eigh(T); T/=ev[-1]; ev=ev/ev[-1]; psi=abs(U[:,-1]); g=int(rng.integers(1,4))
    k2=np.linalg.matrix_power(T,g)                                  # slab = 1 step, gap g steps, circumference 2+2g
    P=np.einsum('ab,bc,cd,da->abcd',T,k2,T,k2); P/=P.sum(); v=T*np.outer(psi,psi); Q=np.einsum('ab,cd->abcd',v,v); tau=(ev[:-1]**(2*g)).sum()
    m1=P.sum((2,3)); m2=P.sum((0,1)); tv=.5*abs(P-Q).sum(); be=.5*abs(P-np.einsum('ab,cd->abcd',m1,m2)).sum()
    sl_&=tv<=np.sqrt(tau)+tau+1e-12 and be<=3*(np.sqrt(tau)+tau)+1e-12; bad|=be>tau
test("two slabs: beta <= 3 (sqrt tau + tau), tau = t at circumference n - 2 slab widths",sl_); caught("beta of slabs <= tau",not bad)
# ---------------------------------------------------------------- B 2D gauge
say("B. 2D gauge theories, torus n x 2n: b, n, log(1+t), H(nu), I, beta")
th=(np.arange(1200)+.5)*np.pi/1200; ph=2*np.pi*np.arange(600)/600
def g2(kind,b,n):
    A=n*n                                  # area of half torus = (n/2)(2n)
    if kind=="SU2":
        j=np.arange(0,120); u=ive(j+1,b)/ive(1,b); chi=np.sin(np.outer(j+1,th))/np.sin(th); mu=2/np.pi*np.sin(th)**2*np.pi/1200
        return numbers(np.maximum((chi*(u**A)[:,None]).T@chi,0),mu,1.0),(u[1:]**(2*A)).sum()
    m=np.arange(-80,81); u=ive(abs(m),b)/ive(0,b); c=np.exp(1j*np.outer(m,ph)); mu=np.ones(600)/600
    return numbers(np.maximum(((c*(u**A)[:,None]).conj().T@c).real,0),mu,1.0),(u**(2*A)).sum()-1
res=[]
for kind in ("SU2","U1"):
    for b in (4.,16.,64.):
        tt=lambda n:g2(kind,b,n)[1]
        n=2
        while tt(n)>1/90: n+=2
        r,t=g2(kind,b,n); res.append((kind,b,n,n/np.sqrt(b)))
        test(f"{kind} b={b:5.1f} least even n with t<=1/90: {n:3d}  L={r['L']:.5f} H={r['H']:.5f} I={r['I']:.5f} beta={r['beta']:.5f} b^-1/2 n={n/np.sqrt(b):.2f}",ineq(r,1e-7) and abs(np.log(1+t)-r['L'])<1e-6)
# ---------------------------------------------------------------- C Ising direct
say("C. 2D Ising, torus n x 2n, exact transfer matrix")
def isingT(K,w):
    s=((np.arange(2**w)[:,None]>>np.arange(w))&1)*2-1; e=(s*np.roll(s,1,1)).sum(1)
    d=np.exp(K*e/2); E=np.array([[1.]]); 
    for _ in range(w): E=np.kron(E,np.array([[np.exp(K),np.exp(-K)],[np.exp(-K),np.exp(K)]]))
    return d[:,None]*E*d[None,:]
def top(T):
    v=np.ones(len(T))
    for _ in range(4000):
        x=T@v; l=np.linalg.norm(x); x/=l
        if abs(x-v).max()<1e-13: break
        v=x
    return l,x
Kc=np.log(1+np.sqrt(2))/2
def kaufL(K,n,w):    # log(1+t) for circumference n, transverse w
    Ks=-np.log(np.tanh(K))/2; r=np.arange(2*w); c=np.cosh(2*K)*np.cosh(2*Ks)-np.sinh(2*K)*np.sinh(2*Ks)*np.cos(np.pi*r/w)
    g=np.arccosh(np.maximum(c,1)); g[0]=2*(Ks-K); o=g[1::2]; e=g[0::2]; eo=o.sum()/2
    a=np.prod(1+np.exp(-n*o)); b=np.prod(1-np.exp(-n*o)); f=np.exp(n*(e.sum()/2-eo)); return np.log(.5*(a+b+f*(np.prod(1+np.exp(-n*e))-np.prod(1-np.exp(-n*e)))))
for K in (0.25,0.35,Kc,0.5):
    for n in (2,4,6) if K in (0.35,Kc) else (4,):
        T=isingT(K,2*n); l,psi=top(T); T/=l; Kh=T.copy()
        for _ in range(n//2-1): Kh=Kh@T
        r=numbers(Kh,np.ones(len(T)),1.0); s=lambda a:psi0@np.linalg.matrix_power(T,a)@psi0
        test(f"K={K:.4f} n={n} L={r['L']:.4f} (Kaufman {kaufL(K,n,2*n):.4f}) H={r['H']:.4f} I={r['I']:.4f} beta={r['beta']:.4f}",ineq(r) and abs(r['L']-kaufL(K,n,2*n))<1e-7)
        if n==4:
            v=np.ones(len(T))/np.sqrt(len(T)); m=[v@v]; x=v.copy()
            for a in range(3*n): x=T@x; m.append(v@x)
            Lz=np.log(r['Z']); say("      cylinder test with free ends, a=0,n,2n: "+" ".join(f"{Lz+np.log(m[a]/m[a+n]):.4f}" for a in (0,n,2*n))+f"   two-tori test p={2*kaufL(K,n,2*n)-kaufL(K,2*n,2*n):.4f}")
        del T,Kh
# ---------------------------------------------------------------- D passing size and slope at the border
say("D. least size with log(1+t)<=1/91 and slope d/db log(1+t) there")
bor=np.log(1+1/90); sl=[]
for n in (16,32,64,128,256):
    K=brentq(lambda K:kaufL(K,n,2*n)-bor,.2,Kc-1e-9); h=1e-4/n; s=(kaufL(K+h,n,2*n)-kaufL(K-h,n,2*n))/(2*h); sl.append(s)
    say(f"   Ising n={n:4d}: (Kc-K*) n = {(Kc-K)*n:.4f}, slope = {s:.4f}, slope/n = {s/n:.5f}, at Kc log(1+t) = {kaufL(Kc,n,2*n):.4f}")
test("critical Ising never passes (0.5 < log(1+t) at Kc)",kaufL(Kc,256,512)>.5); caught("Ising slope <= C log n",sl[-1]/sl[0]<2*np.log(256)/np.log(16))
def modes(n,w,d=3):
    k=2*np.pi*np.arange(w)/w; e=2-2*np.cos(k); return (e[:,None,None]+e[None,:,None]+e[None,None,:]).ravel()
def om(e): return 2*np.arcsinh(np.sqrt(e)/2)
sl=[]
for n in (4,8,16,32):
    e=modes(n,2*n); g=lambda M2:-np.log1p(-np.exp(-n*om(e+M2))).sum(); M2=brentq(lambda M:g(M)-bor,1e-6,30.); h=M2*1e-5; s=-(g(M2+h)-g(M2-h))/(2*h); sl.append(s/n**2)
    ph0=-2*np.log1p(-np.exp(-n*om(e[1:]))).sum()
    say(f"   4D scalar n={n:3d}: M*n = {np.sqrt(M2)*n:.3f}, slope in -M^2 = {s:.3f} = {s/n**2:.4f} n^2;  photons, nonzero modes only: log(1+t) >= {ph0:.4f}")
test("photon gas on n x (2n)^3 stays above 1/91",ph0>.5)
e=modes(32,64)[1:]; o=om(e); say(f"   gluon count (6 polarisations, no zero modes, n=32): kappa^2 = l_2^n = {np.exp(-32*o.min()):.4f}; log(1+t(n)) = {-6*np.log1p(-np.exp(-32*o)).sum():.3f}; log(1+t(n/2)) = {-6*np.log1p(-np.exp(-16*o)).sum():.2f}")
for kind in ("SU2","U1"):
    out=[]
    for n in (4,8,16,32):
        f=lambda b:np.log1p((( (ive(np.arange(2,200),b)/ive(1,b))**(2*n*n)).sum() if kind=="SU2" else 2*((ive(np.arange(1,200),b)/ive(0,b))**(2*n*n)).sum()))
        b=brentq(lambda b:f(b)-bor,.05,4000.); h=b*1e-5; out.append((n,b/n**2,(f(b+h)-f(b-h))/(2*h)))
    say(f"   2D {kind}: "+"; ".join(f"n={n} b*/n^2={x:.4f} slope={s:.2e}" for n,x,s in out)); test("slope bounded",out[-1][2]<out[0][2])
# ---------------------------------------------------------------- E Gaussian formulas, sum of pair informations
say("E. Free fields: I and H from modes; sum of two-block informations")
x=np.logspace(-3,1,40); rho=1/np.cosh(x/2); I1=-.5*np.log1p(-rho**2); H1=I1+np.log1p(-rho**2/4); L1=-np.log1p(-np.exp(-x))
test("one mode: L<=H<=min(I,3L), I = L + log(1+e^-x)",np.all(L1<=H1+1e-12) and np.all(H1<=I1) and np.all(H1<=3*L1) and np.allclose(I1,L1+np.log1p(np.exp(-x))))
pr=[]
for n in (4,8,16,32):
    w=2*n; k=2*np.pi*np.arange(w)/w; e1=2-2*np.cos(k); e=e1[:,None,None]+e1[None,:,None]+e1[None,None,:]; o=om(e); m=e1[:,None,None]*np.ones_like(e)>1e-12
    o=np.where(m,o,1.); G0=np.where(m,e1[:,None,None]/(2*np.sinh(o)*np.tanh(n*o/2)),0); Gh=np.where(m,e1[:,None,None]/(2*np.sinh(o)*np.sinh(n*o/2)),0)
    c0=G0.mean(); c=np.fft.ifftn(Gh).real/c0; pair=w**3*(-.5*np.log1p(-c**2)).sum(); tot=-np.log(np.tanh(n*o[m]/2)).sum(); pr.append((n,pair,tot))
say("   massless 4D scalar, field d_1 phi, slices of n x (2n)^3: "+"; ".join(f"n={a}: pair sum {b:.4f}, total I {c:.4f}" for a,b,c in pr))
caught("I <= sum over pairs of blocks of their mutual information (up to factor 2)",all(c<=2*b for a,b,c in pr))
# ---------------------------------------------------------------- F blocking a free field
say("F. Free scalar in 2D, mass m per block length, torus nb x wb blocks, M fine sites per block, block means + noise")
def G(o,t,n): t=np.minimum(t%n,n-t%n); return (np.exp(-t*o)+np.exp(-(n-t)*o))/(2*np.sinh(o)*-np.expm1(-n*o))
def cond(S,a,b):   # covariance of a given b
    return S[np.ix_(a,a)]-S[np.ix_(a,b)]@np.linalg.solve(S[np.ix_(b,b)],S[np.ix_(b,a)])
def ld(A): return slogdet(A)[1]
def cmi(S,a,b,c):  # I(a;b|c), complex mode counted as one real half
    ab=a+b
    if c: return .5*(ld(cond(S,a,c))+ld(cond(S,b,c))-ld(cond(S,ab,c)))
    return .5*(ld(S[np.ix_(a,a)])+ld(S[np.ix_(b,b)])-ld(S[np.ix_(ab,ab)]))
def block(M,m,nb,wb,ls,noise=.05):
    N=nb*M; tot=dict(L=0,I=0); IB={l:0 for l in ls}; e1={l:0 for l in ls}; e2=0
    for j in range(wb):
        P=2*np.pi*j/wb; p=(P+2*np.pi*np.arange(M))/M; o=om(2-2*np.cos(p)+(m/M)**2)
        cl=np.exp(1j*np.outer(p,np.arange(M))).mean(1)/np.sqrt(M)
        t=np.arange(N); g=np.array([G(oo,t,N) for oo in o]); tot['L']+=-np.log1p(-np.exp(-N*o)).sum(); h=N//2; tot['I']+=(-.5*np.log1p(-(g[:,h]/g[:,0])**2)).sum()
        c0=M//2; Tm=np.arange(nb); d=2*M+nb; S=np.zeros((d,d),complex)
        ix0=list(range(M)); ix1=list(range(M,2*M)); Yi=[2*M+T for T in Tm]
        S[ix0,ix0]=S[ix1,ix1]=g[:,0]; S[ix0,ix1]=S[ix1,ix0]=g[:,h]
        cells=np.arange(N).reshape(nb,M)
        gx=np.array([[g[:,(cells[T]-c0-s)%N].mean(1) for T in Tm] for s in (0,h)])   # slice s, block T, mode l
        for q,ix in ((0,ix0),(1,ix1)):
            S[np.ix_(ix,Yi)]=(gx[q]*cl.conj()).T; S[np.ix_(Yi,ix)]=S[np.ix_(ix,Yi)].conj().T
        diff=(cells[0][:,None]-cells[0][None,:])
        for T in Tm:
            v=(np.array([gg[(diff+T*M)%N].mean() for gg in g])*abs(cl)**2).sum()
            for a in Tm: S[Yi[a],Yi[(a+T)%nb]]=v
        S[Yi,Yi]+=noise/M*0+noise
        for l in ls:
            A=[Yi[a%nb] for a in range(-l,l+1)]; B=[Yi[(a+nb//2)%nb] for a in range(-l,l+1)]; out=[y for y in Yi if y not in A]
            IB[l]+=cmi(S,A,B,[]).real; e1[l]+=cmi(S,ix0,out,A).real
        e2+=cmi(S,ix0,ix1,Yi).real
    return tot,IB,e1,e2
ls=(0,1,2,3); F=[]
for M in (1,3,5,9,15):
    tot,IB,e1,e2=block(M,.5,16,16,ls); F.append((M,tot['I'],IB[2],e1[2]))
    say(f"   M={M:2d}: L={tot['L']:.6f} I_fine={tot['I']:.6f} | I_block(l=0..3) "+" ".join(f"{IB[l]:.6f}" for l in ls)+" | eps1 "+" ".join(f"{e1[l]:.1e}" for l in ls)+f" | eps2 {e2:.1e}")
    ok_=all(tot['I']<=IB[l]+2*e1[l]+e2+1e-10 for l in ls); test("I_fine <= I_block + 2 eps1 + eps2, all l",ok_)
test("I_fine converges as M grows",abs(F[-1][1]-F[-2][1])<abs(F[1][1]-F[0][1])/4); test("eps1(l) falls by > 25 per block layer from l=1 on, M=15",e1[1]>25*e1[2]>625*e1[3])
caught("I_fine <= I_block(l=0)",block(1,.5,16,16,(0,))[0]['I']<=block(1,.5,16,16,(0,))[1][0])
# ---------------------------------------------------------------- G greedy layer coupling
say("G. Ising cylinder, width w: layer-by-layer maximal coupling against the optimal beta and the gap")
def greedy(K,w,S):
    T=isingT(K,w); l,psi=top(T); P=T*psi[None,:]/(l*psi[:,None]); P/=P.sum(1,keepdims=True); pi=psi**2/ (psi**2).sum(); N=len(pi)
    ev=np.linalg.eigvalsh(T)[::-1]; M=np.outer(pi,pi); np.fill_diagonal(M,0); out=[]
    mn=np.minimum(P[:,None,:],P[None,:,:]); R=P[:,None,:]-mn; Q=P[None,:,:]-mn; tv=R.sum(2); tv[tv<1e-300]=1
    Ps=np.eye(N)
    for s in range(S):
        M=np.einsum('ij,ijk,ijl->kl',M/tv,R,Q,optimize=True); Ps=Ps@P; out.append((M.sum(),.5*(pi[:,None]*abs(Ps-pi)).sum()))
    return np.log(ev[0]/ev[1]),out
def seq(K,w,S):
    T=isingT(K,w); l,psi=top(T); P=T*psi[None,:]/(l*psi[:,None]); P/=P.sum(1,keepdims=True); N=len(psi); pi=psi**2/(psi**2).sum()
    A=P.reshape((N,)+(2,)*w)                       # site order = most significant first; C order prefix
    marg=[A.sum(axis=tuple(range(i+1,w+1))).reshape(N,-1) if i<w else P for i in range(w+1)]
    cond_=[marg[i+1].reshape(N,-1,2)[:,:,1]/marg[i] for i in range(w)]
    M=np.outer(pi,pi); np.fill_diagonal(M,0); out=[]; Ps=np.eye(N)
    for s in range(S):
        D=M.reshape(N,N,1,1)
        for i in range(w):
            p=cond_[i][:,None,:,None]; q=cond_[i][None,:,None,:]; n_=2**i; E=np.empty((N,N,n_,2,n_,2))
            E[:,:,:,1,:,1]=D*np.minimum(p,q); E[:,:,:,0,:,0]=D*np.minimum(1-p,1-q); E[:,:,:,1,:,0]=D*np.maximum(p-q,0); E[:,:,:,0,:,1]=D*np.maximum(q-p,0); D=E.reshape(N,N,2*n_,2*n_)
        M=D.sum((0,1)); np.fill_diagonal(M,0); Ps=Ps@P; out.append((M.sum(),.5*(pi[:,None]*abs(Ps-pi)).sum()))
    ev=np.linalg.eigvalsh(T)[::-1]; return np.log(ev[0]/ev[1]),out
good=True
for K in (.2,.3,.4,Kc):
    line=f"   K={K:.3f}: "
    for w,S,f,nm in ((4,14,greedy,'layer'),(6,14,greedy,'layer'),(8,14,greedy,'layer'),(4,14,seq,'site'),(6,8,seq,'site')):
        m,o=f(K,w,S); r1=np.log(o[-3][0]/o[-1][0])/2; line+=f"{nm} w={w} {r1/m:.3f} ({o[6][0]:.4f}/{o[6][1]:.4f}); "; good&=all(a>=b-1e-10 for a,b in o)
    say(line+" [rate/gap (P(not met)/beta at distance 7)]")
test("every coupling gives an upper bound for beta",good)
say(f"RESULT all_ok={ok} time={time.time()-T0:.1f}s")
