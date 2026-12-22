# Exact-case checks for OBSERVABLE.md. Floating point; one process. Sections 1..7.
import numpy as np, itertools, math, time
from scipy.special import ive
t0=time.time(); ETA=2.0**-13
def hdr(s): print("\n## "+s, "[%.1fs]"%(time.time()-t0))

hdr("1. 2D SU(2) and U(1), Wilson action exp(b*s_p): Z(A)=sum r_j^A (bulk removed)")
def levels(kind,b,J=160):
    if kind=='SU2':
        k=np.arange(1,J); I=ive(k,b); ip=(ive(k-1,b)+ive(k+1,b))/2      # I_k' (scaled)
        ok=I>1e-290; I=I[ok]; ip=ip[ok]; r=I/I[0]; g=ip/I-ip[0]/I[0]; m=np.ones(len(r))
    else:
        k=np.arange(0,J); I=ive(k,b); ip=np.where(k==0,ive(1,b),(ive(np.abs(k-1),b)+ive(k+1,b))/2)
        ok=I>1e-290; I=I[ok]; ip=ip[ok]; r=I/I[0]; g=ip/I-ip[0]/I[0]; m=np.where(np.arange(len(r))==0,1.,2.)
    return r,g,m
def D2(kind,b,n):
    r,g,m=levels(kind,b); A=n*n; lr=np.log(r)
    w1=m*np.exp(A*lr); w4=m*np.exp(4*A*lr); S1=w1[1:].sum(); S4=w4[1:].sum()
    D=4*np.log1p(S1)-np.log1p(S4)
    dD=4*A*(w1@g/w1.sum()-w4@g/w4.sum())
    return D,dD
def cc(y1):   # y = normalised levels at time n: c = log Z1 Z3 / Z2^2
    return math.log(y1.sum()*(y1**3).sum()/(y1**2).sum()**2)
def border(D,n,lo,hi):
    # first b with D>=ETA, assuming scan finds the first crossing
    bs=np.geomspace(lo,hi,400); prev=lo
    for b in bs:
        if D(b,n)[0]>=ETA:
            a,c=prev,b
            for _ in range(80):
                m=(a+c)/2
                if D(m,n)[0]>=ETA: c=m
                else: a=m
            return c
        prev=b
    return None
for kind in ('SU2','U1'):
    mn=min(D2(kind,b,n)[1] for n in (2,4,8) for b in np.geomspace(.05,400,150))
    print(kind,"min over grid of d_b D (sign of u(n)-u(2n)):",mn)
    for n in (4,8,16,32):
        b=border(lambda b,n:D2(kind,b,n),n,1e-3,3000)
        K=max(D2(kind,x,n)[1] for x in np.linspace(b/200,b,200))
        print("  n=%d b*=%.3f K_n=%.3e"%(n,b,K))

hdr("2. 2D Ising, Kaufman formula, Z normalised to 1 at K=0")
def lZ(M,N,K):   # M = time, N = width; complex K allowed
    K=np.complex128(K); s=np.sinh(2*K); c=np.cosh(2*K)
    def gam(l):
        x=c*c/s-np.cos(np.pi*l/N); return np.log(x+np.sqrt(x*x-1))
    lo=gam(np.arange(1,2*N,2)); le=gam(np.arange(2,2*N,2)); g0=2*K+np.log(np.tanh(K))
    a=[M*lo/2, None]
    L1=(M*lo/2+np.log1p(np.exp(-M*lo))).sum(); L2=(M*lo/2+np.log1p(-np.exp(-M*lo))).sum()
    base=(M*le/2).sum()
    P=np.log1p(np.exp(-M*le)).sum(); Q=np.log1p(-np.exp(-M*le)).sum()
    T3=np.exp(base+P-L1)*2*np.cosh(M*g0/2); T4=np.exp(base+Q-L1)*2*np.sinh(M*g0/2)
    return -np.log(2.)+M*N/2*np.log(2*s)+L1+np.log(1+np.exp(L2-L1)+T3+T4)-M*N*np.log(2.)
def brute(n,K):
    tot=0.
    for x in itertools.product((1,-1),repeat=n*n):
        a=np.array(x).reshape(n,n); tot+=math.exp(K*((a*np.roll(a,1,0)).sum()+(a*np.roll(a,1,1)).sum()))
    return math.log(tot)-n*n*math.log(2)
print("Kaufman vs enumeration 3x3:",lZ(3,3,.4).real,brute(3,.4), " symmetric 4x7:",abs(lZ(4,7,.43)-lZ(7,4,.43)))
def DI(K,n,h=1e-20):
    z=4*lZ(n,n,K+1j*h)-lZ(2*n,2*n,K+1j*h); return z.real, z.imag/h
Kc=.5*math.log(1+math.sqrt(2))
def cI(K,n): return (lZ(n,n,K)-2*lZ(2*n,n,K)+lZ(3*n,n,K)).real
for n in (8,32,128): print("n=%d  D: %.5f %.5f %.5f   c: %.2e %.5f %.2e  (K=.40,Kc,.48)"%((n,)+tuple(DI(K,n)[0] for K in(.40,Kc,.48))+tuple(cI(K,n) for K in(.40,Kc,.48))))
neg=min((DI(K,n)[1],K,n) for n in (4,8,16) for K in np.linspace(.05,1.2,300)); print("min d_K D on grid:",neg)
prev=None; tot=0
for n in (4,8,16,32,64,128):
    b=border(DI,n,.02,.6); K=max(DI(x,n)[1] for x in np.linspace(b*.6,b,300))
    h=1e-4; 
    def g2(x,N): return (lZ(N,N,x+h)-2*lZ(N,N,x)+lZ(N,N,x-h)).real/h**2
    G=max(g2(x,2*n) for x in np.linspace(b*.6,b,60)); 
    inc=None if prev is None else b-prev
    print("  n=%d K*=%.6f incr=%s lower bound .7032 eta/K=%.2e K_n=%.3e K_n/n=%.2e bound sqrt(2 eta G)=%.3e"%(n,b,inc and "%.5f"%inc,.7032*ETA/K,K,K/n,math.sqrt(2*ETA*G)))
    prev=b; tot+=1/K
print("  Kc=%.6f"%Kc)

hdr("3. free photons on flat 4-tori, bulk removed; e = electric charge")
Rm=14; rg=np.arange(-Rm,Rm+1); X=np.stack(np.meshgrid(rg,rg,rg,indexing='ij'),-1).reshape(-1,3).astype(float); X=X[(X!=0).any(1)]
def cas(w):  # sum' 1/|m w|^4 by theta-splitting
    w=np.array(w,float); V=w.prod(); a=1/V**(2/3.)
    r2=(X*w)**2; r2=r2.sum(1); k2=((X/w)**2).sum(1)
    # sum' int_0^inf s e^{-pi s r2} ds *pi^2 ; split at s=a
    x=math.pi*r2*a; A=(np.exp(-x)*(1+x)/(math.pi*r2)**2).sum()
    # small s: Poisson: sum_m e^{-pi s r2} = V^-1 s^-1.5 sum_k e^{-pi k2/s}
    from numpy.polynomial.legendre import leggauss
    u,wt=leggauss(80); s=a*(u+1)/2; wt=wt*a/2
    kk=k2[k2<60*a] if (k2<60*a).any() else k2
    B=sum(wt[i]*s[i]*(s[i]**-1.5/V)*np.exp(-math.pi*kk/s[i]).sum() for i in range(80))
    B+= a**.5/.5/V - a**2/2
    return math.pi**2*(A+B)
def th(x):
    k=np.arange(1,400); return 1+2*np.exp(-x*k*k).sum()
casc={}
def F(t,w,e2):
    w=tuple(w); 
    if w not in casc: casc[w]=cas(w)
    V=w[0]*w[1]*w[2]; f=t*V*casc[w]/math.pi**2
    om=2*math.pi*np.sqrt(((X/np.array(w))**2).sum(1)); f-=2*np.log1p(-np.exp(-t*om)).sum()
    for i in range(3):
        tau=t*w[i]*w[i]/V; f+=math.log(th(e2*tau/2))+math.log(th(2*math.pi**2*tau/e2))
    return f
print("sum'1/m^4 =",cas((1,1,1)),"(16.5323)  symmetry F(1;2,1,1)-F(2;1,1,1)=%.1e"%(F(1,(2,1,1),3.)-F(2,(1,1,1),3.)))
for e2 in (.5,2.,2*math.pi,20.):
    f=[F(t,(1,1,1),e2) for t in (1,2,3)]
    print("  e2=%.3f logZ*=%.4f D=15logZ*=%.3f  c(1;1,1,1)=%.5f  R dD/dR=0 exactly"%(e2,f[0],15*f[0],f[0]-2*f[1]+f[2]))
gr=np.geomspace(.2,200,400); cm=min((F(1,(1,1,1),x)-2*F(2,(1,1,1),x)+F(3,(1,1,1),x),x) for x in gr); print("  min over e2 of c:",cm)

hdr("4. q-state Potts 2D, exact transfer, n=2 vs n=4: is D <= 3 log q ?")
def parts(k):
    def rec(a,m):
        if len(a)==k: yield tuple(a); return
        for j in range(m+1): yield from rec(a+[j],max(m,j+1))
    yield from rec([0],1)
def trT(q,b,W,half):   # Tr T^{2*half}, width W torus
    lab=np.indices((q,)*W); en=np.zeros((q,)*W)
    for i in range(W): en+= (lab[i]==lab[(i+1)%W])
    hv=np.exp(b*en/2); s=0.
    for a in parts(W):
        k=max(a)+1; mult=1.
        for j in range(k): mult*=q-j
        if mult<=0: continue
        v=np.zeros((q,)*W); v[a]=1.
        for _ in range(half):
            v=v*hv
            for ax in range(W): v=v.sum(axis=ax,keepdims=True)/math.exp(b)+(1-math.exp(-b))*v
            v=v*hv/math.exp(b*W/2)/math.exp(b*W/2)
        s+=mult*(v**2).sum()
    # factors removed: per step exp(b W) (vertical bonds) and exp(b W) (horizontal)
    return math.log(s)+2*half*2*b*W
def DP(q,b): return 4*trT(q,b,2,1)-trT(q,b,4,2)-0*b
print("  check q=2 vs Kaufman (b=2K):",DP(2,.8)-0, 4*(lZ(2,2,.4).real+4*math.log(2)+8*.4)-(lZ(4,4,.4).real+16*math.log(2)+32*.4))
for q in (10,20,26):
    bc=math.log(1+math.sqrt(q)); g=np.linspace(.6*bc,2.2*bc,49); d=[DP(q,b) for b in g]; i=int(np.argmax(d))
    print("  q=%d 3log q=%.5f  max D=%.5f at b/bc=%.3f  D(2.2bc)=%.5f"%(q,3*math.log(q),d[i],g[i]/bc,d[-1]))

hdr("5. two coexisting phases (finite-size formula): D along zeta=V(f_d-f_o), 4D, q0 ordered sectors")
for q0 in (8,2):
    z=np.linspace(-30,30,60001); Dz=16*np.logaddexp(math.log(q0),-z)-np.logaddexp(math.log(q0),-16*z)
    print("  q0=%d 15log q0=%.3f max D=%.3f at zeta=%.3f"%(q0,15*math.log(q0),Dz.max(),z[Dz.argmax()]))

hdr("6. Lemma 3.1 on random spectra: sum y(1-y)^2 <= (1+S)^2 (e^c-1), and level split")
rng=np.random.default_rng(1); worst=9
for _ in range(100000):
    m=rng.integers(1,8); y=np.concatenate([[1.],rng.random(m)**rng.choice([.01,1,5,30])]); S=y[1:].sum()
    lhs=(y[1:]*(1-y[1:])**2).sum(); rhs=(1+S)**2*(math.exp(cc(y))-1)
    if lhs>1e-9: worst=min(worst,rhs/lhs)
print("  min rhs/lhs =",worst)

hdr("7. 2D SU(2): c and D together; massive theory, both vanish")
for b,n in ((2.,2),(2.,4),(8.,4),(8.,8)):
    r,g,m=levels('SU2',b); y=r**(n*n); print("  b=%g n=%d D=%.3e c=%.3e"%(b,n,D2('SU2',b,n)[0],cc(y)))
