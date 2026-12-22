# LADDER checks (floating point, one program, not proofs). Run: python -I check_ladder.py
import numpy as np, math, time
from fractions import Fraction as F
t0=time.time()
c1=11/(3*math.pi**2); kap=1/4.03; l2=math.log(2)
def pr(*a): print(*a,flush=True)

# ---------- S: arithmetic of the descending orbit
pr("S c1=%.5f c1 log2=%.5f kappa log2=%.5f kappa/c1=%.4f lambda=2^(1-kappa/c1)=%.4f"%(c1,c1*l2,kap*l2,kap/c1,2**(1-kap/c1)))
S0=1012; b0=1/3
pr("S formal box-scale coupling b_j-c1 log S_j, j=0,5,10,20,50:",[round(b0+j*kap*l2-c1*math.log(S0*2**j),3) for j in (0,5,10,20,50)])
pr("S loss exponent 4-6 kappa/c1 (must be <0):",round(4-6*kap/c1,4))
y=22.5
pr("S (s5): 2y^2>=45y, y=loglog(bbar)>=22.5 -> log10(bbar)>=%.3e ; rungs log10 >= %.3e"%(math.exp(y)/math.log(10),math.exp(y)/math.log(10)-math.log10(kap*l2)))
pr("S L^4<=bbar^(1/8), L=3: bbar>=%.3e ; bbar^(-1/10+1/100)<=1/20: bbar>=%.3e"%(3.0**32,20**(1/0.09)))

# ---------- B: base box from [BH] Theorem 23, threshold 1/46 instead of 1/28684
def Bd(b,T,q,mode):
    c=b/4; g=c*(1+c)/(1-4*c-6*c*c); lam=6*g; R=(T-3)//2
    m={0:R,1:2*R,2:2*(R+1)}[mode]
    Nd=24*m**3+132*m**2+240*m+684
    return math.exp(math.log(192*T**4*b*(1+q)*g*Nd/(1-lam*q))-R*math.log(q))
for mode in (0,1,2): pr("B calibration mode",mode,"T=1012,b=1/3: %.4e (table 3.355e-5)  T=2860,b=7/20: %.4e (3.344e-5)"%(Bd(1/3,1012,575769/500000,mode),Bd(7/20,2860,1057293/1000000,mode)))
def Tmin(b,th,mode):
    c=b/4; lam=6*c*(1+c)/(1-4*c-6*c*c)
    qs=1+(1/lam-1)*np.linspace(0.02,0.999,400)
    T=5
    def ok(T): return min(Bd(b,T,q,mode) for q in qs)<=th
    hi=8
    while not ok(hi): hi*=2
    lo=hi//2
    while hi-lo>1:
        mid=(lo+hi)//2
        if ok(mid): hi=mid
        else: lo=mid
    return hi
BM=None
for mode in (0,1,2):
    if abs(Bd(1/3,1012,575769/500000,mode)/3.355e-5-1)<0.01: BM=mode
pr("B mode",BM,"smallest T with B<=1/92:",{b:Tmin(b,1/92,BM) for b in (0.1,0.25,1/3,0.35,0.36)},"  B<=1/28684:",{b:Tmin(b,1/28684,BM) for b in (1/3,0.35)}) if BM is not None else pr("B not calibrated")

# ---------- Z: four constant su(2) fields; int Phi e^{-h q}, q=sum|x_mu x x_nu|^2 through singular values
def gl(n,a,b):
    x,w=np.polynomial.legendre.leggauss(n); return 0.5*(b-a)*x+0.5*(b+a),0.5*(b-a)*w
def panels(a,b,k,n):
    e=np.linspace(a,b,k+1); X=[];W=[]
    for i in range(k):
        x,w=gl(n,e[i],e[i+1]); X.append(x);W.append(w)
    return np.concatenate(X),np.concatenate(W)
ls,wls=panels(math.log(1e-5),math.log(6.0),60,6)     # s1
lr,wlr=panels(math.log(1e-9),0.0,60,4)               # s2/s1
z3,wz3=panels(0,1,6,6)                               # s3/s2
def J(h,phi):
    s1=np.exp(ls)[:,None,None]; s2=s1*np.exp(lr)[None,:,None]; s3=s2*z3[None,None,:]
    q=s1**2*s2**2+s1**2*s3**2+s2**2*s3**2
    jac=s1*s2*s3*(s1**2-s2**2)*(s1**2-s3**2)*(s2**2-s3**2)
    W=wls[:,None,None]*wlr[None,:,None]*wz3[None,None,:]*s1*s2*s2
    f=jac*W*np.exp(-h*q)*phi(s1**2+s2**2+s3**2)
    return f.sum(),(f*q).sum()
# normalisation: int over R^12 of exp(-|x|^2/2)=(2 pi)^6
gn=J(0.0,lambda r2:np.exp(-r2/2))[0]
# exact radial check of the measure on [0,6]: use exp(-r2*2) instead (tails negligible)
g2=J(0.0,lambda r2:np.exp(-2*r2))[0]; CN=(math.pi/2)**6/g2
phi=lambda r2:np.exp(-2*r2)
hs=[1e2,1e3,1e4,1e5,1e6,1e7,1e8]
JJ=[J(h,phi) for h in hs]
v=[float(CN*h**3*j[0]) for h,j in zip(hs,JJ)]
sl=[(v[i+1]-v[i])/math.log(10) for i in range(len(v)-1)]
a=sl[-1]; bb=v[-1]-a*math.log(hs[-1])
pr("Z h^3 J:",[round(x,4) for x in v]," slopes:",[round(x,5) for x in sl])
pr("Z error |h^3J-(a log h+b)| ratio per decade:",[ "%.2e"%abs(v[i]-a*math.log(hs[i])-bb) for i in range(5)])
pr("Z <h q> :",[round(float(h*j[1]/j[0]),5) for h,j in zip(hs,JJ)]," 3-1/(log h+b/a):",[round(float(3-1/(math.log(h)+bb/a)),5) for h in hs])
# one-site SU(2): Z = 16 (2 pi^2)^-4 int d^12v e^{-2 b q} ..., slope in log b = 16 (2pi^2)^-4 a/8  (Phi(0)=1)
pr("Z one-site slope 16(2pi^2)^-4 a/8 = %.6f ; 1/(8 pi^2) = %.6f ; PLANTED 1/(4 pi^2) = %.6f"%(16*(2*math.pi**2)**-4*a/8,1/(8*math.pi**2),1/(4*math.pi**2)))

# ---------- G: Gaussian lattice constant per colour, f=-sum' log Delta + (1/2) log V
def f(sides):
    e=[4*np.sin(np.pi*np.arange(n)/n)**2 for n in sides]
    s=0.0; e3=(e[2][:,None]+e[3][None,:]).ravel()
    n0,n1=len(e[0]),len(e[1])
    for i in range(n0//2+1):
        wi=1 if (i==0 or 2*i==n0) else 2
        for j in range(n1//2+1):
            wj=1 if (j==0 or 2*j==n1) else 2
            x=e[0][i]+e[1][j]+e3
            if i==0 and j==0: x=x[1:]
            s+=wi*wj*np.log(x).sum()
    return -s+0.5*math.log(np.prod([float(n) for n in sides]))
Ts=[1,2,4,8,16]
P=[2*f((T,2*T,2*T,2*T))-f((2*T,)*4) for T in Ts]; D=[16*f((T,)*4)-f((2*T,)*4) if T>1 else float('nan') for T in Ts]
pr("G per colour P(T):",[round(float(x),5) for x in P]," T^2 [P(T)-P(2T)]/(3/4):",[round(float(Ts[i]**2*(P[i]-P[i+1])/0.75),3) for i in range(4)])
pr("G per colour D(T):",[round(float(x),5) for x in D]," T^2 [D(T)-D(2T)]/(3/4):",[round(float(Ts[i]**2*(D[i]-D[i+1])/0.75),3) for i in range(1,4)])
def Pspec(T):   # per colour: log 8 + 2 sum_k log coth(omega_k T/2), k on (2T)^3
    n=2*T; e=4*np.sin(np.pi*np.arange(T+1)/n)**2; w=np.full(T+1,2.0); w[0]=w[-1]=1
    k2=e[:,None,None]+e[None,:,None]+e[None,None,:]; W=w[:,None,None]*w[None,:,None]*w[None,None,:]
    k2=k2.ravel()[1:]; W=W.ravel()[1:]; x=np.arcsinh(np.sqrt(k2)/2)*T
    return math.log(8)+2*(W*(np.log1p(np.exp(-2*x))-np.log(-np.expm1(-2*x)))).sum()
PS={T:Pspec(T) for T in (1,2,4,8,16,32,64,96)}
pr("G per colour P(T), spectral:",{T:round(float(x),5) for T,x in PS.items()}," T^2[P(T)-P(2T)]/(3/4), T=8,16,32:",[round(T*T*(PS[T]-PS[2*T])/0.75,3) for T in (8,16,32)])
for bb_ in (20.,):
    dd=kap*l2; pr("G photons (no running), rung b=20, T=32->64: %+.5f (must be >0: the rung fails)"%(1.5*math.log(bb_/(bb_-dd))+PS[64]-PS[32]))
# free photon theory: no running, so the rung must FAIL by (3/2) d/b for T large
b=50.; d=kap*l2
pr("G SU(2), same rung with one-loop matched constant: (3/2)(kappa-c1)log2/b = %.5f <0 ; PLANTED kappa=1.2 c1: %+.5f >0 (rung fails, as it must)"%(1.5*(kap-c1)*l2/b,1.5*(0.2*c1)*l2/b))

# ---------- T: 2D SU(2) torus, Z(A;b)=sum_n (2 I_n(b)/b)^A
from math import lgamma
def logI(nmax,b):
    # Miller recursion
    N=int(nmax+30+3*math.sqrt(40*(b+1))+b); r=np.zeros(N+2); r[N]=1e-300; r[N+1]=0
    L=np.zeros(N+2); a1,a2=0.0,1e-250; out=np.zeros(N+1); sc=0.0; sc_at=np.zeros(N+1)
    for n in range(N,0,-1):
        a0=a1+2*n/b*a2; a1,a2=a2,a0
        if a0>1e200: a1*=1e-200; a2*=1e-200; sc+=200*math.log(10)
        out[n-1]=math.log(a2); sc_at[n-1]=sc
    l=out+sc_at
    m=l[:N].max(); tot=math.exp(l[0]-m)+2*np.exp(l[1:N]-m).sum()
    return l[:nmax+1]-m-math.log(tot)+b
def lZ2(A,b,nm=60):
    nm=int(max(nm,8*math.sqrt(b)+20)); l=logI(nm+1,b)[1:]+math.log(2/b); x=A*l; m=x.max(); return m+math.log(np.exp(x-m).sum())
def P2(T,b): return 2*lZ2(2*T*T,b)-lZ2(4*T*T,b)
worst=-9
for T in (1,2,4,8,16):
    for b in np.arange(0.4,40,0.45):
        worst=max(worst,P2(2*T,b)-P2(T,b-d))
pr("T 2D SU(2): largest value of P(2T;b)-P(T;b-0.172) over T=1..16, b=0.4..40: %.3e (rung holds if <= 0)"%worst)
pr("T 2D SU(2): b=200, T=4: P(2T;b)=%.4f  P(T;b/4)=%.4f (exact continuum map)  PLANTED map b/8: P(2T;b)-P(T;b/8)=%+.4f (must be >0)"%(P2(8,200),P2(4,50),P2(8,200)-P2(4,25)))

# ---------- I: 2D Ising torus (Kaufman), rung with a drop d in K
def lZis(m,n,K):   # m rows (power), n sites
    def g(q):
        c=math.cosh(2*K)**2/math.sinh(2*K)-math.cos(math.pi*q/n); return math.acosh(max(c,1.0))
    odd=[g(2*r+1) for r in range(n)]; ev=[2*K+math.log(math.tanh(K))]+[g(2*r) for r in range(1,n)]
    LC=lambda x: abs(m*x/2)+math.log1p(math.exp(-abs(m*x)))
    LS=lambda x: abs(m*x/2)+math.log(-math.expm1(-abs(m*x))) if abs(m*x)>1e-300 else -1e9
    lc=sum(map(LC,odd)); ls_=sum(map(LS,odd)); ec=sum(map(LC,ev)); es=sum(map(LS,ev)); sg=1 if ev[0]>0 else -1
    M=max(lc,ls_,ec,es)
    s=math.exp(lc-M)+math.exp(ls_-M)+math.exp(ec-M)+sg*math.exp(es-M)
    return m*n/2*math.log(2*math.sinh(2*K))-math.log(2)+M+math.log(s)
import itertools
def brute(m,n,K):
    z=0
    for c in itertools.product((1,-1),repeat=m*n):
        e=sum(c[i*n+j]*(c[((i+1)%m)*n+j]+c[i*n+(j+1)%n]) for i in range(m) for j in range(n)); z+=math.exp(K*e)
    return math.log(z)
pr("I brute 3x4 vs formula:",round(brute(3,4,0.37),10),round(lZis(3,4,0.37),10),"|",round(brute(3,4,0.6),10),round(lZis(3,4,0.6),10))
Kc=0.5*math.log(1+math.sqrt(2))
def PI(T,K): return 2*lZis(T,2*T,K)-lZis(2*T,2*T,K)
dK=0.02
for x in (0.90,1.0,1.03,1.2):
    r=[PI(2*T,x*Kc)-PI(T,x*Kc-dK) for T in (2,4,8,16,32,64)]
    pr("I K/Kc=%.2f rung P(2T;K)-P(T;K-0.02), T=2..64:"%x,[round(z,4) for z in r])
S=4; K0=0.36
ch=[(S*2**j,K0+j*dK) for j in range(8)]
pr("I chain from (4,0.36), drop 0.02: (T,K/Kc,P):",[(T,round(K/Kc,3),round(PI(T,K),4)) for T,K in ch])

# ---------- N: 2D O(N) model, N=infinity, P/N (asymptotically free, massive, exact saddle)
cN=1/(2*math.pi); kN=kap/c1*cN
def eigs(n,m):
    a=4*np.sin(np.pi*np.arange(n//2+1)/n)**2; wa=np.full(n//2+1,2.0); wa[0]=1
    if n%2==0: wa[-1]=1
    b_=4*np.sin(np.pi*np.arange(m//2+1)/m)**2; wb=np.full(m//2+1,2.0); wb[0]=1
    if m%2==0: wb[-1]=1
    return (a[:,None]+b_[None,:]).ravel(),(wa[:,None]*wb[None,:]).ravel()
cache={}
def FN(n,m,b):
    if (n,m) not in cache: cache[(n,m)]=eigs(n,m)
    e,w=cache[(n,m)]; V=n*m; lo,hi=math.log(1e-14),math.log(1e4)
    # solve sum w/(e+M)=bV for M by Newton in log M with bisection guard
    x=math.log(1/(b*V)+1e-12)
    for _ in range(60):
        M=math.exp(x); g=(w/(e+M)).sum()-b*V
        if g>0: lo=x
        else: hi=x
        dg=-(w/(e+M)**2).sum()*M; xn=x-g/dg
        if not lo<xn<hi: xn=0.5*(lo+hi)
        if abs(xn-x)<1e-13: x=xn;break
        x=xn
    M=math.exp(x)
    return 2*V*b+0.5*b*M*V-0.5*(w*np.log(b*(e+M))).sum()
def PN(T,b): return 2*FN(T,2*T,b)-FN(2*T,2*T,b)
dN=kN*l2; mx={}
for T in (2,4,8,16,32,64,128):
    vals=[(PN(2*T,b)-PN(T,b-dN),round(b,2)) for b in np.arange(0.2,2.01,0.1)]
    mx[T]=max(vals)
pr("N O(inf): drop 0.668 c1 log2=%.4f: largest P(2T;b)-P(T;b-d) (per N), and b:"%dN,{T:(float("%.2e"%x[0]),float(x[1])) for T,x in mx.items()})
dF=1.0*cN*l2; dW=1.3*cN*l2
pr("N same with full one-loop drop:",{T:float("%.2e"%max(PN(2*T,b)-PN(T,b-dF) for b in np.arange(0.2,2.01,0.1))) for T in (8,32,64)})
pr("N PLANTED drop 1.3 c1 log2, b=2:",{T:float("%.3e"%(PN(2*T,2.0)-PN(T,2.0-dW))) for T in (8,32,64)},"(must be > 0)")
pr("N weak coupling: b dP/db at T=16:",[round(b*(PN(16,b*1.001)-PN(16,b/1.001))/(b*(1.001-1/1.001)),4) for b in (2.,8.,32.)],"limit 1/2 (zero mode, per N)")
bj=[0.3+j*dN for j in range(10)]
pr("N chain from T=4,b=0.3: (b,P/N):",[(round(b,3),float("%.2e"%PN(4*2**j,b))) for j,b in enumerate(bj[:8])])
# slope of log(length) in b, O(N) at N=infinity: b(m)=int 1/(Delta+m^2)
from math import pi
def bofm(m):   # one integral analytic: int dq/2pi 1/(A-2cos q)=1/sqrt(A^2-4)
    p,w=panels(0,1,400,8); p=pi*p**3; w=w*3*(p/pi)**(2/3)    # clustering at p=0
    A=4+m*m-2*np.cos(p); return float((w/np.sqrt(A*A-4)).sum())
ms=np.exp(np.linspace(math.log(6.0),math.log(1e-3),240)); bs=np.array([bofm(m) for m in ms])
sl=np.diff(-np.log(ms))/np.diff(bs); 
pr("N slope -dlog m/db: at b=%.2f %.2f, b=%.2f %.2f, b=%.2f %.2f ; max %.3f ; one-loop 2 pi=%.3f ; allowed 1.5x=%.3f"%(bs[25],sl[25],bs[80],sl[80],bs[-2],sl[-1],sl.max(),2*pi,3*pi))
pr("N largest slope for b>=0.1: %.2f"%sl[bs[1:]>=0.1].max())
# 4D SU(2): coarse rung T=2->4 from the Monte Carlo table of ../box-number/check_mc.log (statistical errors only)
b2=[1.0,1.5,1.9,2.2,2.6]; d2=[-.26,.68,21.79,26.06,3.74]; e2=[.18,.20,.46,.43,.21]
b4=[2.0,2.2,2.3,2.4,2.6]; d4=[-2.81,-.03,55.58,39.49,6.81]; e4=[3.6,4.68,6.06,4.11,2.37]
def I4(b,d,e,B):
    x=[t for t in b if t<B]+[B]; y=np.interp(x,b,d); er=np.interp(x,b,e); h=np.diff(x); w=np.zeros(len(x)); w[:-1]+=h/2; w[1:]+=h/2
    return float((w*y).sum()),float(np.sqrt(((w*er)**2).sum()))
for nm,dr in (("0.172",.172),("0.2575",.2575),("PLANTED 0.6",.6)):
    x=I4(b4,d4,e4,2.6); y=I4(b2,d2,e2,2.6-dr); pr("M 4D SU(2) rung T=2->4, b=2.6, drop %s: P(4;2.6)=%.1f(%.1f), P(2;2.6-d)=%.1f(%.1f), holds: %s"%(nm,*x,*y,x[0]<=y[0]))
pr("time %.1f s"%(time.time()-t0))
