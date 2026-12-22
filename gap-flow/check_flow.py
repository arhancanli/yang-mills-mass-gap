# Exact-case checks for FLOW.md. Floating point, one process, no Monte Carlo.
import numpy as np, math, time, itertools
from scipy.special import ive, iv
from scipy.sparse.linalg import LinearOperator, eigsh
import mpmath as mp
t0=time.time(); ETA=2.0**-13
def hdr(s): print("\n## %s [%.1fs]"%(s,time.time()-t0),flush=True)
Gstrip=lambda b,h: math.log(1/math.tanh(math.pi*b/(4*h)))   # Green fn of |Im z|<h, pole 0

hdr("1. 1D Ising: gap log coth K against Green function of the strip |Im K|<pi/4")
print(" max |gap - G| on K=0.1..4:",max(abs(math.log(1/math.tanh(K))-Gstrip(K,math.pi/4)) for K in np.linspace(.1,4,40)))

hdr("2. 2D Ising, periodic slices of w sites: dominance region, bound gap>=log(c/sinh2K), flow constant")
def ising(w):
    s=np.array(list(itertools.product([1,-1],repeat=w)),float)
    V=(s*np.roll(s,-1,1)).sum(1); X=s@s.T
    return V,X
def Tis(w,z,VX):
    V,X=VX; e=np.exp(z*V/2); return e[:,None]*np.exp(z*X)*e[None,:]
def gapreal(w,K,VX):
    l=np.linalg.eigvalsh(Tis(w,K,VX)); return math.log(l[-1]/l[-2])
Kc=0.5*math.log(1+math.sqrt(2))
for w in (4,6,8):
    VX=ising(w); nphi=48 if w<8 else 20
    def Mmin(c):
        out=9
        for ph in np.linspace(0,math.pi/2,nphi):
            z=0.5*np.arcsinh(c*np.exp(1j*ph)); a=np.sort(abs(np.linalg.eigvals(Tis(w,z,VX))))[::-1]
            out=min(out,math.log(a[0]/a[1]))
        return out
    cs=np.arange(.3,1.6,.05 if w<8 else .1); c=0
    for x in cs:
        if Mmin(x)>0.02: c=x
        else: break
    worst=min((gapreal(w,K,VX)/math.log(c/math.sinh(2*K)),K) for K in np.linspace(.02,.5*math.asinh(c)-.004,12))
    h=1e-5; m=gapreal(w,Kc,VX); dm=(gapreal(w,Kc+h,VX)-gapreal(w,Kc-h,VX))/(2*h)
    print(" w=%d dominated for |sinh2z|<%.2f; min gap/bound=%.4f at K=%.3f; at Kc m=%.5f (pi/4w=%.5f) dm/dK=%.3f C=-dlogm=%.3f C/w=%.3f"%(w,c,*worst,m,math.pi/4/w,dm,-dm/m,-dm/m/w))
    if w==4:
        for m_t in (16,64):
            for r in (c*.97,1.25*c):
                ph=np.linspace(0,2*math.pi,1601 if m_t<20 else 4801); f=[]
                for p in ph:
                    ev=np.linalg.eigvals(Tis(w,.5*np.arcsinh(r*np.exp(1j*p)),VX)); s=ev/abs(ev).max(); f.append((s**m_t).sum())
                # phase of Tr T^m = m*arg(scale) (positive) + arg f
                f=np.array(f); wind=np.angle(f[1:]/f[:-1]).sum()/(2*math.pi)
                print("   zeros of Tr T^%d in |sinh2z|<%.2f: %d"%(m_t,r,round(wind)))

hdr("3. ratio formula: dlog(delta)/db = E_grad[Q]-E_sq[Q], delta=1-lam2/lam1")
def ratio_check(T,b,h=1e-5):
    def data(x):
        A=T(x); l,U=np.linalg.eigh(A); p=abs(U[:,-1]); return A,l,p,U[:,-2]/p
    A,l,p,f=data(b); J=p[:,None]*A*p[None,:]/l[-1]
    def lJ(x): A,l,p,_=data(x); return np.log(p[:,None]*A*p[None,:]/l[-1]), 1-l[-2]/l[-1]
    a,da=lJ(b+h); c,dc=lJ(b-h); Q=(a-c)/(2*h); d=1-l[-2]/l[-1]
    g=J*(f[:,None]-f[None,:])**2; s=J*(f[:,None]**2+f[None,:]**2)/2
    return (math.log(da)-math.log(dc))/(2*h), (g*Q).sum()/g.sum()-(s*Q).sum()/s.sum(), (g*Q).sum()/g.sum(), (s*Q).sum()/s.sum()
for w in (4,6,8):
    VX=ising(w); print(" Ising w=%d K=Kc: lhs %.6f rhs %.6f  (E_grad %.4f, E_sq %.4f)"%((w,)+ratio_check(lambda K:Tis(w,K,VX),Kc,1e-4)))

hdr("4. 2D SU(2) and U(1) (one site): where is |I_nu(z)|<|I_nu0(z)| for all nu>nu0? strip half-width y1; sectors |arg z|<=th, |z|>=R")
def Mb(nu0,z,N=40):
    a=abs(ive(nu0,z)); return min(np.log(a/np.maximum(abs(ive(nu0+k,z)),1e-300)).min() for k in range(1,N))
for kind in ("SU2","U1"):
    nu0=1 if kind=="SU2" else 0; m=lambda b: math.log(ive(nu0,b)/ive(nu0+1,b)); X=np.concatenate([np.linspace(0,20,2001),np.geomspace(20,3000,1500)])
    y1=0
    for y in np.arange(.05,3,.05):
        if Mb(nu0,X+1j*y)>0: y1=y
        else: break
    row=[]; rr=np.geomspace(.2,3000,1600)
    for deg in (45,60,75,85,88):
        bad=0.
        for e in np.radians(np.linspace(0,deg,60)):
            z=rr*np.exp(1j*e); v=np.min([np.log(abs(ive(nu0,z))/np.maximum(abs(ive(nu0+k,z)),1e-300)) for k in range(1,40)],axis=0)
            if (v<=0).any(): bad=max(bad,rr[v<=0].max())
        row.append("%d deg: R=%.1f, exponent %.3f"%(deg,bad,90/deg))
    print(" %s strip dominated up to |Im z|=%.2f | "%(kind,y1)+" | ".join(row))
    print("   b*(-dlog m/db) at b=1,10,100:"," ".join("%.4f"%(-b*(math.log(m(b*1.0001))-math.log(m(b*.9999)))/(b*.0002)) for b in (1,10,100)))

hdr("5. one-observable flow (F): sup over sizes of D'/(D log 1/D) where D<=2^-13")
mp.mp.dps=60
def logZis(n,M,K):
    sh=mp.sinh(2*K); 
    def g(r):
        if r==0: return 2*K+mp.log(mp.tanh(K))
        return mp.acosh(mp.cosh(2*K)*mp.coth(2*K)-mp.cos(mp.pi*r/n))
    od=[g(2*r+1)*M/2 for r in range(n)]; ev=[g(2*r)*M/2 for r in range(n)]
    P=lambda L,f: mp.fprod([2*f(x) for x in L])
    return n*M*mp.log(2*sh)/2+mp.log((P(od,mp.cosh)+P(od,mp.sinh)+P(ev,mp.cosh)+P(ev,mp.sinh))/2)
def Dis(n,K): return 4*logZis(n,n,K)-logZis(2*n,2*n,K)
for K in (.30,.35,.38,.40,.415):
    m=lambda x: mp.log(mp.coth(x))-2*x; K=mp.mpf(K); h=mp.mpf(10)**-20; res=[]
    for n in (16,24,32,48,64,96,128):
        D=Dis(n,K)
        if D<=ETA: res.append((float((Dis(n,K+h)-Dis(n,K-h))/(2*h)/(D*mp.log(1/D))),n,float(D)))
        if len(res)>=2: break
    C=float(-mp.diff(m,K)/m(K)); print(" Ising K=%.3f sup ratio %.3f (n=%d,D=%.1e) | -dlogm/dK=%.3f, times (Kc-K)=%.3f"%(float(K),*max(res),C,C*(Kc-float(K))))
def D2(kind,b,n):
    nu0,ms=(1,1.) if kind=="SU2" else (0,2.); k=np.arange(nu0,nu0+140); I=ive(k,b); k=k[I>1e-280]; I=I[I>1e-280]
    ip=(ive(np.abs(k-1),b)+ive(k+1,b))/2; r=I/I[0]; g=ip/I-ip[0]/I[0]; mm=np.where(k==nu0,1.,ms); A=n*n
    w1=mm*np.exp(A*np.log(r)); w4=mm*np.exp(4*A*np.log(r))
    return 4*np.log1p(w1[1:].sum())-np.log1p(w4[1:].sum()), 4*A*(w1@g/w1.sum()-w4@g/w4.sum())
for kind in ("SU2","U1"):
    out=[]
    for b in (1,4,16,64,256):
        v=[D2(kind,b,n) for n in range(1,400)]; out.append(b*max(d/(D*math.log(1/D)) for D,d in v if 1e-250<D<=ETA))
    print(" 2D",kind,"b*sup ratio at b=1,4,16,64,256:"," ".join("%.3f"%x for x in out))

hdr("6. 2D O(4), slices of 1 and 2 sites (periodic: double bond), singlet and vector sectors")
NQ,L=220,56; th=np.arange(1,NQ+1)*math.pi/(NQ+1); t=np.cos(th); wq=2/(NQ+1)*np.sin(th)**2
U=np.array([np.sin((l+1)*th)/np.sin(th) for l in range(L+1)])
dU=np.array([((l+2)*U[l-1]-l*(U[l+1] if l<L else 2*t*U[l]-U[l-1]))/(2*(1-t*t)) if l>0 else 0*t for l in range(L+1)])
bas=[];lab=[]
for l in range(L):
    a1,a2=dU[l]/(2*l+2),(l*U[l]-t*dU[l])/(2*l+2)
    if l>0: bas.append((a1,a2)); lab.append((l,l-1))
    bas.append((-a1,U[l]-a2)); lab.append((l,l+1))
F1=np.array([x[0] for x in bas]); F2=np.array([x[1] for x in bas])
def ip(W): return (F1*W)@F1.T+(F2*W)@F2.T+(F1*W*t)@F2.T+(F2*W*t)@F1.T
N0=ip(wq); nr=1/np.sqrt(np.diag(N0)); print(" vector basis orthogonality error %.1e"%abs(nr[:,None]*N0*nr[None,:]-np.eye(len(nr))).max())
lab=np.array(lab)
def TO4(b):
    kap=np.array([iv(l+1,b) for l in range(L+2)]); kap=kap/kap[0]; e=np.exp(b*t-abs(np.real(b)))
    Bs=(U*(wq*e))@U.T; Bv=nr[:,None]*ip(wq*e)*nr[None,:]
    return (Bs*kap[:L+1]**2)@Bs.T, (Bv*(kap[lab[:,0]]*kap[lab[:,1]]))@Bv.T
def m2(b):
    A,B=TO4(b); a=np.linalg.eigvalsh((A+A.T)/2); c=np.linalg.eigvalsh((B+B.T)/2); return math.log(a[-1]/c[-1]), math.log(a[-1]/a[-2])
for b in (.5,1,2,4,8,16):
    h=1e-3*b; m,ms=m2(b); C=-(math.log(m2(b+h)[0])-math.log(m2(b-h)[0]))/(2*h); m1=lambda x: math.log(ive(1,x)/ive(2,x))
    C1=-(math.log(m1(b+h))-math.log(m1(b-h)))/(2*h)
    print(" b=%-4g w=2: m=%.5f (next singlet %.4f) b*C=%.4f | w=1: m=%.5f b*C=%.4f"%(b,m,ms,b*C,m1(b),b*C1))
def Mc(z):
    A,B=TO4(z); a=np.sort(abs(np.linalg.eigvals(A)))[::-1]; c=abs(np.linalg.eigvals(B)).max(); return math.log(a[0]/max(a[1],c))
c=0
for x in np.arange(.4,4,.2):
    if min(Mc(x*np.exp(1j*p)) for p in np.linspace(0,math.pi/2,16))>0.01: c=x
    else: break
print(" w=2 dominated (2 sectors) for |z|<%.1f; gap/log(c/b) at b=.1,.5,1:"%c," ".join("%.3f"%(m2(b)[0]/math.log(c/b)) for b in (.1,.5,1) if b<c))

hdr("7. Hamiltonian virial form, 2D O(4), 2 sites: H=K/b+bV; b dm/db=-m+2 b dV; need dK/(b m)<=(1+Cb)/2")
Ks=np.array([l*(l+2)*1. for l in range(L+1)]); Kv=np.array([(x*(x+2)+y*(y+2))/2. for x,y in lab]); Vs=(U*(wq*2*(1-t)))@U.T; Vv=nr[:,None]*ip(wq*2*(1-t))*nr[None,:]
def Hm(b):
    o=[]
    for Kd,V in ((Ks,Vs),(Kv,Vv)):
        l,X=np.linalg.eigh(np.diag(Kd)/b+b*V); x=X[:,0]; o.append((l[0],(x*x)@Kd/b,b*x@V@x))
    return [o[1][i]-o[0][i] for i in range(3)]
for b in (.5,1,2,4,8,16):
    m,dK,dV=Hm(b); h=1e-4*b; dm=(Hm(b+h)[0]-Hm(b-h)[0])/(2*h); print(" b=%-4g m=%.5f b dm/db=%.6f, -m+2bdV=%.6f; dK/(bm)=%.4f, dV sign %+d"%(b,m,b*dm,-m+2*dV,dK/m,np.sign(dV)))

hdr("8. Theorem A pattern: 2D model of class angles, kernel sum u_j^4 chi_j chi_j; slice of w squares")
def thA(b,w,N):
    x=np.arange(1,N+1)*math.pi/(N+1); q=2/(N+1)*np.sin(x)**2; k=np.arange(1,N+1); u=(ive(k,b)/ive(1,b))**4
    ch=np.sin(np.outer(k,x))/np.sin(x); Kk=np.maximum((ch.T*u)@ch,1e-300); S=np.sqrt(q)[:,None]*Kk*np.sqrt(q)[None,:]
    pot=np.ones((N,)*w)
    for i in range(w):
        sh=[1]*w; j=(i+1)%w; sh[i]=N; sh[j]=N; pot=pot*np.sqrt(Kk).reshape(sh)
    def app(v,par):
        v=v.reshape((N,)*w); v=(v+par*v[(slice(None,None,-1),)*w])/2*pot
        for i in range(w): v=np.moveaxis(np.tensordot(S,v,axes=(1,i)),0,i)
        v=v*pot; return ((v+par*v[(slice(None,None,-1),)*w])/2).ravel()
    r=[]
    for par in (1,-1):
        v0=np.ones((N,)*w)*(1 if par==1 else 1)
        if par==-1: v0=v0*np.cos(x).reshape((N,)+(1,)*(w-1))
        r.append(eigsh(LinearOperator((N**w,)*2,matvec=lambda v:app(v,par),dtype=float),k=1,which="LA",v0=v0.ravel(),tol=1e-9)[0][0])
    return math.log(r[0]/r[1])
bs=(2,4,5,6,7,8,10,12)
for w,N in ((2,20),(3,20),(4,14)):
    ms=[thA(b,w,N) for b in bs]; C=[-(math.log(thA(b*1.01,w,N))-math.log(thA(b*.99,w,N)))/(.02*b) for b in (5,6,7,8,10,12)]
    print(" w=%d m(b=2,4,5,6,7,8,10,12)="%w," ".join("%.2e"%x for x in ms),"| C at 5,6,7,8,10,12:"," ".join("%.2f"%x for x in C))
hdr("9. Ising in a field h (Lee-Yang): gap >= 2h for all K, all w")
for w in (2,4,6,8):
    V,X=ising(w); sp=np.array(list(itertools.product([1,-1],repeat=w)),float).sum(1); lo=[]
    for K in (.2,Kc,.7):
        for h in (1e-3,1e-2,.1,.5,1.5):
            e=np.exp(K*V/2+h*sp/2); l=np.linalg.eigvalsh(e[:,None]*np.exp(K*X)*e[None,:]); lo.append((math.log(l[-1]/l[-2])/(2*h),K,h))
    print(" w=%d min gap/(2h)=%.4f at K=%.3f h=%.3f"%((w,)+min(lo)))
for x in (.25,.5,.6): print(" disc step x=%.2f: factor %.4f, cost per rho %.3f"%(x,1-4/math.pi*math.atan(x**.5),-math.log(1-4/math.pi*math.atan(x**.5))/x))
print("total %.1fs"%(time.time()-t0))
