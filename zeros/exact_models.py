# Exactly computable models: zeros of the partition function in the complex coupling. Floating point / mpmath, no proof.
import numpy as np, mpmath as mp, sys, time
from scipy.special import ive
t0=time.time()
def newton_mp(f,z,it=40,tol=1e-18):
    h=mp.mpf(10)**(-15)
    for _ in range(it):
        a=f(z); d=(f(z+h)-f(z-h))/(2*h)
        if d==0: return None
        s=a/d
        if abs(s)>0.3: s*=0.3/abs(s)
        z-=s
        if abs(s)<tol: return z
    return None
def zeros_grid(f,re,im,maxim=9):
    # local minima of |f'/f|^-1 type indicator on a grid, then Newton
    L=[[None]*len(im) for _ in re]
    for i,x in enumerate(re):
        for j,y in enumerate(im):
            v=f(mp.mpc(x,y)); L[i][j]=(float(mp.log(abs(v))) if v!=0 else -1e9, float(mp.arg(v)))
    out=[]
    def dphi(a,b):
        d=b-a; return (d+np.pi)%(2*np.pi)-np.pi
    for i in range(len(re)-1):
        for j in range(len(im)-1):
            p=[L[i][j][1],L[i+1][j][1],L[i+1][j+1][1],L[i][j+1][1]]
            w=sum(dphi(p[k],p[(k+1)%4]) for k in range(4))/(2*np.pi)
            if abs(w)>0.5:
                z=newton_mp(f,mp.mpc((re[i]+re[i+1])/2,(im[j]+im[j+1])/2))
                if z is not None and z.imag>1e-6 and all(abs(z-o)>1e-6 for o in out): out.append(z)
    return sorted(out,key=lambda z:float(z.imag))
# ---------- (1) 2D SU(2) gauge theory on the n x n torus: Z = sum_k [2 I_k(b)/b]^A, A=n^2
print("## 1. 2D SU(2) Wilson, torus: Z=sum_k (2 I_k(b)/b)^A; scaling form 1+sum q^(k^2-1), q=exp(-t), t=A/(2b)")
mp.mp.dps=30
th=lambda t: mp.nsum(lambda k: mp.exp(-t*(k*k-1)),[1,40]) if False else sum(mp.exp(-t*(k*k-1)) for k in range(1,30))
zt=zeros_grid(th,list(np.linspace(0.02,1.6,40)),list(np.linspace(0.01,4*np.pi/3+4,80)))
zt=sorted(zt,key=lambda z: float(abs(mp.arg(z))))
print("  zeros t of the scaling function, |t| and angle (deg):",[(round(float(abs(z)),3),round(float(mp.arg(z))*180/np.pi,1)) for z in zt[:6]])
for n in (4,8,16):
    A=n*n
    def f(b,A=A):
        r=[mp.besseli(k,b)/mp.besseli(1,b) for k in range(2,14)]
        return 1+sum(x**A for x in r)
    if n>8: continue
    sc=A/ (2*zt[0]) ; 
    z=newton_mp(f,mp.mpc(sc.real,abs(sc.imag)))
    print("  n=%d lowest zero b=%s  scaling prediction %s"%(n,mp.nstr(z,8),mp.nstr(mp.mpc(sc.real,abs(sc.imag)),8)))
# ---------- (2) O(N) with the constraint kept on average (large-N O(N), "spherical"), exact for each n and N
def spherical(n,N,re,im,Kmax=None):
    V=n*n; M=N*V//2
    k=2*np.pi*np.arange(n)/n
    E=(4-2*np.cos(k)[:,None]-2*np.cos(k)[None,:]).ravel()
    ev=[8-e for e in E]*(N//2)
    smax=N*V*max(re)/2; K=Kmax or int(smax*8*1.35+120)
    mp.mp.dps=max(40,int(N*V*0.12)+40)
    h=[mp.mpf(0)]*(K+1); h[0]=mp.mpf(1)
    evm=[mp.mpf(4) - 0 for _ in ()]
    for e in E:
        em=mp.mpf(8)-mp.mpf(float(e))
        for _ in range(N//2):
            if em<1e-13: continue
            for i in range(1,K+1): h[i]+=em*h[i-1]
    c=[h[i]/mp.factorial(M-1+i)*mp.factorial(M-1) for i in range(K+1)]
    def f(b):
        s=N*V*b/2
        return mp.polyval(c[::-1],s)*mp.exp(-8*s)
    return zeros_grid(f,re,im)
print("## 2. O(N) with averaged constraint, 2D torus; weight per N: C0=2 pi, m=sqrt(32) exp(-2 pi b); angle phi=2 pi Im b; [b, |x|=n m, phi deg]")
for n,N in ((2,2),(4,2),(4,4),(8,2)):
    z=spherical(n,N,list(np.linspace(0.1,1.0,28)),list(np.linspace(0.02,0.50,17)))
    rows=[(mp.nstr(q,5),round(float(n*np.sqrt(32)*np.exp(-2*np.pi*float(q.real))),2),round(float(q.imag)*360,1)) for q in z[:7]]
    print("  n=%d N=%d:"%(n,N),rows,"%.0fs"%(time.time()-t0),flush=True)
# ---------- (3) Gross-Neveu type: Z(b)=int dsigma exp(-N V b sigma^2) prod_p (sum sin^2 p + sigma^2)^N
def gn(n,N,re,im,ap=True):
    V=n*n; k=2*np.pi*(np.arange(n)+(0.5 if ap else 0))/n
    E=(np.sin(k)[:,None]**2+np.sin(k)[None,:]**2).ravel()
    mp.mp.dps=60+int(0.25*N*V)
    a=[mp.mpf(1)]
    for e in E:
        for _ in range(N):
            em=mp.mpf(float(e)); b=[mp.mpf(0)]*(len(a)+1)
            for i,v in enumerate(a): b[i]+=em*v; b[i+1]+=v
            a=b
    c=[a[i]*mp.gamma(i+mp.mpf(1)/2)/mp.gamma(mp.mpf(1)/2)/mp.mpf(N*V)**i for i in range(len(a))]
    f=lambda b: mp.polyval(c[::-1],1/b)
    return zeros_grid(f,re,im)
print("## 3. Gross-Neveu type (one global auxiliary field), naive fermions, antiperiodic: C0=pi/2; Re m>0 up to Im b=1.0 (90 deg); predicted crossing of the two saddles at 45 deg, Im b=0.5")
for n,N in ((4,1),(4,4),(8,1),(8,2),(12,1)):
    z=gn(n,N,list(np.linspace(0.6,3.2,36)),list(np.linspace(0.03,1.3,26)))
    print("  n=%d N=%d:"%(n,N),[(mp.nstr(q,5),round(float(q.imag)*90,1)) for q in z[:7]],"%.0fs"%(time.time()-t0),flush=True)
