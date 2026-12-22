# Checks for VARIANCE.md. Floating point / 40-digit arithmetic. Evidence, not proof.
import numpy as np, mpmath as mp, time
from scipy.special import ive
from functools import lru_cache
t0=time.time(); mp.mp.dps=45; ETA=mp.mpf(2)**-13; bad=[]
def hdr(s): print("\n## %s [%.1fs]"%(s,time.time()-t0),flush=True)
def expect(name,ok,want=True):
    print("   %s: %s%s"%(name,"holds" if ok else "FAILS","" if ok==want else "   <-- UNEXPECTED"))
    if ok!=want: bad.append(name)
# ---------- models: F(n,b)=log Z with Z(b=0)=1
def lZis(n,K):
    N=M=n; K=mp.mpf(K); c=mp.cosh(2*K)*mp.coth(2*K)
    g=[mp.acosh(c-mp.cos(mp.pi*l/N)) if l else 2*K+mp.log(mp.tanh(K)) for l in range(2*N)]
    A=mp.mpf(0);B=0;C=0;Dn=1;Sn=1;lA=lB=lC=lD=mp.mpf(0)
    lA=mp.fsum(mp.log(2*mp.cosh(M*g[l]/2)) for l in range(1,2*N,2)); lB=mp.fsum(mp.log(2*mp.sinh(M*g[l]/2)) for l in range(1,2*N,2))
    lC=mp.fsum(mp.log(2*mp.cosh(M*g[l]/2)) for l in range(0,2*N,2)); lD=mp.fsum(mp.log(2*mp.sinh(M*g[l]/2)) for l in range(2,2*N,2))
    s0=2*mp.sinh(M*g[0]/2)
    return N*M*mp.log(2*mp.sinh(2*K))/2-N*M*mp.log(2)+lA+mp.log((1+mp.exp(lB-lA)+mp.exp(lC-lA)+s0*mp.exp(lD-lA))/2)
def lZ1(n,K): return mp.log(1+mp.tanh(mp.mpf(K))**n)+n*mp.log(mp.cosh(mp.mpf(K)))
def lZg(kind,n,b):
    b=mp.mpf(b); A=n*n; I=lambda k: mp.besseli(k,b); s=mp.mpf(0); k=0 if kind=='U1' else 1
    top=None
    while True:
        t=(I(k) if kind=='U1' else 2*I(k)/b)
        lt=A*mp.log(t); top=lt if top is None else top
        w=mp.exp(lt-top)*(2 if (kind=='U1' and k>0) else 1); s+=w
        if w<mp.mpf(10)**-40: break
        k+=1
    return top+mp.log(s)
def ders(F,c,n,b,h=mp.mpf(10)**-9):
    G=lambda x: c*F(n,x)-F(2*n,x); a,m,z=G(b+h),G(b),G(b-h)
    return m,(a-z)/(2*h),(a-2*m+z)/h**2
def border(F,c,n,lo,hi,it=60):
    lo,hi=mp.mpf(lo),mp.mpf(hi)
    for _ in range(it):
        m=(lo+hi)/2
        if c*F(n,m)-F(2*n,m)<ETA: lo=m
        else: hi=m
    return lo
f=lambda x: mp.nstr(x,5)
hdr("1. 2D Ising (Kaufman): D=4F(n)-F(2n) at the border D=2^-13")
Kc=mp.log(1+mp.sqrt(2))/2; rat=[]; dcs=-mp.inf
for n in (8,16,32,64,128):
    k=border(lZis,4,n,.2,Kc,45); d=ders(lZis,4,n,k); rat.append((n,d[2])); L=mp.log(n)
    dc=ders(lZis,4,n,Kc-mp.mpf(10)**-7)
    dcs=max(dcs,dc[2])
    print("n=%3d n(Kc-K*)=%s D'/n=%s D''/n^2=%s D''/(log n)^2=%s | at Kc: D'/n=%s D''/n^2=%s"%(n,f(n*(Kc-k)),f(d[1]/n),f(d[2]/n**2),f(d[2]/L**2),f(dc[1]/n),f(dc[2]/n**2)))
print("fixed K=0.40: D''(n) =",[f(ders(lZis,4,n,.40)[2]) for n in (16,32,64)],"  fixed K=0.48:",[f(ders(lZis,4,n,.48)[2]) for n in (8,16,32)])
r=dict(rat); q=lambda n: r[n]/mp.log(n)**2
print("   (first version of this test used n=8 against n=64 and MISSED the wrong statement: D'' at n=8 is a small-lattice value. Now n=16 against n=128.)")
expect("PLANTED WRONG statement (V), K_2 = C (log n)^2, 2D Ising in the window at the border (ratio n=128 over n=16 must stay below 3)", q(128)<3*q(16), False)
expect("(V) with K_2=0 for 2D Ising exactly at K_c, n>=8 (holds: D''<0 there)", dcs<0)
hdr("2. 1D Ising D=2F(n)-F(2n); 2D SU(2), 2D U(1) D=4F(n)-F(2n)")
for n in (8,64,512):
    k=border(lZ1,2,n,.01,20); d=ders(lZ1,2,n,k); g=[ders(lZ1,2,n,mp.mpf(x)/20)[2] for x in range(2,161)]
    print("1D Ising n=%3d K*=%s D'=%s D''=%s; sup over K in [.1,8] of D''=%s inf=%s"%(n,f(k),f(d[1]),f(d[2]),f(max(g)),f(min(g))))
for kind in ('SU2','U1'):
    F=lambda n,b: lZg(kind,n,b)
    for n in (4,8,16):
        k=border(F,4,n,.05,2*n*n); d=ders(F,4,n,k,mp.mpf(10)**-7); g=[ders(F,4,n,k*mp.mpf(j)/4,mp.mpf(10)**-7)[2] for j in range(1,33)]
        print("2D %s n=%2d b*/n^2=%s n^2 D'=%s n^4 D''=%s ; sup_{b<=8b*} n^4 D''=%s inf=%s"%(kind,n,f(k/n**2),f(d[1]*n**2),f(d[2]*n**4),f(max(g)*n**4),f(min(g)*n**4)))
hdr("3. 4D free scalar, S=(1/2)sum phi^2, coupling t=-M^2: D=16F(n)-F(2n) at the border; free photons: D''=const/b^2")
def spec(n):
    k=np.arange(0,n//2+1); m=np.where((k==0)|(2*k==n),1.,2.); e=4*np.sin(np.pi*k/n)**2
    a=np.add.outer(e,e).ravel(); w=np.outer(m,m).ravel()
    return np.add.outer(a,a).ravel(),np.outer(w,w).ravel()
sp={n:spec(n) for n in (4,8,16,32,64,128)}
def ff(n,M2):
    e,w=sp[n]; x=e+M2; return -.5*np.sum(w*np.log(x)),.5*np.sum(w/x),.5*np.sum(w/x**2)
for n in (4,8,16,32,64):
    lo,hi=1e-6,400.
    dd=lambda M2:[16*a-b for a,b in zip(ff(n,M2),ff(2*n,M2))]
    for _ in range(80):
        m=(lo+hi)/2
        if dd(m)[0]<float(ETA): hi=m
        else: lo=m
    d=dd(hi); v=ff(n,hi)[2]
    print("n=%2d nM*=%.3f D'/n^2=%.4e D''/n^4=%.4e  specific heat Var/n^4=%.4f"%(n,n*hi**.5,d[1]/n**2,d[2]/n**4,v/n**4))
# ---------- 2D Ising transfer matrices
hdr("4. Block against torus, 2D Ising exact: 4[Var_n-Var_2n(S_B)] = D'' + loss, loss=Var_2n(S)-4Var_2n(S_B) >= 4 g(1)")
def spins(w): return 1-2*((np.arange(2**w)[:,None]>>np.arange(w))&1).astype(float)
def Zpat(w,rows):  # rows: list of (Kvert[w], Khor[w]) for each time step: symmetric slab = half hor, vert, half hor supplied by caller
    s=spins(w); M=np.eye(2**w); lg=0.
    for kh,kv in rows:
        M=M*np.exp((s*np.roll(s,-1,1))@kh)[None,:]
        X=M.reshape([2**w]+[2]*w)
        for i in range(w):
            ax=w-i  # bit i is axis w-i (axis 0 is the row index)
            t=np.array([[np.exp(kv[i]),np.exp(-kv[i])],[np.exp(-kv[i]),np.exp(kv[i])]])
            X=np.moveaxis(np.tensordot(X,t,axes=(ax,0)),-1,ax)
        M=X.reshape(2**w,2**w); c=M.max(); M/=c; lg+=np.log(c)
    return lg+np.log(np.trace(M))
def d2(fun,h=.02): return (-fun(2*h)+16*fun(h)-30*fun(0.)+16*fun(-h)-fun(-2*h))/(12*h*h)
def d11(fun,h=.02): # mixed derivative of fun(s,t)
    return (fun(h,h)-fun(h,-h)-fun(-h,h)+fun(-h,-h))/(4*h*h)
res={}
for K in (.25,.40,float(Kc)):
    for n in (3,4,5):
        N=2*n
        uni=lambda W:(lambda t: Zpat(W,[(np.full(W,K+t),np.full(W,K+t))]*W))
        Vn=d2(uni(n)); VN=d2(uni(N))
        # block: columns 0..n, rows 0..n ; faces with weight 1/2
        def blk(t):
            r=[]
            for y in range(N):
                wy=.5 if y in(0,n) else (1. if 0<y<n else 0.)
                kh=np.full(N,K); kh[:n]+=t*wy
                kv=np.full(N,K)
                if y<n: kv[1:n]+=t; kv[0]+=t/2; kv[n]+=t/2
                r.append((kh,kv))
            return Zpat(N,r)
        VB=d2(blk)
        def two(s,t): # adjacent slabs (-1->0) and (0->1), half weight on slices
            r=[]
            for y in range(N):
                h=K+(s/2 if y in(N-1,0) else 0)+(t/2 if y in(0,1) else 0); v=K+(s if y==N-1 else 0)+(t if y==0 else 0)
                r.append((np.full(N,h),np.full(N,v)))
            return Zpat(N,r)
        g1=d11(two); D2=4*Vn-VN; loss=VN-4*VB; res[(K,n)]=(4*(Vn-VB),loss,D2)
        print("K=%.4f n=%d: 4(Var_n-Var_2n(S_B))=%8.3f  D''=%8.3f  loss=%8.3f  loss/n=%.3f  4g(1)=%.3f  loss>=4g1:%s"%(K,n,4*(Vn-VB),D2,loss,loss/n,4*g1,loss>=4*g1-1e-6))
expect("block inequality Var_2n(S_B) >= Var_n(S) - 1 at K=.40 (route (g) of FLOW)", res[(.40,5)][0]/4<=1, False)
for n in (3,4,6,10):
    w=np.array([.5]+[1.]*(n-1)+[.5]); 
    tot=0.
    for p in range(6): tot+=n*n*np.sum(np.outer(w,w)**2)   # plaquette orientation: 2 free directions (n cells each), 2 transverse positions 0..n
    print("4D SU(2), b=0, n=%d: Var_n(S)-Var_2n(S_B) = %.4f ; 1.5 n^3-0.375 n^2 = %.4f"%(n,(6*n**4-tot)/4,1.5*n**3-.375*n*n))
hdr("5. Mutual information: 0 <= log Z_n - n log lambda_1 <= I(x_0;x_{n/2}); min formula; step from b to b+h")
def T(w,K):
    s=spins(w); v=np.exp(.5*K*(s*np.roll(s,-1,1)).sum(1)); return v[:,None]*np.exp(K*(s@s.T))*v[None,:]
def mi(J): nu=J.sum(1); return float(np.sum(J*np.log(J/np.outer(nu,nu))))
rng=np.random.default_rng(1); worst=0; pl=False
def pack(w,n,K):
    t=T(w,K); l,U=np.linalg.eigh(t); l=l[::-1];U=U[:,::-1]; q=(U*(l/l[0])**(n//2))@U.T; z=np.sum(q*q); return t,l,U,q,z,q*q/z
for w,n in ((4,8),(6,12),(8,16)):
    o=[]
    for K in (.2,.3,.40,float(Kc),.48,.6):
        t,l,U,q,z,J=pack(w,n,K); p=np.log(z); I=mi(J); o.append("%.3g/%.3g"%(p,I)); worst=max(worst,p-I); pl|=(p>.5*I+1e-12)
        psi=abs(U[:,0]); Js=np.outer(psi,psi)*q; Js/=Js.sum(); m=mi(Js)+np.sum(Js*np.log(Js/J)); assert abs(m-p)<1e-7*(1+p),(m,p)
        R=J*np.exp(.3*rng.normal(size=J.shape)); R=R+R.T; R/=R.sum(); assert mi(R)+np.sum(R*np.log(R/J))>=p-1e-12
    print("Ising strip w=%d n=%2d  p_inf/I at K=.2,.3,.4,Kc,.48,.6: "%(w,n)," ".join(o))
expect("p_inf <= I on all strips",worst<=1e-10); expect("PLANTED WRONG statement p_inf <= I/2",not pl,False)
th=(np.arange(400)+.5)*np.pi/400; mu=2/np.pi*np.sin(th)**2*np.pi/400
for A in (2.,6.,12.):   # 2D SU(2) heat kernel limit, slices = holonomy classes, total area A
    nu=np.arange(1,60); ch=np.sin(np.outer(th,nu))/np.sin(th)[:,None]; q=(ch*np.exp(-A/2*(nu**2-1)/8))@ch.T
    J=q*q*np.outer(mu,mu); z=J.sum(); J/=z; m=J.sum(1); print("2D SU(2) heat kernel area %4.1f: p_inf=%.4g I=%.4g"%(A,np.log(z),np.sum(J*np.log(np.maximum(J,1e-300)/np.outer(m,m)))))
print("step K -> K+h, w=6: true p_inf(K+h); bound A = I_b + Jensen gap of 2Lambda (surface kept); bound B = surface removed")
def step(w,n,K,h):
    _,_,_,q,z,J=pack(w,n,K); l0=np.linalg.eigvalsh(T(w,K))[-1]; _,l,_,q1,z1,J1=pack(w,n,K+h)
    L2=2*(np.log(q1)-np.log(q)+(n//2)*np.log(l[0]/l0)); jg=lambda P,c: float(np.log(np.sum(P*np.exp(c-np.sum(P*c))))) 
    A=mi(J)+jg(J,L2); m=np.outer(np.ones(len(q)),J.sum(0)); nu=J.sum(1); a=L2@nu-.5*nu@L2@nu
    Jt=J*np.exp(a[:,None]+a[None,:]-2*a.max()); Jt/=Jt.sum(); nn=nu*np.exp(a-a.max()); nn/=nn.sum(); c=L2-a[:,None]-a[None,:]
    i=np.log(J/np.outer(nu,nu)); B=np.sum(Jt*i)-nn@i@nn+jg(Jt,c); return np.log(z1),A,B
for K,n in ((.30,12),(.38,24)):
    for h in (.01,.03,.06): print("  K=%.2f n=%d h=%.2f: true %.4g  A %.4g  B %.4g"%((K,n,h)+step(6,n,K,h))); 
ok=all(step(6,n,K,h)[0]<=min(step(6,n,K,h)[1:])+1e-12 for K,n in((.3,12),(.38,24)) for h in(.01,.03,.06)); expect("both step bounds",ok)
hdr("6. Surface = fidelity susceptibility; I' = 2Cov(H,i), Var(H)=Cov(S_1,S_2) (Ising strips)")
for w,K in ((4,.3),(6,.3),(8,.3),(6,.40)):
    e=1e-5; t=T(w,K); l,U=np.linalg.eigh(t); l=l[::-1];U=U[:,::-1]; tp=(T(w,K+e)-T(w,K-e))/(2*e)
    x=U.T@tp@U[:,0]; chi=np.sum(x[1:]**2/(l[0]-l[1:])**2); g1=np.sum(x[1:]**2)/l[0]**2; n=60; psi=U[:,0]
    def Fc(t_): M=np.linalg.matrix_power(T(w,K+t_)/l[0],n); return np.log(psi@M@psi)
    def Ft(t_): return np.log(np.sum((np.linalg.eigvalsh(T(w,K+t_))/l[0])**n))
    print("w=%d K=%.2f: Var_torus-Var_cylinder=%.5f  2chi_F=%.5f  2g(1)=%.5f  2chi_F/w=%.4f"%(w,K,d2(Ft,.002)-d2(Fc,.002),2*chi,2*g1,2*chi/w))
w,n,K=6,8,.40; e=1e-4
def IL(K): _,l,_,q,z,J=pack(w,n,K); return mi(J),np.log(q)+(n//2)*np.log(l[0]),J
I0,L0,J=IL(K); Ip,Lp,_=IL(K+e); Im,Lm,_=IL(K-e); H=(Lp-Lm)/(2*e); nu=J.sum(1); i=np.log(J/np.outer(nu,nu)); cov=lambda a,b: np.sum(J*a*b)-np.sum(J*a)*np.sum(J*b)
def hv(s,t): 
    M=np.linalg.matrix_power(T(w,K+s),n//2)@np.linalg.matrix_power(T(w,K+t),n//2); return np.log(np.trace(M))
print("I'=%.6f 2Cov(H,i)=%.6f ; Var(H)=%.5f Cov(S1,S2)=%.5f ; Cauchy-Schwarz bound %.4f"%((Ip-Im)/(2*e),2*cov(H,i),cov(H,H),d11(hv,.003),2*(cov(H,H)*cov(i,i))**.5))
hdr("7. One-torus test: converse bound, and I' at the border I=1/100 (2D Ising, square torus, must fail; 2D SU(2), torus n x 2n, must pass)")
okc=True
for w,m,K in ((4,4,.3),(6,6,.3),(8,8,.35),(6,6,.44),(8,4,.5)):   # torus circumference 2m, slices at distance m
    t=T(w,K); l,U=np.linalg.eigh(t); l=l[::-1]/l[-1]; U=U[:,::-1]; q=(U*l**m)@U.T; z=np.sum(q*q); J=q*q/z; I=mi(J)
    a=np.diag(q)/U[:,0]**2; nu=J.sum(1); r=np.sum(l[1:]**m); B1=2*nu@np.log(a); B2=2*(r+r*r*np.log(a.max())); okc&=(I<=B1+1e-12 and B1<=B2+1e-12)
    print("   w=%d m=%d K=%.2f: I=%.4g <= 2E log a=%.4g <= 2(r+r^2 max log a)=%.4g"%(w,m,K,I,B1,B2))
expect("converse chain of Theorem 3(c)",okc)
def IT(w,n,K):
    t=T(w,K); l,U=np.linalg.eigh(t); l=l[::-1]/l[-1]; U=U[:,::-1]; q=(U*l**(n//2))@U.T; return mi(q*q/np.sum(q*q))
def IS(n,b):  # 2D SU(2) Wilson, torus n x 2n, half area n^2
    nn=np.arange(1,80); r=ive(nn,b)/ive(1,b); r=np.where(r>1e-300,r,0.); q=(ch2*r**(n*n))@ch2.T; J=q*q*np.outer(mu,mu); J/=J.sum(); m=J.sum(1); ok=J>0; return float(np.sum(J[ok]*np.log(J[ok]/np.outer(m,m)[ok])))
ch2=np.sin(np.outer(th,np.arange(1,80)))/np.sin(th)[:,None]
def bord(f,lo,hi,it=22):
    for _ in range(it):
        m=(lo+hi)/2
        if f(m)<.01: lo=m
        else: hi=m
    return lo
ri=[]
for n in (4,6,8,10):
    fI=lambda K: IT(n,n,K)
    k=bord(fI,.05,.44); e=1e-3; d=(fI(k+e)-fI(k-e))/(2*e); ri.append((n,d)); print("   2D Ising square torus n=%2d: K_I=%.4f n(Kc-K_I)=%.3f I'=%.4f I'/n=%.4f I'/log n=%.4f"%(n,k,n*(float(Kc)-k),d,d/n,d/np.log(n)))
expect("PLANTED WRONG statement I' <= C log n for 2D Ising at the border (I'/log n must not increase n=6,8,10)", ri[3][1]/np.log(10)<=ri[1][1]/np.log(6), False)
for n in (4,8,16):
    fI=lambda b: IS(n,b); k=bord(fI,.02*n*n,2.*n*n); e=1e-3*k; d=(fI(k+e)-fI(k-e))/(2*e); print("   2D SU(2) n=%d: b_I/n^2=%.4f  n^2 I'=%.4f"%(n,k/n**2,d*n*n))
hdr("END"); print("RESULT unexpected:",bad if bad else "none")
