# Referee 1 on VARIANCE.md: own test program (nothing imported from check_variance.py). One process, about a minute.
import os
os.environ.setdefault("OMP_NUM_THREADS","2"); os.environ.setdefault("VECLIB_MAXIMUM_THREADS","2")
import numpy as np, mpmath as mp, time, itertools
t0=time.time(); bad=[]; rng=np.random.default_rng(7)
def hdr(s): print("\n## %s [%.1fs]"%(s,time.time()-t0),flush=True)
def must(name,ok): 
    print("   [%s] %s"%("ok" if ok else "UNEXPECTED",name))
    if not ok: bad.append(name)
def plant(name,holds): must("planted wrong: "+name+" -> "+("NOT caught" if holds else "rejected"),not holds)

# ---------- models: symmetric positive kernel T(b) with derivative T'(b); osc = oscillation of log T in ONE slice, per unit b
class M:
    def __init__(s,name,V,A,maps,osc):   # T = e^{bV/2} mean_g exp(b A_g) e^{bV/2};  A_g(x,y) = temporal action
        s.name,s.V,s.A,s.osc=name,V,A,osc
    def T(s,b,der=False):
        e=np.exp(b*s.V/2); Q=sum(np.exp(b*a) for a in s.A)/len(s.A); T=e[:,None]*Q*e[None]/len(s.V)
        if not der: return T
        dQ=sum(a*np.exp(b*a) for a in s.A)/len(s.A)
        return T,(s.V[:,None]+s.V[None])/2*T+e[:,None]*dQ*e[None]/len(s.V)
def spin(w,q=2):
    x=np.array(list(itertools.product(range(q),repeat=w))) if q**w<5000 else None
    d=(lambda u,v:np.where(u==v,1.,-1. if q==2 else 0.))
    V=sum(d(x[:,i],x[:,(i+1)%w]) for i in range(w)); A=sum(d(x[:,None,i],x[None,:,i]) for i in range(w))
    r=2. if q==2 else 1.
    return M("%s w=%d"%("Ising" if q==2 else "Potts3",w),V,[A],None,w*r/2+w*r)
def z2gauge():   # 3D Z_2 gauge theory, slice 2x2: 8 links, temporal links averaged (gauge average)
    L=2; S=[(i,j) for i in range(L) for j in range(L)]; lid={(s,m):2*k+m for k,s in enumerate(S) for m in(0,1)}
    x=np.array(list(itertools.product([1.,-1.],repeat=8))); sh=lambda s,m:((s[0]+(m==0))%L,(s[1]+(m==1))%L)
    V=sum(x[:,lid[s,0]]*x[:,lid[sh(s,0),1]]*x[:,lid[sh(s,1),0]]*x[:,lid[s,1]] for s in S)
    A=[]
    for g in itertools.product([1.,-1.],repeat=4):
        G=dict(zip(S,g)); A.append(sum(G[s]*G[sh(s,m)]*x[:,None,lid[s,m]]*x[None,:,lid[s,m]] for s in S for m in(0,1)))
    return M("Z2 gauge 3D slice 2x2",V,A,None,4*2/2+8*2)
def kl(p,q):
    m=p>0; return float(np.sum(p[m]*np.log(p[m]/q[m])))
def pack(T,n):
    l,U=np.linalg.eigh(T); l=l[::-1];U=U[:,::-1]; psi=np.abs(U[:,0]); K=(U*l**(n//2))@U.T; K=np.maximum(K,1e-300)
    Z=float(np.sum(K*K)); J=K*K/Z; nu=J.sum(1); Js=psi[:,None]*psi[None]*K/l[0]**(n//2); r=np.clip(l/l[0],0,None)
    return dict(l=l,psi=psi,K=K,Z=Z,J=J,nu=nu,Js=Js,h=float(np.log(Z/l[0]**n)),t=lambda m:float(np.sum(r[1:]**m)))
def I_of(P): return kl(P,np.outer(P.sum(1),P.sum(0)))
models=[(spin(5),(.2,.4,.6)),(spin(4,3),(.5,.9,1.1)),(z2gauge(),(.2,.5,.8))]

hdr("1. Theorem 3(a): identity for trial laws, inequality; 3(c) chain and its constant")
err=0;ineq=1;plA=[];plB=[];plC=[];chain=True;c27=c72=True;plr=[];tab=[]
for m,bs in models:
    for b in bs:
        for n in(2,4,8,12):
            T=m.T(b); p=pack(T,n); N=len(T); J,Js,nu,ps2,h=p['J'],p['Js'],p['nu'],p['psi']**2,p['h']
            tr=[J,Js,np.outer(nu,nu),np.diag(ps2)]                                  # tr[3]: diagonal law (zero off the diagonal)
            R=rng.gamma(.05,size=(N,N))+1e-280; tr.append((R+R.T)/np.sum(R+R.T))     # rough symmetric law
            R=rng.gamma(.3,size=(N,N))*(rng.random((N,N))<.1); tr.append(R/R.sum())  # NOT symmetric, 90 per cent zeros
            for P in tr:
                a,c=P.sum(1),P.sum(0); br=2*kl(P,Js)-kl(a,ps2)-kl(c,ps2); L=I_of(P)+kl(P,J)
                err=max(err,abs(L-h-br)/(1+abs(L))); ineq=min(ineq,br); plA.append(abs(L-h-br/2)<1e-6)
            I=I_of(J); eq=I_of(Js)+kl(Js,J)-h; err=max(err,abs(eq)); ineq=min(ineq,I-h)
            mm=n//2; r=p['t'](mm); plB.append(np.log1p(r)<=I+1e-12); plC.append(h<=I/2+1e-12)
            la=np.log(np.diag(p['K'])/(p['l'][0]**mm*ps2)); e1=2*float(nu@la); osc=m.osc*b
            dens=nu/ps2; l2=max(p['l'][1],0)/p['l'][0]
            chain&=bool(I<=e1+1e-10 and np.all(dens<=1+l2**mm*(np.exp(la)-1)+1e-9) and e1<=2*(r+la.max()*r*r)+1e-9)
            c72&=bool(la.max()<=8*osc+1e-9 and np.abs(np.log(J/np.outer(nu,nu))).max()<=8*osc+1e-6); c27&=bool(la.max()<=3*osc+1e-9)
            plr.append(I<=p['t'](n)+1e-12)
            if n==8: tab.append("%s b=%.1f: log(1+t)=%.3g I=%.3g 2(r+osc r^2)=%.3g max log a/osc=%.2f"%(m.name,b,h,I,2*(r+8*osc*r*r),la.max()/osc))
print("\n".join("   "+x for x in tab)); print("   largest defect of the identity %.1e; smallest bracket or I-log(1+t) %.1e"%(err,ineq))
must("identity for 6 trial laws x 36 cases, also non-symmetric and with zeros",err<1e-7)
must("0 <= bracket, log(1+t) <= I",ineq>-1e-9); must("chain of 3(c): I <= 2E log a, density bound, 2[r + max(log a) r^2]",chain)
must("sup log a and sup|i| <= 8 osc (= 72 b|w| in 4D)",c72); must("referee: sup log a <= 3 osc already (= 27 b|w| in 4D)",c27)
plant("bracket without the factor 2",all(plA)); plant("log(1+t(n/2)) <= I (wrong circumference)",all(plB)); plant("log(1+t) <= I/2",all(plC)); plant("I <= t(n)",all(plr))

hdr("2. Theorem 3(d) and (f)")
e=0;p1=[];p2=[];f1=f2=True;pf=[];gain=[]
for m,bs in models:
    for b in bs:
        n=8;h=2e-3
        fI=lambda x:I_of(pack(m.T(x),n)['J']); num=(-fI(b+2*h)+8*fI(b+h)-8*fI(b-h)+fI(b-2*h))/(12*h)
        T,dT=m.T(b,True); P=[np.eye(len(T))]
        for _ in range(3): P.append(P[-1]@T)
        dK=sum(P[j]@dT@P[3-j] for j in range(4)); K=P[3]@T; Z=np.sum(K*K); J=K*K/Z; nu=J.sum(1); i=np.log(J/np.outer(nu,nu)); H=dK/K
        cov=lambda f,g:float(np.sum(J*f*g)-np.sum(J*f)*np.sum(J*g)); ex=2*cov(H,i)
        e=max(e,abs(num-ex)/(1e-3+abs(ex)),abs(cov(H,H)-(np.sum(dK*dK)/Z-(np.sum(dK*K)/Z)**2))/cov(H,H)); must0=abs(ex)<=2*(cov(H,H)*cov(i,i))**.5+1e-12
        f1&=must0; p1.append(abs(num-ex/2)<1e-4*(1+abs(ex))); p2.append(abs(num-2*cov(H+(m.V[:,None]+m.V[None])/2,i))<1e-4*(1+abs(ex)))
        for hh in(.02,.1):
            q=pack(m.T(b+hh),n); Lam=np.log(q['K']/K); s=H.shape[0]
            u=(Lam@nu); mean=float(nu@u)
            for a in(np.zeros(s),2*(u-mean/2),rng.normal(size=s)):
                Jt=J*np.exp(a[:,None]+a[None]); Jt/=Jt.sum(); nn=nu*np.exp(a); nn/=nn.sum(); c=2*Lam-a[:,None]-a[None]
                br=np.log(np.sum(Jt*np.exp(c)))-np.sum(Jt*c); R=np.sum(Jt*i)-np.sum(np.outer(nn,nn)*i); f2&=bool(q['h']<=R+br+1e-9 and abs(br-kl(Jt,q['J']))<1e-7)
                pf.append(q['h']<=np.sum(Jt*c)*0+R-np.log(np.sum(np.outer(nn,nn)*np.exp(i)))*0-br+1e-9); gain.append(R+br)
must("I' = 2Cov(H,i) against 4th-order differences, Var H = Cov(S1,S2): largest relative error %.1e"%e,e<1e-5)
must("|I'| <= 2 (Var H Var i)^(1/2)",f1); must("(f) for a = 0, a = optimal, a = random; last bracket = KL(J~||J_{b+h})",f2)
plant("I' = Cov(H,i)",all(p1)); plant("H with full instead of half weight on the two cuts",all(p2)); plant("(f) with the sign of the last bracket reversed",all(pf))

hdr("3. Theorem 3(b): 4D free scalar, exact. I = sum_k log((1+q)/(1-q)), q = exp(-n w_k), torus n x (2n)^3")
def om(w,M2):
    ks=[4*np.sin(np.pi*np.arange(x)/x)**2 for x in w]; s=M2+ks[0][:,None,None]+ks[1][None,:,None]+ks[2][None,None,:]; return 2*np.arcsinh(np.sqrt(s)/2).ravel()
def lt(n,w,M2): return float(np.sum(-np.log1p(-np.exp(-n*om(w,M2)))))     # log(1+t)
def Is(n,w,M2): q=np.exp(-n*om(w,M2)); return float(np.sum(np.log1p(q)-np.log1p(-q)))
# check of the Gaussian formula against the covariance on a circle
n=8;x=om((3,3,3),.1)[5]; m2=(2*np.sinh(x/2))**2; pp=2*np.pi*np.arange(n)/n; C=lambda j:np.mean(np.cos(pp*j)/(m2+2-2*np.cos(pp))); rho=C(n//2)/C(0)
must("mode formula: -1/2 log(1-rho^2) = log((1+q)/(1-q))",abs(-.5*np.log(1-rho**2)-np.log((1+np.exp(-n*x))/(1-np.exp(-n*x))))<1e-10)
def solve(n,c):
    lo,hi=1e-12,1e6   # run 1 had 60 here: the root for n=2 lies above it
    for _ in range(90):
        md=(lo*hi)**.5
        if Is(n,(2*n,)*3,md)>c: lo=md
        else: hi=md
    return hi
ok=True;ok1=True;rat=[]
for n in(2,4,8):
    M2=solve(n,.01); s=np.expm1(lt(n,(2*n,)*3,M2)); row=[]
    for k in(1,2) if n<8 else(1,):
        L=n*2**k; tk=np.expm1(lt(L,(2*L,)*3,M2)); bd=(.91)**(2**k)/90; row.append("t(%d)=%.2e<=%.2e"%(L,tk,bd)); ok&=tk<=bd
    u=np.expm1(lt(n,(2*n,2*n,2*n),M2)); v=np.expm1(lt(n,(4*n,2*n,2*n),M2)); ok1&=v<=2*u*(1+2*u); w4=np.expm1(lt(n,(4*n,)*3,M2)); ok1&=w4<=9.4*s; rat.append(w4/s)
    print("   n=%d: I=1/100 at nM=%.3f, t=%.6f (<= 0.0101), "%(n,n*M2**.5,s)+", ".join(row)+", t(n;(4n)^3)/t(n;(2n)^3)=%.3f"%(w4/s)); ok&=s<=.0101
must("I <= 1/100 on n x (2n)^3 gives the stated bounds at 2n, 4n",ok); must("one side: t <= 2u(1+2u); three sides: factor <= 9.4 (measured up to %.3f)"%max(rat),ok1)
plant("factor for three sides 7.5 instead of 9.4",max(rat)<=7.5)
Rn=[]
for n in(4,8,16,32):
    M2=solve(n,.01); d=M2*1e-4; Rn.append(((Is(n,(2*n,)*3,M2-d)-Is(n,(2*n,)*3,M2+d))/(2*d)))
print("   dI/db (b=-M^2) at I=1/100, n=4,8,16,32: "+", ".join("%.4g"%x for x in Rn)+"; divided by n^2: "+", ".join("%.3g"%(x/n/n) for x,n in zip(Rn,(4,8,16,32))))
plant("I' <= C log n for the 4D free scalar (ratio n=32 to n=8 below 2 log32/log8)",Rn[3]/Rn[1]<2*np.log(32)/np.log(8))

row=[]                # document: at the border D = eta, nM* = 14.6, D' = 3.75e-6 n^2, D'' = 1.24e-7 n^4
F=lambda n,M2:float(np.sum(-n*om((n,)*3,M2)/2-np.log1p(-np.exp(-n*om((n,)*3,M2)))))
Fp=lambda n,M2:(lambda o:float(np.sum(n/np.tanh(n*o/2)/(4*np.sinh(o)))))(om((n,)*3,M2))
for n in(16,32,64):
    a,b_=5./n,30./n
    for _ in range(34):
        c=(a+b_)/2
        if 16*F(n,c*c)-F(2*n,c*c)>2.**-13: a=c
        else: b_=c
    g=lambda x:16*Fp(n,x)-Fp(2*n,x); c2=a*a; hh=2e-3*c2; row.append((n,n*a,g(c2)/n**2,(g(c2-hh)-g(c2+hh))/(2*hh)/n**4))
print("   free scalar border D=eta: "+"; ".join("n=%d nM=%.3f D'/n^2=%.3e D''/n^4=%.3e"%x for x in row)); must("document's border numbers for the 4D scalar",abs(row[-1][3]/1.24e-7-1)<.02 and abs(row[-1][2]/3.75e-6-1)<.02)
# exact SU(2) example: 2D Wilson action, torus n x 2n, K = sum_j (c_j/c_0)^(n^2) chi_j chi_j
from scipy.special import ive
xg,wg=np.polynomial.legendre.leggauss(160); th=(xg+1)*np.pi/2; wt=wg*np.pi/2*2/np.pi*np.sin(th)**2; chi_=np.array([np.sin((j+1)*th)/np.sin(th) for j in range(60)])
def su2(n,b,r=1.):
    c=ive(np.arange(1,61),b)/ive(1,b); K=np.maximum((chi_.T*c**(n*n))@chi_,1e-300); J=K*K*wt[:,None]*wt[None]; J/=J.sum(); return I_of(J),float(np.sum(c[1:]**(2*n*n)))
row=[]
for n in(4,8,16):
    lo,hi=.01*n*n,5.*n*n
    for _ in range(45):
        c=(lo+hi)/2
        if su2(n,c)[0]<.01: lo=c
        else: hi=c
    d=1e-3*lo; row.append((n,lo/n**2,n*n*(su2(n,lo+d)[0]-su2(n,lo-d)[0])/(2*d),su2(n,lo)[1],su2(2*n,lo)[1]))
print("   2D SU(2) Wilson at I=1/100: "+"; ".join("n=%d b/n^2=%.4f n^2 I'=%.4f t(n)=%.5f t(2n)=%.1e"%x for x in row)); must("2D SU(2): test passes, I' ~ 0.0924/n^2, t <= 0.0101, t(2n) small",abs(row[-1][2]-.0924)<2e-3 and all(x[3]<=.0101 and x[4]<1e-6 for x in row))

hdr("4. Thresholds: which I must not be accepted")
def kauf(n,m,K):      # n = slice, m = circumference; returns log Z, log lambda_1
    c=mp.cosh(2*K)*mp.coth(2*K); g=[2*K+mp.log(mp.tanh(K))]+[mp.acosh(c-mp.cos(mp.pi*l/n)) for l in range(1,2*n)]
    od,ev=g[1::2],g[0::2]; lp=lambda f,v:mp.fsum(mp.log(f(x)) for x in v)
    C=lambda x:2*mp.cosh(m*x/2); Sh=lambda x:2*mp.sinh(m*x/2)
    A=mp.mpf(n*m)/2*mp.log(2*mp.sinh(2*K)); a1=lp(C,od); s=1+mp.exp(lp(Sh,od)-a1)+mp.exp(lp(C,ev)-a1)
    sg=mp.sign(ev[0]); e0=abs(ev[0]); s+=(sg*mp.exp(lp(Sh,[e0]+ev[1:])-a1) if e0>mp.mpf(10)**-35 else 0)
    return A+a1+mp.log(s/2), mp.mpf(n)/2*mp.log(2*mp.sinh(2*K))+mp.fsum(od)/2
mp.mp.dps=40; Kc=mp.log(1+mp.sqrt(2))/2
def tn(n,w,K): z,l=kauf(w,n,K); return float(mp.exp(z-n*l)-1)
T=spin(4).T(.35); must("Kaufman against dense: t(6;4) at K=.35",abs(tn(6,4,mp.mpf(.35))-pack(T,6)['t'](6))<1e-9)
def Idense(w,n,K):   # w up to 10 without eigenvectors
    x=1-2*((np.arange(2**w)[:,None]>>np.arange(w))&1).astype(float); V=np.sum(x*np.roll(x,1,1),1); T=np.exp(K*V/2)[:,None]*np.exp(K*(x@x.T))*np.exp(K*V/2)[None]; T/=T.sum()**.5
    A=T
    for _ in range(n//2-1): A=A@T
    J=A*A; J/=J.sum(); return I_of(J)
crit=[(n,Idense(2*n,n,float(Kc)),tn(n,2*n,Kc)) for n in(2,4)]; crit.append((6,Idense(12,6,float(Kc)),tn(6,12,Kc)))
far=[tn(n,2*n,Kc) for n in(16,64)]
print("   2D Ising AT K_c, torus n x 2n: "+"; ".join("n=%d I=%.4f t=%.4f"%x for x in crit)+"; t(16),t(64) = %.4f, %.4f"%tuple(far))
c2=max(x[1] for x in crit); must("critical I stays far above 1/100",min(x[1] for x in crit)>.2)
plant("threshold I <= %.2f (met by critical 2D Ising at every size) gives t(2^k n) -> 0"%(np.ceil(c2*20)/20+.05),far[1]<.5*crit[0][2])
two=np.eye(2)/2; must("two exact vacua, any dimension: t = 1 at every size, I = log 2 = %.4f, log(1+t) = I"%I_of(two),abs(I_of(two)-np.log(2))<1e-12)
plant("threshold I <= 0.7 in d = 4 (two vacua, Z = 2 exp(cV), T >= 0, symmetric sides, t = 1 for ever)",1.<.5)
lim=np.log(1+1/90); print("   largest I accepted by the proof: log(1+1/90) = %.5f; 1/100 is inside"%lim); must("e^(1/100)-1 = %.6f <= 0.0101 < 1/90"%np.expm1(.01),np.expm1(.01)<=.0101<1/90)

hdr("5. Theorem 1, 2: border steps, 2D Ising (Kaufman, 40 digits), D = 4F_n - F_2n")
eta=mp.mpf(2)**-13
D=lambda n,K:4*kauf(n,n,K)[0]-kauf(2*n,2*n,K)[0]
def d2(n,K,h=mp.mpf(10)**-9): a,b_,c=D(n,K-h),D(n,K),D(n,K+h); return a if False else (float((c-a)/(2*h)),float((c-2*b_+a)/h**2))
def bord(n,a,b_):
    for _ in range(26):
        m=(a+b_)/2
        if D(n,m)<eta: a=m
        else: b_=m
    return (a+b_)/2
Ks={};st=True;fac=[];q={}
lo=mp.mpf('.1')
for n in(8,16,32,64):
    Ks[n]=bord(n,lo,Kc); lo=Ks[n]; q[n]=d2(n,Ks[n])
    if n>8:
        a=Ks[n//2]; d=D(n,a); K2=max(d2(n,a+(Ks[n]-a)*mp.mpf(j)/6)[1] for j in range(-1,7)); step=float(Ks[n]-a); bnd=(float(eta)**.5-float(d)**.5)*(2/K2)**.5
        st&=step>=bnd; fac.append(step/bnd)
print("   n(Kc-K*), D''/n^2, D''/log^2 n at the border: "+"; ".join("%d: %.4f %.3e %.3f"%(n,n*float(Kc-Ks[n]),q[n][1]/n**2,q[n][1]/np.log(n)**2) for n in Ks))
print("   D''/n^2 at K_c, n=32: %.4f"%(d2(32,Kc)[1]/32**2)); must("window step >= (sqrt eta - sqrt d)(2/K_k)^(1/2); measured/bound "+", ".join("%.2f"%x for x in fac),st)
# run 1 planted a factor 3 here and did not catch it: in 2D Ising the bound is far from sharp (ratio 6.6 to 7.5). It is sharp for a parabola:
dd,KK=.297*float(eta),5.; xx=(float(eta)**.5-dd**.5)*(2/KK)**.5; par=lambda x:(dd**.5+(KK/2)**.5*x)**2
must("step bound is attained by D = (sqrt d + sqrt(K/2) x)^2, constant %.4f >= 0.643"%(xx*(KK/float(eta))**.5),abs(par(xx)-float(eta))<1e-15 and xx*(KK/float(eta))**.5>=.643)
plant("step constant 0.66 instead of 0.643",par(.66*(float(eta)/KK)**.5)<=float(eta)); plant("(V), D'' <= C log^2 n in the window (n=16 to 64, factor 2)",q[64][1]/np.log(64)**2<=2*q[16][1]/np.log(16)**2)
K0=Ks[8]; print("   Theorem 1(ii): at K*(8), D'' at n=16,32,64,128: "+", ".join("%.2e"%d2(n,K0)[1] for n in(16,32,64,128))); must("derivative at the border of n_0 falls faster than n^-6 from 32 to 128",abs(d2(128,K0)[1])<4**-6*abs(d2(32,K0)[1]))
f=lambda K:mp.log(2*mp.cosh(2*K)**2)/2+mp.quad(lambda x:mp.log(1+mp.sqrt(1-(2*mp.sinh(2*K)/mp.cosh(2*K)**2)**2*mp.sin(x)**2)),[0,mp.pi/2])/mp.pi
K1=mp.mpf('.35'); ser=kauf(8,8,K1)[0]/64-mp.fsum(D(8*2**j,K1)/(mp.mpf(4)**(j+1)*64) for j in range(4)); must("telescoped series of Theorem 4 = Onsager free energy (diff %.1e)"%float(abs(ser-f(K1))),abs(ser-f(K1))<1e-9)

hdr("6. Section 3.1: torus against cylinder; count at b = 0")
ok=True;pl=[]
for m,b in((spin(4,3),.6),(spin(5),.3),(z2gauge(),.4)):
    T,dT=m.T(b,True); l,U=np.linalg.eigh(T); l0=l[-1]; psi=U[:,-1]; d=U.T@dT@psi; chi=np.sum(d[:-1]**2/(l0-l[:-1])**2); g=[np.sum(d[:-1]**2*l[:-1]**(s-1))/l0**(s+1) for s in range(1,400)]
    mm=40;h=.01;D2=lambda F:(-F(2*h)+16*F(h)-30*F(0)+16*F(-h)-F(-2*h))/(12*h*h)
    FT=lambda s:np.log(np.sum((np.linalg.eigvalsh(m.T(b+s))/l0)**mm)); FC=lambda s:np.log(psi@np.linalg.matrix_power(m.T(b+s)/l0,mm)@psi)
    df=D2(FT)-D2(FC); print("   %s: Var_torus-Var_cyl=%.6f, 2chi_F=%.6f, 2 sum t g(t)=%.6f, 2g(1)=%.4f"%(m.name,df,2*chi,2*sum((k+1)*x for k,x in enumerate(g)),2*g[0]))
    ok&=abs(df-2*chi)<1e-4*chi and abs(chi-sum((k+1)*x for k,x in enumerate(g)))<1e-6*chi and chi>=g[0]-1e-12; pl.append(abs(df-chi)<1e-3*chi)
must("difference = 2chi_F = 2 sum t g(t), chi_F >= g(1)",ok); plant("difference = chi_F",all(pl))
def cnt(n):   # enumerate base points of all plaquettes meeting the closed block [0,n]^4, weight 1/2 per face containing the plaquette
    s=0.
    for mu,nu in itertools.combinations(range(4),2):
        for x in itertools.product(range(n+1),repeat=4):
            if x[mu]==n or x[nu]==n: continue
            w=1.
            for r in range(4):
                if r not in(mu,nu) and x[r] in(0,n): w/=2
            s+=w*w
    return (6*n**4-s)/4
must("4D SU(2), b=0: count = 1.5n^3 - 0.375n^2 for n=2,3,4,5",all(abs(cnt(n)-1.5*n**3+.375*n*n)<1e-9 for n in(2,3,4,5)))

hdr("7. Theorem 4: energy against entropy in d dimensions (support for the quoted theorem beyond its d = 3 sketch)")
# period-2 patterns of ordered plaquettes; rank per cell of the flatness constraints at a generic Bloch momentum. Ordered phase: rank/(number)= 2/d of ... value V(O)=rank(O) - (r_all/|all|)|O| must be > 0 unless O is empty or full
def bloch(d,k):
    cells=list(itertools.product((0,1),repeat=d)); ix={c:i for i,c in enumerate(cells)}; N=len(cells); rows=[];tag=[]
    for mu,nu in itertools.combinations(range(d),2):
        for c in cells:
            r=np.zeros(d*N,complex)
            def add(c,sh,m,sg):
                y=list(c);ph=0
                if sh is not None:
                    y[sh]+=1
                    if y[sh]==2: y[sh]=0;ph=k[sh]
                r[ix[tuple(y)]*d+m]+=sg*np.exp(1j*ph)
            add(c,None,mu,1);add(c,mu,nu,1);add(c,nu,mu,-1);add(c,None,nu,-1); rows.append(r); tag.append((mu,nu)+tuple(c[r_] for r_ in range(d) if r_ not in(mu,nu)))
    return np.array(rows),tag
for d in(2,3,4):
    B,tag=bloch(d,rng.random(d)*6.28); cls=sorted(set(tag)); C=[np.array([i for i,t in enumerate(tag) if t==c]) for c in cls]; full=np.linalg.matrix_rank(B); den=full/len(B); best=9e9;cnt_=0
    def val(on): 
        idx=np.concatenate([C[j] for j in range(len(C)) if on[j]]); return np.linalg.matrix_rank(B[idx],tol=1e-8)-den*len(idx)
    nc=len(C); pats=[1-np.eye(nc,dtype=int)[j] for j in range(nc)]+[np.eye(nc,dtype=int)[j] for j in range(nc)] if nc>1 else []
    pats+= [np.array(x) for x in itertools.product((0,1),repeat=nc) if 0<sum(x)<nc] if 1<nc<=6 else []
    if d==4: pats+=[(rng.random(nc)<p).astype(int) for p in(.3,.5,.7,.85,.95) for _ in range(120)]
    for on in pats:
        if 0<sum(on)<nc: best=min(best,val(on)); cnt_+=1
    if d==4:   # descent from random starts
        for _ in range(12):
            on=(rng.random(nc)<.6).astype(int); v=val(on)
            for _ in range(2):
                for j in rng.permutation(nc):
                    o2=on.copy();o2[j]^=1
                    if 0<o2.sum()<nc:
                        v2=val(o2);cnt_+=1
                        if v2<v: on,v=o2,v2
            best=min(best,v)
    if d==2: print("   d=2: rank density per plaquette %.3f = 1: plaquettes are independent, no competition, no transition by this mechanism"%den); must("d=2 is excluded",abs(den-1)<1e-9)
    else: print("   d=%d: rank per site %.3f, plaquettes per site %.1f, %d mixed patterns, least rank excess per 2^d cell %.3f"%(d,full/2**d,len(B)/2**d,cnt_,best)); must("d=%d: every mixed period-2 pattern tried is suppressed (excess > 0)"%d,best>1e-6)
s=np.linspace(-1,1,5); print("   trace normalisation in the source: L = Tr(U+U*) = 4s for SU(2), so (1+L)/2 runs over [%.1f, %.1f], not [0,1]"%((1-4)/2,(1+4)/2))
hdr("END"); print("RESULT unexpected:",bad if bad else "none")
