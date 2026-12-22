# Referee check of O4.md, Theorems 1 and 2, written from scratch (no import from the lane's programs).
# A algebra; B families: 2D Ising (Fock-space traces, checked against dense transfer matrices), massive free field,
# random q-state models (dense, T=1,2), Ising in a field (dense); C critical Ising; D dual-channel check of the continuum numbers.
import numpy as np, itertools, time
from scipy.special import k1
from scipy.optimize import brentq
rng=np.random.default_rng(20261222); t00=time.time()
# ---------- A
tau=lambda u:brentq(lambda t:(1+t)**2/(1+t*t)-(1+u)**4,0,1,xtol=1e-15)      # largest t of step (3)
t0=brentq(lambda t:np.log(1+2*t/(1+t*t))-2/9,0,1)
U=np.linspace(1e-3,.1316,400)
print("A1 t0(P=2/9)=%.5f; min over u<=.1316 of 6-4u-u^2-4u(1+3u)^2(4+6u+4u^2+u^3) = %.3f; tau<=2u(1+3u): %s"%(t0,min(6-4*U-U*U-4*U*(1+3*U)**2*(4+6*U+4*U**2+U**3)),all(tau(u)<=2*u*(1+3*u) for u in U)))
us=brentq(lambda u:tau(u)**2-u,.05,.18); print("A2 fixed point u=%.4f, P=%.4f; 4t^2(1+3t)^2 at .1265 = %.4f"%(us,np.log(1+2*us/(1+us*us)),4*.1265**2*(1+3*.1265)**2))
A=lambda u:np.log(1/(4*u))-6*u
z=brentq(A,.05,.2); print("A3 right side of (2.1): zero at t0=%.4f (P=%.4f); at .1265 it is %+.4f (says nothing there)"%(z,np.log(1+2*z/(1+z*z)),A(.1265)))
t=.12642; best=[]
for k in range(12): best.append(A(t)/2**k); t=4*t*t*(1+3*t)**2
print("A4 (2.1) used at 2^k T from t0=.12642: best k=%d, m T >= %.4f"%(int(np.argmax(best)),max(best)))
def v(l,u,c=1.): return (1+u)*(1+2*u+6*u*u)**(c*(l-1))*np.exp(c*(l-1)*u**4/2)-1
L=np.linspace(1,2,4001); g=lambda u:max(L*np.log(v(L,u))-np.log(u))
print("A5 max_l l log v - log u: u=.075 %.1e, largest u allowed by l=2: %.4f; min v'' in u on [0,.075]: %.3g; P(t=.075)=%.4f; max v/u=%.3f"%(g(.075),brentq(lambda u:2*np.log(v(2,u))-np.log(u),.05,.12),
  min((v(l,u+1e-4)-2*v(l,u)+v(l,u-1e-4))/1e-8 for l in np.linspace(1,2,21) for u in np.linspace(1e-4,.075,76)),np.log(1+.15/(1+.075**2)),v(2,.075)/.075))
# ---------- B: a family gives h(a;w)=log(1+t) and E(w); every check uses only these
class Rec:
    def __init__(s,n): s.n=n; s.v=dict.fromkeys(["identity","step2","step3","step4","P<=2/9 => t0","v^l","monotone","(2.1)"],0); s.p=dict.fromkeys(["4->3 step2","4->3.9 step2","(l-1)->(l-1)/3","1/4->4 in (2.1)","4u^2->u^2/2"],0); s.N=s.N2=0; s.r=[0,0,0]
def run(R,h,E,T,gap=None,wide=True):
    H=lambda a,w:h(a,w); a=H(T,2*T); u=np.expm1(a); e=1e-9*max(1,abs(T*E(4*T)))*1e-3+1e-12
    if not 1e-6<u: return
    R.N+=1; R.v["identity"]+=abs(T*E(2*T)+a-2*T*E(T)-H(2*T,T))>1e-9*max(1,abs(2*T*E(T)))
    lhs=2*H(T,4*T)-H(2*T,4*T)                                    # = 2 log Z(T,4T)-log Z(2T,4T)
    R.v["step2"]+=lhs>4*a*(1+1e-7)+e; R.p["4->3 step2"]+=lhs>3*a; R.p["4->3.9 step2"]+=lhs>3.9*a; R.r[0]=max(R.r[0],lhs/a)
    P=2*a-H(2*T,2*T)
    if P<=2/9: R.v["P<=2/9 => t0"]+=u>.1265
    if u<=.1265:
        t4=np.expm1(H(T,4*T)); s=np.expm1(H(2*T,4*T)); R.v["step3"]+=t4>2*u*(1+3*u)+e; R.v["step4"]+=s>4*u*u*(1+3*u)**2+e; R.p["4u^2->u^2/2"]+=s>u*u/2+e; R.r[1]=max(R.r[1],s/u**2)
        if gap is not None: R.v["(2.1)"]+=T*gap<A(u)-e; R.p["1/4->4 in (2.1)"]+=T*gap<np.log(4/u)-6*u
    if u<=.075 and wide:
        for S in range(T,2*T+1):
            l=S/T; q=np.expm1(H(S,2*S)); R.N2+=1; R.v["v^l"]+=q>v(l,u)**l*(1+1e-7)+e; R.v["monotone"]+=q>u*(1+1e-9)+e
            x=np.expm1(H(T,2*S)); R.p["(l-1)->(l-1)/3"]+=x>v(l,u,1/3)*(1+1e-7)+e; R.v["v^l"]+=x>v(l,u)*(1+1e-7)+e
def show(R): print("B %-26s boxes %5d, pairs (T,S) %6d | violations %s | PLANTED caught %s | max lhs/h %.3f, max t(2T;4T)/t^2 %.3f"%(R.n,R.N,R.N2,sum(R.v.values()) and R.v or 0,{k:int(x) for k,x in R.p.items() if x},R.r[0],R.r[1]))
def dense(Am,f,w):                                                # spins 0..q-1, bond matrix Am (psd), site weight f
    q=len(Am); s=np.array(list(itertools.product(range(q),repeat=w))); d=np.ones(len(s))
    for i in range(w): d=d*np.sqrt(Am[s[:,i],s[:,(i+1)%w]])*np.sqrt(f[s[:,i]])
    M=np.ones((len(s),len(s)))
    for i in range(w): M*=Am[s[:,i][:,None],s[:,i][None,:]]
    ev=np.linalg.eigvalsh(d[:,None]*M*d[None,:])[::-1]; assert ev[-1]>-1e-9*ev[0]; return np.maximum(ev,0)
class Dense:
    def __init__(s,Am,f): s.a=(Am,f); s.c={}
    def ev(s,w):
        if w not in s.c: s.c[w]=dense(*s.a,w)
        return s.c[w]
    def E(s,w): return np.log(s.ev(w)[0])
    def h(s,a,w): x=s.ev(w)/s.ev(w)[0]; return np.log1p(np.sum(x[1:]**a))
class Ising:                                                      # K<Kc: even states of the half-integer sector, odd states of the integer sector
    def __init__(s,K): s.K=K; s.Ks=-.5*np.log(np.tanh(K)); s.c={}; s.gap=2*(s.Ks-K)
    def g(s,w):
        if w not in s.c:
            f=lambda k:2*np.arcsinh(np.sqrt(np.sinh(s.Ks-s.K)**2+np.sinh(2*s.K)*np.sinh(2*s.Ks)*np.sin(k/2)**2)); n=np.arange(w); s.c[w]=(f(2*np.pi*(n+.5)/w),f(2*np.pi*n/w))
        return s.c[w]
    def E(s,w): return w/2*np.log(2*np.sinh(2*s.K))+np.sum(s.g(w)[0])/2
    def h(s,a,w):
        o,e=s.g(w); r=[]
        for y in(np.exp(-a*o),np.exp(-a*e)):
            ev,od=0.,0.
            for x in y: ev,od=ev+x*od,od+x*(1+ev)
            r.append((ev,od))
        return np.log1p(r[0][0]+np.exp(a*(np.sum(e)-np.sum(o))/2)*r[1][1])
class Free:
    def __init__(s,M,n): s.M=M; s.n=n; s.gap=2*np.arcsinh(M/2)
    def om(s,w): return 2*np.arcsinh(np.sqrt(s.M**2/4+np.sin(np.pi*np.arange(w)/w)**2))
    def E(s,w): return -s.n*np.sum(s.om(w))/2
    def h(s,a,w): return -s.n*np.sum(np.log1p(-np.exp(-a*s.om(w))))
K=.38; I=Ising(K); D=Dense(np.exp(K*np.array([[1,-1],[-1,1.]])),np.ones(2))
print("B0 Ising Fock formula against dense matrices, widths 1..9, a=1..4: max |dE| %.1e, max |dh| %.1e"%(max(abs(I.E(w)-D.E(w)) for w in range(1,10)),max(abs(I.h(a,w)-D.h(a,w)) for w in range(1,10) for a in range(1,5))))
Kc=.5*np.log(1+2**.5); R=Rec("2D Ising K<Kc")
for x in(.3,.4,.5,.6,.7,.75,.8,.85,.88,.9,.92,.94,.95,.96,.97,.98,.985,.99):
    I=Ising(x*Kc)
    for T in list(range(1,33))+list(range(36,97,4)): run(R,I.h,I.E,T,I.gap)
show(R); R=Rec("free field, n=1,2,4,8")
for M in np.exp(np.linspace(np.log(.02),np.log(4),25)):
    for n in(1,2,4,8):
        F=Free(M,n)
        for T in list(range(1,33))+[40,48,64,96,128]: run(R,F.h,F.E,T,F.gap)
show(R); R=Rec("random q=2,3,4 models, T=1")
for i in range(1500):
    q=int(rng.integers(2,5)); B=rng.normal(size=(q,q)); Q=B@B.T; Q=Q/np.sqrt(np.outer(np.diag(Q),np.diag(Q))); Am=np.exp(rng.choice([.1,.3,.6,1.,1.5,2.5])*Q)  # exp of a psd kernel is psd
    f=np.exp(rng.choice([0,.5,1.5])*rng.normal(size=q)); X=Dense(Am,f); run(R,X.h,X.E,1)
show(R); R=Rec("Ising in a field, T=1,2")
for K in np.linspace(.05,.7,14):
    for H in(0,.02,.1,.3,.8):
        X=Dense(np.exp(K*np.array([[1,-1],[-1,1.]])),np.exp(H*np.array([1,-1.])))
        for T in(1,2): run(R,X.h,X.E,T)
show(R)
# ---------- C
I=Ising(Kc*(1-1e-13)); Ps=[2*I.h(T,2*T)-I.h(2*T,2*T) for T in range(2,129)]; ts=[np.expm1(I.h(T,2*T)) for T in range(2,129)]
print("C critical Ising, T=2..128: min P %.4f (T=%d), last %.4f; min t %.4f"%(min(Ps),2+int(np.argmin(Ps)),Ps[-1],min(ts)))
# ---------- D: dual channel. h(x;2x) = -2x E0(x) + x E0(2x) + h(2x;x); E0(4) = -0.015625736 (arXiv:0812.5091), other lengths by the leading term with the same relative correction ~ e^(-L)
lead=lambda L:-4/np.pi*sum(k1(L) for _ in(0,)); d4=1-0.015625736/-lead(4.); E0=lambda L:lead(L)*(1-d4*np.exp(-(L-4)))
one=lambda a,L:4*np.sum(np.exp(-a*np.sqrt(1+(2*np.pi*np.arange(-30,31)/L)**2)))
def Pd(x): h=-2*x*E0(x)+x*E0(2*x)+one(2*x,x); return h,2*h-one(2*x,2*x)
for x in(4,4.13,4.618,5): h,p=Pd(x); print("D x=%.3f dual channel: t=%.4f P=%.4f (error about 0.0003 from the one-particle shift)"%(x,np.expm1(h),p))
# ---------- E: ladder table of the text
c1=1/np.pi; l2=np.log(2)
for n,b,d,e in(("x=4 32->64",(2.0064+2.2435)/2,.2371,.0019),("x=4 64->128",(2.2435+2.4745)/2,.2311,.0026),("x=2 32->64",(2.2403+2.4642)/2,.2238,.0036),("x=2 64->128",(2.4642+2.6945)/2,.2303,.0054),("small 32->64",(2.6162+2.8396)/2,.2234,.0041)):
    q=c1*l2*(1+1/(2*np.pi*b)); print("E %-13s mean b %.2f drop %.4f(%.0f): two loops %.4f, below it by %.1f s.e.; above c1 log 2 by %.1f, above .1471 by %.0f, above .1103 by %.0f s.e."%(n,b,d,1e4*e,q,(q-d)/e,(d-c1*l2)/e,(d-c1*l2/1.5)/e,(d-c1*l2/2)/e))
# ---------- F: own Monte Carlo (mc_ref.log) against the lane's b*, slopes d log W/db from the lane's table of runs
import os; here=os.path.dirname(os.path.abspath(__file__))
Q={}
for l in open(os.path.join(here,"..","mc_data.txt")):
    f=l.split()
    if f[0]=="W": Q.setdefault(int(f[1][2:]),[]).append((float(f[2][2:]),float(f[3][2:]),float(f[4][4:])))
mine=[[float(y.split("=")[1]) for y in l.split()] for l in open(os.path.join(here,"mc_ref.log"))]
lane={(.0602,32):(2.0064,.0014),(.0602,64):(2.2435,.0012),(.0602,128):(2.4745,.0023),(.2617,32):(2.2403,.0021),(.2617,64):(2.4642,.0030),(.2617,128):(2.6945,.0045),(.5,32):(2.6162,.0026),(.5,64):(2.8396,.0031)}
B={}
for T,b,_,_,W,e in mine:
    if T==1: print("F T=1 b=1.2: W=%.5f(%.0f), exact 0.58312"%(W,1e5*e)); continue
    W0=min((.0602,.2617,.5),key=lambda z:abs(np.log(W/z))); d=Q[int(min(T,64))]; d=np.array(d); po=np.polyfit(d[:,0]-2.3,np.log(d[:,1]),3,w=d[:,1]/d[:,2]); sl=float(np.polyval(np.polyder(po),(b if T<=64 else b-.23)-2.3)); bs=b-np.log(W/W0)/sl; er=e/W/sl; L0=lane[W0,int(T)]; w=(er**-2,L0[1]**-2); B[W0,int(T)]=(bs,er,(bs*w[0]+L0[0]*w[1])/sum(w),sum(w)**-.5)
    print("F T=%3d level %.4f: own b*=%.4f(%.0f), lane %.4f(%.0f), difference %+.1f s.e. (slope %.2f)"%(T,W0,bs,1e4*er,L0[0],1e4*L0[1],(bs-L0[0])/np.hypot(er,L0[1]),sl))
for (W0,T) in B:
    if (W0,2*T) in B: p,q=B[W0,T],B[W0,2*T]; r,s=lane[W0,T],lane[W0,2*T]; print("F level %.4f, %3d->%3d: drop own %.4f(%.0f), lane %.4f(%.0f), both %.4f(%.0f)"%(W0,T,2*T,q[0]-p[0],1e4*np.hypot(p[1],q[1]),s[0]-r[0],1e4*np.hypot(r[1],s[1]),q[2]-p[2],1e4*np.hypot(p[3],q[3])))
print("run time %.0f s"%(time.time()-t00))
