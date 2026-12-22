"""Checks for BOXNUMBER.md. Floating point, one program, not proofs.
A: Lemma 1 / Theorem 1 constants on 4D lattice scalars and on the 'line' model; planted wrong constants.
B: 2D Ising (Kaufman): D, P above and below K_c; the plane model P = 12 n^2 p_2D.
C: one-site SU(2): b^3 Z(b) = log(b)/(8 pi^2) + const.
D: 2D SU(2) heat kernel: P decreasing in the area; step identity.
E: information criterion on random positive kernels; planted wrong version."""
import numpy as np, itertools, time
np.set_printoptions(legacy='1.25'); t0=time.time(); rng=np.random.default_rng(1)
# ---------------- A
def modes(w): return [2-2*np.cos(2*np.pi*np.arange(n)/n) for n in w]
def omega(w,m):
    a,b,c=modes(w); s=m*m+a[:,None,None]+b[None,:,None]+c[None,None,:]
    return np.arccosh(1+s/2).ravel()
def h(T,w,m): return -np.log1p(-np.exp(-omega(w,m)*T)).sum()
def p(T,w,m): return 2*h(T,w,m)-h(2*T,w,m)
viol=dict(E=0,thm=0,F27=0); maxr=dict(E=0,F=0,PD=0,DF=0,p27=0); pl_E=pl_F=0; ncase=0
for m in (0.02,0.1,0.3,0.6,1.0,2.0):
    big=64 if m>=0.3 else 96
    wbar=omega((big,)*3,m).mean()
    if m<0.3:   # Richardson-free: use only differences that are insensitive; enlarge
        wbar=omega((128,)*3,m).mean()
    def Phi(T,w): 
        om=omega(w,m); return -0.5*T*(om.sum()-len(om)*wbar)+h(T,w,m)
    for T in (2,3,4,5):
        X=h(T,(2*T,)*3,m); P=p(T,(2*T,)*3,m); F1=Phi(T,(T,)*3); F2=Phi(2*T,(2*T,)*3); D=16*F1-F2; ncase+=1
        if not(F2/16<=X*(1+1e-9) and X<=P*(1+1e-9) and P<=D*(1+1e-6)+1e-9 and D<=16*F1*(1+1e-9)): viol['thm']+=1
        maxr['F']=max(maxr['F'],F2/X); maxr['PD']=max(maxr['PD'],P/D); maxr['DF']=max(maxr['DF'],D/F1)
        P2=p(2*T,(4*T,)*3,m); maxr['p27']=max(maxr['p27'],P2/P); viol['F27']+= P2>27*P
        for a,t in ((T+1,2*T),(2*T,4*T),(2*T,3*T),(2*T-1 if T>1 else 2,5*T)):
            if a<=T: continue
            r=h(T,(t,2*T,2*T),m)/h(T,(a,2*T,2*T),m)
            maxr['E']=max(maxr['E'],r/(t/(a-T))); viol['E']+= r>t/(a-T)*(1+1e-9); pl_E+= r>t/a*(1+1e-9)
print("A scalars: cases",ncase,"violations",viol,"largest ratios",{k:round(float(v),4) for k,v in maxr.items()})
c=np.log(2); T=3
Fl=lambda s: c*sum(np.prod([s[j] for j in range(4) if j!=i]) for i in range(4))
XL=Fl((T,2*T,2*T,2*T))-T*c*3*(2*T)**2; F2=Fl((2*T,)*4)
print("A line model: Phi(2T)/X =",F2/XL,"  P(2T)/P(T) =", (2*Fl((2*T,)+(4*T,)*3)-Fl((4*T,)*4))/(2*Fl((T,)+(2*T,)*3)-Fl((2*T,)*4)))
r8=(2*Fl((2*T,)+(4*T,)*3)-Fl((4*T,)*4))/(2*Fl((T,)+(2*T,)*3)-Fl((2*T,)*4))
print("A PLANTED (line model): Phi(2T) <= 3X violated:",F2>3*XL," P(2T) <= 7 P(T) violated:",r8>7,"| stronger constant t/a on scalars: violations",pl_E,"(no claim)")
# ---------------- B
def lZ(n,m,K):
    Ks=-0.5*np.log(np.tanh(K)); 
    def g(k):
        x=np.cosh(2*K)*np.cosh(2*Ks)-np.cos(k); return np.arccosh(np.maximum(x,1))
    ko=np.pi*(2*np.arange(n)+1)/n; ke=2*np.pi*np.arange(n)/n
    go=g(ko); ge=g(ke); ge[0]=2*(Ks-K)
    def lc(x): return np.logaddexp(x,-x)
    A=lc(m*go/2).sum(); B=(np.log1p(-np.exp(-m*go))+m*go/2).sum()
    C=lc(m*ge/2).sum(); a=np.abs(m*ge/2); 
    Dv=(np.log(-np.expm1(-2*np.where(a==0,1e-300,a)))+a).sum(); sg=-np.sign(ge[0]) if ge[0]!=0 else 0
    M=max(A,C); s=np.exp(A-M)+np.exp(B-M)+np.exp(C-M)+(sg*np.exp(Dv-M))
    return 0.5*n*m*np.log(2*np.sinh(2*K))+M+np.log(s/2)
def brute(n,m,K):
    tot=0
    for s in itertools.product((1,-1),repeat=n*m):
        s=np.array(s).reshape(n,m); tot+=np.exp(K*(s*np.roll(s,1,0)).sum()+K*(s*np.roll(s,1,1)).sum())
    return np.log(tot)
print("B brute force 3x4:",round(brute(3,4,0.37),10),round(lZ(3,4,0.37),10),"|",round(brute(4,3,0.6),10),round(lZ(3,4,0.6),10))
Kc=0.5*np.log(1+np.sqrt(2))
D2=lambda n,K:4*lZ(n,n,K)-lZ(2*n,2*n,K)
P2=lambda n,K:2*lZ(n,2*n,K)-lZ(2*n,2*n,K)
ns=[4,8,16,32,64,128,256]
for f in (0.95,0.995,1.0,1.005,1.03):
    d=[D2(n,f*Kc) for n in ns]; q=[P2(n,f*Kc) for n in ns]
    up=sum(max(0,d[i+1]-d[i]) for i in range(len(d)-1))
    print("B K/Kc=%.3f D:"%f,[round(x,4) for x in d]," P:",[round(x,4) for x in q]," sum of increases of D: %.3f"%up)
print("B plane model P = 12 n^2 p_2D, K=1.03Kc:",[round(12*n*n*P2(n,1.03*Kc),1) for n in (4,8,16,32,64)])
for f in (0.95,1.03):
    e=1e-4; print("B sign of dD/dK at K/Kc=%.2f:"%f,[round((D2(n,f*Kc+e)-D2(n,f*Kc-e))/(2*e),4) for n in ns])
# ---------------- C
def onesite(b,N=2_000_000):
    # y_mu = vector parts, density (1/pi^2) d^3y/sqrt(1-y^2); S = 2 sum |y_mu x y_nu|^2. y_1 = longest (factor 4).
    s1=np.exp(rng.uniform(np.log(1e-4),0,N)); w=np.log(1e4)*s1*4*np.pi*s1**2/np.sqrt(np.maximum(1-s1**2,1e-12))/np.pi**2*4
    n=rng.normal(size=(N,3)); n/=np.linalg.norm(n,axis=1)[:,None]
    e=np.zeros((N,3)); i=np.abs(n).argmin(1); e[np.arange(N),i]=1; e1=np.cross(n,e); e1/=np.linalg.norm(e1,axis=1)[:,None]; e2=np.cross(n,e1)
    y=[s1[:,None]*n]
    sig=np.minimum(1/np.sqrt(4*b*s1**2),s1)*1.0
    for j in range(3):
        a=rng.uniform(-1,1,N)*s1; v=rng.normal(size=(N,2))*sig[:,None]*1.2
        yy=a[:,None]*n+v[:,:1]*e1+v[:,1:]*e2; r2=(yy**2).sum(1)
        w=w*(2*s1)*(2*np.pi*(1.2*sig)**2)*np.exp((v**2).sum(1)/(2*(1.2*sig)**2))*(r2<s1**2)/np.sqrt(np.maximum(1-r2,1e-12))/np.pi**2
        y.append(yy)
    S=0
    for u in range(4):
        for v in range(u+1,4): S=S+2*(np.cross(y[u],y[v])**2).sum(1)
    x=w*np.exp(-b*S); return x.mean(),x.std()/np.sqrt(N)
bs=[1e2,1e3,1e4,1e5,1e6]; z=[]
for b in bs:
    q,er=onesite(b); z.append((q*b**3,er*b**3))
print("C b^3 Z:",["%.4f(%.4f)"%x for x in z]); print("C slope per unit log b:",[round((z[i+1][0]-z[i][0])/np.log(10),5) for i in range(4)],"predicted 1/(8 pi^2) =",round(1/(8*np.pi**2),5),"; PLANTED 1/(4 pi^2) =",round(1/(4*np.pi**2),5))
q,er=onesite(1e-3); print("C normalisation Z(0+)=",round(q,3),"+-",round(er,3))
# ---------------- D
j=np.arange(1,400); lz=lambda A: np.log(np.exp(-(j*j-1)*A/8).sum())
Ps=[2*lz(A)-lz(2*A) for A in (0.1,0.2,0.4,0.8,1.6,3.2,6.4,12.8)]
print("D 2D SU(2) P(area):",[round(x,4) for x in Ps],"decreasing:",all(np.diff(Ps)<0),"; growth as A->0: P - 0.5 log(1/A):",[round(Ps[i]-0.5*np.log(1/A),3) for i,A in enumerate((0.1,0.2,0.4))])
# ---------------- E
bad=pl=0; worst=0
for _ in range(400):
    d=rng.integers(4,30); k=rng.integers(1,6); G=np.abs(rng.normal(size=(d,k)))**rng.uniform(.5,6); K=G@G.T+1e-9*np.eye(d)
    J=K**2; J/=J.sum(); lam=np.linalg.eigvalsh(K); t=(lam**2).sum()/lam[-1]**2-1
    lab=rng.integers(0,3,size=(d,d)); lab=np.triu(lab)+np.triu(lab,1).T
    for u in range(3):
        E=J*(lab==u); pi=E.sum(); 
        if pi==0: continue
        E=E/pi; q=E.sum(1); r=E.sum(0); bc=np.sqrt(E*np.outer(q,r)).sum(); bnd=1/(pi*bc**2)
        worst=max(worst,(1+t)/bnd); bad+= (1+t)>bnd*(1+1e-9); pl+= (1+t)>1/bc**2*(1+1e-9)
print("E criterion 1+t <= 1/(pi c^2): violations",bad,"largest ratio",round(worst,4),"; PLANTED without pi:",pl,"violations (must be > 0)")
print("time %.1f s"%(time.time()-t0))
