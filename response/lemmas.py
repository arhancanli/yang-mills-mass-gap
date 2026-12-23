import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sl
from scipy.optimize import brentq
rng=np.random.default_rng(3)
# --- Ising: Lemma V (|P'|<=sqrt(2 P sup|P''|)), Lemma D (in-box purity in the long direction), Lemma W (wide sections)
def S(w): return 1-2*((np.arange(2**w)[:,None]>>np.arange(w))&1).astype(float)
def ev(w,K,h,J2=0):
    s=S(w); d=np.exp(((K*s*np.roll(s,-1,1)).sum(1)+h*s.sum(1)+J2*(s*np.roll(s,-2,1)).sum(1))/2)
    W=np.ones((1,1)); a=np.array([[np.exp(K),np.exp(-K)],[np.exp(-K),np.exp(K)]])
    for _ in range(w): W=np.kron(W,a)
    return np.linalg.eigvalsh(d[:,None]*W*d[None,:])[::-1]
LZ=lambda n,l:n*np.log(l[0])+np.log(np.sum((np.clip(l,0,None)/l[0])**n))
t=lambda n,l:np.sum((np.clip(l[1:],0,None)/l[0])**n)
viol=0;big=0;pl=0
for _ in range(40):
    w=int(rng.choice([4,6])); L=w//2; K=rng.uniform(.05,.8); h=rng.choice([0,rng.uniform(0,.2)]); which=rng.integers(2)
    f=lambda s:(lambda l:2*LZ(L,l)-LZ(2*L,l))(ev(w,K,h+(s if which==0 else 0),(s if which==1 else 0)))
    x=np.linspace(-.6,.6,121); p=np.array([f(s) for s in x]); d1=np.gradient(p,x); d2=np.gradient(d1,x)
    M=np.abs(d2[2:-2]).max(); ok=np.sqrt(2*p/M)<=.6-np.abs(x)-.03; ok[:4]=ok[-4:]=False
    if not ok.any(): continue
    r=(np.abs(d1)/np.sqrt(2*p*M))[ok]; big=max(big,r.max()); viol+=(r>1.0001).sum(); pl+=(r>.7).sum()
print("Lemma V: 40 paths, largest |P'|/sqrt(2 P M) %.3f, violations %d; planted constant 0.7: %d points"%(big,viol,pl))
b=0;bw=0;n=0;bp=0
for K in (.1,.2,.3,.4,.44,.5):
    for h in (0,.05,.2):
        for T in (2,3,4,5):
            l1,l2=ev(T,K,h),ev(2*T,K,h); a,c=t(2*T,l1),t(T,l2); b=max(b,a/c); n+=1
        for s,i in ((2,1),(2,2),(3,1),(4,1)):
            a=2*s*2**(i-1); p=lambda n,w:2*LZ(n,ev(w,K,h))-LZ(2*n,ev(w,K,h))
            if 2*a<=10 and 2*s<=10: bw=max(bw,p(s,2*a)/(2*p(s,a)+p(a,2*s))); bp=max(bp,p(s,2*a)/(1.5*p(s,a)+p(a,2*s)))
print("Lemma D: %d cases, largest t(2T;T)/t(T;2T) %.4f (<=1); Lemma W: largest ratio %.4f (<=1); planted 1.5 for 2: %.4f"%(n,b,bw,bp))
# --- Theorem L, two coupled variables, continuous time
def two(U,V,X=6.0,M=161):
    g=np.linspace(-X,X,M); h=g[1]-g[0]; x,y=np.meshgrid(g,g,indexing='ij'); u=U(x,y); v=V(x,y)
    D=sp.diags([1,-2,1],[-1,0,1],shape=(M,M))/h**2; I=sp.eye(M); H=-.5*(sp.kron(D,I)+sp.kron(I,D))+sp.diags(u.ravel())
    e,f=sl.eigsh(H.tocsc(),k=7,sigma=u.min()-.1); o=np.argsort(e); e0=e[o[0]]; e=e[o]-e0; f=f[:,o]; f=f/np.sqrt((f**2).sum(0)*h*h); p0=np.abs(f[:,0]); nu=p0**2
    vv=v.ravel(); q=vv-(vv*nu).sum()*h*h
    lu=sl.splu((H-(e0-1e-7)*sp.eye(M*M)).tocsc())
    def inv(z): r=lu.solve(z*p0); r-=p0*(r*p0).sum()*h*h; return r
    gg=inv(q)/np.maximum(p0,1e-200); gg-=(gg*nu).sum()*h*h; ph=(-inv(gg)/np.maximum(p0,1e-200)).reshape(M,M)
    W=-2*np.log(np.maximum(p0,1e-200)).reshape(M,M); d=lambda z,a:np.gradient(z,h,axis=a)
    ok=(nu.reshape(M,M)>1e-7*nu.max()); ok[:3]=ok[-3:]=False; ok[:,:3]=ok[:,-3:]=False
    Hs=lambda z:(d(d(z,0),0),d(d(z,0),1),d(d(z,1),1))
    a,bb,c=Hs(ph); nrm=lambda a,b,c:np.maximum(abs((a+c)/2+np.sqrt(((a-c)/2)**2+b*b)),abs((a+c)/2-np.sqrt(((a-c)/2)**2+b*b)))
    S2=2*nrm(a,bb,c)[ok].max(); wa,wb,wc=[z/2 for z in Hs(W)]; k=np.minimum(wa-abs(wb),wc-abs(wb))[ok].min()
    t3=[abs(d(wa,0))+abs(d(wb,0))+abs(d(wa,1))+abs(d(wb,1)), abs(d(wb,0))+abs(d(wc,0))+abs(d(wb,1))+abs(d(wc,1))]
    tau=max(z[ok].max() for z in t3); hv=nrm(*Hs(v))[ok].max(); gv=max(abs(d(v,0))[ok].max(),abs(d(v,1))[ok].max())
    idt=[]
    for j in (1,2,3):
        r=(f[:,j]/np.maximum(p0,1e-200)).reshape(M,M); rx,ry=d(r,0),d(r,1); n2=nu.reshape(M,M)
        idt.append(((vv*(f[:,j]**2-nu)).sum()*h*h, -((a*rx*rx+2*bb*rx*ry+c*ry*ry)*n2)[ok].sum()*h*h))
    dE=[((vv*(f[:,j]**2-nu)).sum()*h*h)/e[j] for j in range(1,6)]
    return max(abs(z) for z in dE),S2,k,tau,hv,gv,hv/(2*k*k)+1.5*gv*tau/k**3,idt
lc=lambda x,y:.5*(1.5*(x*x+y*y)-x*y)+.5*np.log(np.cosh(1.5*x))+.5*np.log(np.cosh(1.5*y)); ga=lambda x,y:.5*(1.5*(x*x+y*y)-x*y)
for nm,U,V in (("Gaussian, mass term",ga,lambda x,y:.5*(x*x+y*y)),("Gaussian, cos x+cos y",ga,lambda x,y:np.cos(x)+np.cos(y)),
  ("log cosh, cos x+cos y",lc,lambda x,y:np.cos(x)+np.cos(y)),("log cosh, cos(x-y)",lc,lambda x,y:np.cos(x-y))):
    r=two(U,V); print("Theorem L,",nm,": max|E'|/E %.4f <= 2sup||Hess phi|| %.4f <= bound %.4f  (kappa %.3f tau %.3f h %.3f g %.3f)"%(r[0],r[1],r[6],*r[2:6]),"identity E1,E2,E3:"," ".join("%.4f/%.4f"%z for z in r[7]))
# --- constants
ph=lambda r:2*np.log1p(r)-np.log1p(r*r); inv=lambda p:brentq(lambda r:ph(r)-p,0,.9)
print("constants: t<=phi^-1(1/92)=%.6f; t' allowed %.6f (1/46), %.6f (0.058)"%(inv(1/92),np.expm1(1/92),np.expm1(.029)))
sl_={2:7,3:14,4:18}
for T in (2,3,4):
    N1=8*T**4
    print("T=%d V_T=%d invisible excess density 4.2/V_T=%.4f"%(T,N1,4.2/N1))
    for nm,p in (("1/46 ",1/46),("0.058",.058)):
        lr=np.log(np.expm1(p/2)/inv(1/92)); c=np.sqrt(np.expm1(p/2)); a=-c+np.sqrt(c*c+2*(p-1/92))
        print("   to %s: TWO_ENDS Thm1 %.1e, Thm3 formula %.1e | (G) eps %.2e | (V) rms per site %.2e | plaquette direction: db %.3f, half-osc/site %.3f, one-link rms %.3f (full 1.9) %.3f (1.24) | (H): K eps <= %.3f | energies factor e^-%.3f"%(nm,(p-1/92)/(4*N1),a/(2*N1),lr/(2*N1),(np.sqrt(p)-np.sqrt(1/92))*np.sqrt(2)/(4*T*T),lr/sl_[T],6*lr/sl_[T],1.9/2.3*lr/sl_[T],1.24/2.3*lr/sl_[T],lr/T,-np.log(np.log(np.expm1(p/2))/np.log(inv(1/92)))))
print("per step: 4.0376*0.2575=%.4f, 1.5 log2 %.4f; allowed eps per ideal step %.4f; per actual step 2.692*0.0858=%.4f; shift %.4f"%(4.0376*.2575,1.5*np.log(2),.5*np.log(2),2.692*.0858,.2575-np.log(2)/4.0376))
for b_,phi in ((2.3,.123),(10,.025),(20,.017),(40,.013)): print("b=%g: b*phi=%.3f = db per sub-step in the plaquette direction, allowed %.4f, factor %.1f"%(b_,b_*phi,.0858/4,b_*phi/(.0858/4)))
for b_,s in ((2.3,.18),(4,.42),(10,1.5)): print("b=%g: sup remainder %.2f = db %.3f in the plaquette direction, factor %.1f"%(b_,s,s/6,s/6/(.0858/4)))
