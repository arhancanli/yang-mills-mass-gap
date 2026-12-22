# Continuum O(4) model on a torus, mass = 1.  log Z(R,L) = -R E0(L) + h(R;L), h = log(1+t).
# E0: thermodynamic Bethe ansatz (Y-system).  h: 1- and 2-particle levels from the exact S-matrix (Bethe-Yang) and the
# leading exponential correction for one particle; three-particle cumulant dropped.
import numpy as np
from scipy.special import loggamma
pi=np.pi
def sig2(t):
    z=1j*t/(2*pi); g=loggamma
    return np.exp(2*g(.5-z)-g(1-z)-g(-z)+2*g(1+z)-g(1.5+z)-g(.5+z))
def chan(t,c):
    s=sig2(t)
    return s*{9:(t-1j*pi)/t, 6:(t+1j*pi)/t, 1:1-1j*pi/t-4j*pi/(1j*pi-t)}[c]
G=np.linspace(1e-6,40,80001); TAB={}
for c,s0 in((9,-1),(6,1),(1,-1)):
    ph=np.unwrap(np.angle(s0*chan(G,c))); TAB[c]=ph-ph[0]
FLIP=1
def chi(t,c): return FLIP*np.sign(t)*np.interp(abs(t),G,TAB[c])
def dchi(t,c,e=1e-3): return (chi(t+e,c)-chi(t-e,c))/(2*e)
def E0(L,N=14,B=14.,n=561):
    th=np.linspace(-B,B,n); d=th[1]-th[0]; K=d/(2*pi*np.cosh(th[:,None]-th[None,:])); 
    inf=2*np.log(np.arange(1,N+3)); inf[0]=0.
    Lg=np.tile(inf[:N+1,None],(1,n)).astype(float); Lg[0]=np.log1p(4*np.exp(-L*np.cosh(th)))
    conv=lambda f,a:K@(f-a)+a/2
    for it in range(4000):
        q=np.exp(Lg/2); top=2*np.log(np.maximum(2*q[N]-q[N-1],1)); new=Lg.copy()
        for k in range(N,0,-1):
            up=top if k==N else Lg[k+1]; ui=inf[k+1]
            new[k]=np.logaddexp(0,conv(up,ui)+conv(new[k-1] if k>1 else Lg[0],inf[k-1]))
        new[0]=np.logaddexp(0,-L*np.cosh(th)+2*conv(new[1],inf[1]))
        r=np.max(abs(new-Lg)); Lg=new
        if r<1e-11: break
    return -d*np.sum(np.cosh(th)*Lg[0])/(2*pi)
def strace(t): return (9*chan(t,9)+6*chan(t,6)+chan(t,1))/4
def one(L,nm=14,luscher=True):
    n=np.arange(-nm,nm+1); p=2*pi*n/L; w=np.sqrt(1+p*p)
    if luscher:
        q=np.linspace(-9,9,3601)+1e-7; dq=q[1]-q[0]
        for i in range(len(n)):
            tp=np.arcsinh(p[i]); f=(strace(q-tp+.5j*pi)-4).real
            w[i]-=dq/(2*pi)*np.sum((np.cosh(q)-np.tanh(tp)*np.sinh(q))*np.exp(-L*np.cosh(q))*f)
    return w
def two(L,c,Emax):
    out=[]; half=.5 if c!=6 else 0.; nm=int(L*Emax/(2*pi))+2; I=np.arange(-nm,nm+1)+half
    for a in I:
        for b in I:
            if b>=a: continue
            if np.sqrt(1+(2*pi*a/L)**2)+np.sqrt(1+(2*pi*b/L)**2)>Emax+3: continue
            t1,t2=np.arcsinh(2*pi*a/L),np.arcsinh(2*pi*b/L)
            for _ in range(200):
                x=chi(t1-t2,c); f1=L*np.sinh(t1)+x-2*pi*a; f2=L*np.sinh(t2)-x-2*pi*b; D=dchi(t1-t2,c)
                A=L*np.cosh(t1)+D; C=L*np.cosh(t2)+D; det=A*C-D*D
                d1=(C*f1+D*f2)/det; d2=(A*f2+D*f1)/det; m=max(abs(d1),abs(d2)); k=min(1,.5/m) if m>0 else 1
                t1-=k*d1; t2-=k*d2
                if m<1e-11: break
            if abs(t1-t2)<1e-7: continue
            out.append(np.cosh(t1)+np.cosh(t2))
    return np.array(out)
CACHE={}
def spec(L):
    k=(round(L,9),FLIP)
    if k not in CACHE: CACHE[k]=(one(L),{c:two(L,c,9.) for c in(9,6,1)})
    return CACHE[k]
def hh(R,L,twist=False,order=2):
    w,tw=spec(L); a=(2 if twist else 4)*np.sum(np.exp(-R*w)); m={9:3,6:0,1:1} if twist else {9:9,6:6,1:1}
    b=sum(m[c]*np.sum(np.exp(-R*tw[c])) for c in m)
    return a+(b-a*a/2 if order>1 else 0.)
def P(x,**k): return 2*hh(x,2*x,**k)-hh(2*x,2*x,**k)
def W(x): return 1-np.exp(hh(x,2*x,True)-hh(x,2*x))
if __name__=="__main__":
    print("E0(L): ",*["L=%g %.6f (leading %.6f)"%(L,E0(L),e) for L,e in((1,-4/pi*.6019072302),(3,-4/pi*.0401564311),(5,-4/pi*.0040446134))])
    print("phase shift tables chi(1), chi(40):",{c:(round(float(chi(1.,c)),4),round(float(chi(40.,c)),4)) for c in(9,6,1)})
    print("Exchange test: X = [-R E0(L)+h(R;L)] - [-L E0(R)+h(L;R)] must vanish; also with h to order 1, and PLANTED S -> 1/S")
    for R,L in((2,3),(2,4),(2.5,4),(3,4),(3,6),(4,5)):
        e1,e2=E0(L),E0(R); v=[-R*e1+hh(R,L,order=o)+L*e2-hh(L,R,order=o) for o in(2,1)]
        FLIP=-1; vp=-R*e1+hh(R,L)+L*e2-hh(L,R); FLIP=1
        print("  R=%.1f L=%.1f h=%.5f X=%+.6f order1 %+.6f PLANTED %+.6f"%(R,L,hh(R,L),*v,vp))
    print("   x=mT  t(T;2T)   P        W       P(order 1)")
    for x in(1.5,2,2.5,3,3.5,4,4.5,5,6): print("  %5.2f %.6f %.6f %.6f %.6f"%(x,np.expm1(hh(x,2*x)),P(x),W(x),P(x,order=1)))
