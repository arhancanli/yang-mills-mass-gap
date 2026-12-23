# free lattice scalar, isotropic, box T x (2T)^3: exact box number, Theorem C against the sup-norm theorem, quartic term at first order
import numpy as np
from scipy.optimize import brentq
def spec(m2,w,g=1.0):
    k=2*np.pi*np.arange(w)/w; l=4*np.sin(k/2)**2
    D=(g*(l[:,None,None]+l[None,:,None]+l[None,None,:])+m2).ravel()
    return D,2*np.arcsinh(np.sqrt(D)/2)
def L1(n,om): return -np.log1p(-np.exp(-n*om)).sum()        # log(1+t(n))
def P(n,om): return 2*L1(n,om)-L1(2*n,om)
def c(n,D,om): return (1/(2*np.sinh(om)*np.tanh(n*om/2))).sum()/len(om)  # <phi^2>
ph=lambda r:2*np.log1p(r)-np.log1p(r*r)
print("T  m2: P=1/92 | 2log(1+t)=1/46 | delta=allowed amplitude of delta*cos(phi) | same to 0.058 | sup-norm Thm1 (1/92)/(32T^4) | ratio | true first-order shift e^(-c/2)")
for T in (2,3,4,6,8,16,32):
    w=2*T; f=lambda x,t:P(T,spec(np.exp(x),w)[1])-t
    a=np.exp(brentq(f,-14,9,args=(1/92,)))
    h=lambda x,t:2*L1(T,spec(np.exp(x),w)[1])-t
    b=np.exp(brentq(h,-14,9,args=(1/46,))); b2=np.exp(brentq(h,-14,9,args=(0.058,)))
    D,om=spec(a,w); s=1/92/(32*T**4)
    print(f"{T:2d} {a:.4f} {b:.4f} {a-b:.4f} {a-b2:.4f} {s:.2e} {(a-b)/s:.2e} {np.exp(-c(T,D,om)/2):.3f}")
print("gradient terms: D -> (1-d)D, any curvature Hess V >= -d D.  exponent: log t(n;(1-d)D)/log t(n;D)")
for T in (2,4,8,16):
    w=2*T; a=np.exp(brentq(lambda x:P(T,spec(np.exp(x),w)[1])-1/92,-14,9))
    r=[]
    for d in (0.1,0.2,0.3):
        t0=np.expm1(L1(T,spec(a,w)[1])); t1=np.expm1(L1(T,spec(a*(1-d),w,1-d)[1])); r.append((np.log(t1)/np.log(t0),np.sqrt(1-d)))
    d=brentq(lambda d:2*L1(T,spec(a*(1-d),w,1-d)[1])-1/46,0,0.9)
    print(T,"  ".join("%.4f (%.4f)"%x for x in r)," allowed d to 1/46: %.3f"%d)
print("quartic term lam*sum phi^4, first order: dlogP/dlam exact; the same from the mass shift 12*c; volume count 2|B2|; mean-field |E'|/E of one particle at rest = 6c/(sinh om0 * om0)")
for T in (2,4,8,16):
    w=2*T; m2=np.exp(brentq(lambda x:P(T,spec(np.exp(x),w)[1])-1/92,-14,9)); D,om=spec(m2,w); V=w**3
    c1,c2=c(T,D,om),c(2*T,D,om); p=P(T,om)
    dP=3*2*T*V*(c2*c2-c1*c1)       # P=2logZ1-logZ2, dlogZ=-N<phi^4>
    dm=T*V*(c2-c1)                 # dP/dm2 = (1/2)*2TV*(c2-c1)
    e=1e-5; num=(P(T,spec(m2+e,w)[1])-P(T,spec(m2-e,w)[1]))/(2*e)
    o0=om.min(); print(T,"c=%.4f"%c2,"dlogP/dlam %.2f"%(dP/p),"mass shift %.2f"%(12*c2*dm/p),"check dP/dm2 %.6f %.6f"%(dm,num),"count",2*16*T**4,"relative form const %.3f per lam"%(6*c2/(np.sinh(o0)*o0)))
