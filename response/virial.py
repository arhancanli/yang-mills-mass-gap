# one variable, continuous time: E_k' = <k|v|k>-<0|v|0> = -E_nu[A' r_k'^2], A=(2/nu) int g nu, g = L^-1(v-<v>); and E'_k >= E_k/Lip^2 for the monotone map
import numpy as np
from scipy.linalg import eigh_tridiagonal
def sol(U,x):
    h=x[1]-x[0]; e,f=eigh_tridiagonal(1/h**2+U,-0.5/h**2*np.ones(len(x)-1),select='i',select_range=(0,8)); return e,f/np.sqrt(h)
def test(U,v,x,name):
    h=x[1]-x[0]; e,f=sol(U,x); nu=f[:,0]**2; E=e-e[0]
    v0=(v*nu).sum()*h; cs=lambda y:np.concatenate([[0],np.cumsum((y[1:]+y[:-1])/2)*h])
    m=nu>1e-12*nu.max(); 
    gp=-2*cs((v-v0)*nu)/np.maximum(nu,1e-300); gp[~m]=0; g=cs(gp); g-= (g*nu).sum()*h
    A=2*cs(g*nu)/np.maximum(nu,1e-300); A[~m]=0; S=np.gradient(A,h); S[~m]=0
    b=nu>1e-6*nu.max(); out=[]
    for k in (1,2,3,4):
        r=f[:,k]/np.where(m,f[:,0],1); rp=np.gradient(r,h); rp[~m]=0
        out.append(((v*(f[:,k]**2-nu)).sum()*h, -(S*rp**2*nu).sum()*h, E[k]))
    s=0.25; e2,f2=sol(U+s*v,x); nu2=f2[:,0]**2
    c1,c2=cs(nu),cs(nu2); c1/=c1[-1]; c2/=c2[-1]; ok=(c1>1e-7)&(c1<1-1e-7)
    y=np.interp(c1[ok],c2,x); Lip=np.max(np.interp(x[ok],x,nu)/np.interp(y,x,nu2)); 
    print(name,"E' direct/identity:"," ".join("%.4f/%.4f"%(a,b_) for a,b_,_ in out),"| max|E'|/E %.3f, 2 sup|S| %.3f"%(max(abs(a)/q for a,_,q in out),2*np.abs(S[b]).max()),
      "| step 0.25: min E'k/Ek %.3f >= 1/Lip^2 %.3f"%(min((e2[k]-e2[0])/E[k] for k in range(1,7)),1/Lip**2))
x=np.linspace(-6,6,6001)
test(x**2/2,-np.cos(x)*0-x**2/4,x,"oscillator, mass term ")
test(x**2/2,np.cos(2*x)/2,x,"oscillator, cos(2x)/2 ")
test(x**4/4,np.cos(2*x)/2,x,"quartic, cos(2x)/2    ")
for mu in (2,3,4):
    test((x**2-mu)**2/2*1.0+0.02*x,-0.08*x,x,f"double well mu={mu}, tilt 0.02 x, v=-0.08 x")
