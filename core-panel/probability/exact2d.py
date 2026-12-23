# exact 2D numbers: Ising (Kaufman) and O(N) at N=infinity (saddle point). P_T = 2 log Z(T x 2T) - log Z(2T x 2T)
import numpy as np
from math import log,pi
def lZising(n,m,K):
    # Kaufman 1949; n rows m columns, returns log Z
    k=np.arange(2*n); c=np.cosh(2*K)/np.tanh(2*K)-np.cos(pi*k/n)
    g=np.arccosh(np.maximum(c,1.0)); g[0]=2*K+log(np.tanh(K))     # signed gamma_0
    o=g[1::2]; e=g[0::2]
    lc=lambda x: np.sum(np.logaddexp(m*x/2,-m*x/2))
    def ls(x):
        s=1.0;t=0.0
        for y in m*x/2:
            if y==0: return 0.0,-np.inf
            s*=np.sign(y); t+=abs(y)+np.log1p(-np.exp(-2*abs(y)))
        return s,t
    s1,l1=ls(o); s2,l2=ls(e)
    a=[(1,lc(o)),(s1,l1),(1,lc(e)),(s2,l2)]
    M=max(x[1] for x in a)
    return -log(2)+n*m/2*log(2*np.sinh(2*K))+M+log(sum(s*np.exp(l-M) for s,l in a))
def Pis(T,K): return 2*lZising(2*T,T,K)-lZising(2*T,2*T,K)
# check against brute force 2x2... (periodic 3x3)
import itertools
def brute(n,m,K):
    z=0
    for c in itertools.product([1,-1],repeat=n*m):
        s=np.array(c).reshape(n,m); z+=np.exp(K*np.sum(s*np.roll(s,1,0)+s*np.roll(s,1,1)))
    return log(z)
print("Ising check 3x4:",lZising(3,4,.4),brute(3,4,.4))
print("ISING  T  max dP/dK | dP/dK at P=.058 | K dP/dK at 1.03Kc, 1.1Kc | P at 1.1Kc")
Kc=.5*np.log(1+2**.5)
for T in (2,4,8,16,32,64):
    Ks=np.arange(.2,.60,.0005); p=np.array([Pis(T,K) for K in Ks]); d=np.gradient(p,Ks)
    i=np.argmax(p>.058); D=lambda K:(Pis(T,K+1e-4)-Pis(T,K-1e-4))/2e-4
    print(T,round(d.max(),2),round(d[i],2),round(1.03*Kc*D(1.03*Kc),4),round(1.1*Kc*D(1.1*Kc),4),round(Pis(T,1.1*Kc),4))
# N = infinity: b = G_box(0;m^2),  P'/N = V (m_T^2 - m_2T^2), V = 2T^2
def kk(n): return 4*np.sin(pi*np.arange(n)/n)**2
def msq(n,m,b):
    K=(kk(n)[:,None]+kk(m)[None,:]).ravel(); V=n*m
    lo,hi=1/(V*b)*(1-1e-13),1/b
    for _ in range(200):
        x=(lo*hi)**.5
        if np.mean(1/(x+K))>b: lo=x
        else: hi=x
    return x
print("N=inf  T : min over b>=0.3 with P/N>=th of b P'/N, th=.02,.058 ; and value of (b, P/N, mT) at the minimum")
for T in (4,8,16,32,64):
    bs=np.concatenate([np.arange(.02,3,.02),np.arange(3,30,.5)]); pp=np.array([2*T*T*(msq(T,2*T,b)-msq(2*T,2*T,b)) for b in bs])
    P=np.concatenate([[0],np.cumsum((pp[1:]+pp[:-1])/2*np.diff(bs))])
    out=[]
    for th in (.02,.058):
        ok=P>=th; j=np.where(ok)[0][np.argmin((bs*pp)[ok])]; out.append((round((bs*pp)[j],4),round(bs[j],2),round(P[j],3)))
    print(T,out,"b P'/N at b=1,2,29:",[round(float(np.interp(x,bs,bs*pp)),3) for x in (1,2,29)], "max P'/N",round(pp.max(),3))
