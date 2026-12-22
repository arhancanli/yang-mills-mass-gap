import itertools, random, math
import numpy as np
from mpmath import mp, mpf, cosh, sinh, acosh, cos, pi, log, tanh, exp, coth
mp.dps=60
def Z(n,m,K):
    K=mpf(K)
    def g(l):
        if l==0: return 2*K+log(tanh(K))
        return acosh(cosh(2*K)*coth(2*K)-cos(pi*l/n))
    P=[mpf(1)]*4
    for q in range(n):
        a=m*g(2*q+1)/2; b=m*g(2*q)/2
        P[0]*=2*cosh(a);P[1]*=2*sinh(a);P[2]*=2*cosh(b);P[3]*=2*sinh(b)
    # signed gamma_0 carries the sign of the last product
    return (2*sinh(2*K))**(mpf(n*m)/2)*(P[0]+P[1]+P[2]+P[3])/2
def brute(n,m,K):
    t=0.
    for s in itertools.product((1,-1),repeat=n*m):
        e=sum(s[i*m+j]*(s[((i+1)%n)*m+j]+s[i*m+(j+1)%m]) for i in range(n) for j in range(m)); t+=math.exp(K*e)
    return t
print("kaufman vs brute",[float(Z(n,m,.3)/brute(n,m,.3)) for n,m in((3,3),(3,4),(4,4))])
ok=True;worst=[0,0,0]
for K in (.1,.2,.25,.3,.35):
    zc={}
    def LZ(n,m):
        a,b=min(n,m),max(n,m)
        if (a,b) not in zc: zc[a,b]=log(Z(a,b,K))
        return zc[a,b]
    p=lambda n,w:2*LZ(n,w)-LZ(2*n,w)
    for L in (4,6,8,12,16):
        idn=p(L,4*L)-(2*p(L,2*L)-2*p(2*L,L)+p(2*L,2*L)); ok&=abs(idn)<mpf(10)**-40
        P0=max(p(L,L),p(L,2*L))
        if P0<=mpf(1)/12:
            worst[0]=max(worst[0],float(p(L,4*L)/P0/3))
            worst[1]=max(worst[1],max(float(p(L,v)/P0/12) for v in range(L,4*L+1)))
        e=p(L,2*L)
        if 3*e<=.25: worst[2]=max(worst[2],float(p(2*L,4*L)/(2.6*9*e*e)))
print("identity ok",ok,"ratio to claimed bounds (must be <=1):",worst)
# covariance bound with positive transfer operators
rng=np.random.default_rng(1);w=0
for _ in range(4000):
    d=rng.integers(2,7);lam=np.sort(rng.random(d))[::-1];lam/=lam[0];lam[1:]*=rng.uniform(.2,.98)
    A,B=(rng.standard_normal((d,d)) for _ in range(2));A/=np.linalg.norm(A,2);B/=np.linalg.norm(B,2)
    M=int(rng.integers(12,60));wd=int(rng.integers(0,2));m1=int(rng.integers(1,M//2-2*wd));m2=M-m1-2*wd
    T=lambda m:np.diag(lam**m)
    z=(lam**M).sum();Sp=(lam[1:]**(M/2)).sum()
    if Sp>.5: continue
    c=np.trace(A@T(m1)@B@T(m2))/z-np.trace(A@T(M-wd))*np.trace(B@T(M-wd))/z**2
    w=max(w,abs(c)/(lam[1]**m1+8*Sp))
print("covariance ratio",w)
# coupled recursion
w=0
for _ in range(4000):
    N=int(rng.integers(2,40));r=np.sort(rng.uniform(1,50,N+2));a=rng.random(N+2);a*=min(1,.0999/ (a[1:N+1]/r[1:N+1]).sum());th=rng.random(N+2)*10.**(-rng.uniform(0,3)*np.arange(N+2)/3)
    D=np.zeros(N+2);V=np.zeros(N+2);V[N]=th[N+1]
    for m in range(N,0,-1):
        V[m-1]=V[m]/3+D[m]/(4*r[m])+th[m]; D[m-1]=D[m]*(1+a[m]/r[m])+4*a[m]/3*V[m]+th[m]
    T=[th[m+1:N+2].sum() for m in range(N+1)]
    U=[T[m]+4/3*sum(a[j]*T[j] for j in range(m+1,N+1)) for m in range(N+1)]
    w=max(w,max(D[m]/(U[m]*20/17) for m in range(N+1)))
print("recursion ratio",w)
