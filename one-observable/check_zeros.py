# Checks of Theorem 6 (zero-free disc => step of the border) in 2D Ising and 2D SU(2); constants of the 4D statement; sign failure in Ising.
import numpy as np, math, re, time
from scipy.special import ive
t0=time.time(); ETA=2.0**-13
src=open('./one-observable/check_observable.py').read()
exec(src[src.index('def lZ'):src.index('def brute')])
def DI(K,n,h=1e-20):
    z=4*lZ(n,n,K+1j*h)-lZ(2*n,2*n,K+1j*h); return z.real, z.imag/h
print("## constants"); x=1.125+math.sqrt(1.125**2-1); print("Chebyshev base",x," 1/log(2/base)",1/math.log(2/x)," C0*eta",2431*ETA," log",-math.log(2431*ETA))
def need(n): 
    M=385*n**4; m=math.ceil(math.log(4*M/ETA)/math.log(2/x)); return m,(m*math.log(x)+math.log(4/ETA)-math.log(2431))/-math.log(2431*ETA)
for k in (0,5,10,20,40,80): m,p=need(4*2**k); print("  k=%d m=%d 2^j>=%.1f  formula 48+5.8k=%.1f j=%d"%(k,m,p,48+5.8*k,math.ceil(math.log2(48+5.8*k))))
print("## lemma: extremal check, f=eps*T_m-type growth: random polynomials/holomorphic f, |f|<=M on disc 1/2, small on [-1/4,0]")
print("## Ising sign: u per bond (energy) at n and 2n, K=.48")
h=1e-20
for n in (8,16,32):
    u=lambda N:lZ(N,N,.48+1j*h).imag/h/(2*N*N); print("  n=%d u(n)-u(2n)=%.3e"%(n,u(n)-u(2*n)))
def bis(D,n,lo,hi):
    for _ in range(90):
        m=(lo+hi)/2
        if D(m,n)[0]>=ETA: hi=m
        else: lo=m
    return hi
print("## Ising: border, nearest zero of Z(n)Z(2n) to x1=K*(n/2^j)")
def W(N,K):
    K=np.complex128(K); return np.exp(lZ(N,N,K)-lZ(N,N,K.real).real)
def zeros(N,Wf,starts):
    out=[]
    for z in starts:
        for _ in range(60):
            d=1e-6/N; f=Wf(N,z); g=(Wf(N,z+d)-Wf(N,z-d))/(2*d)
            if not np.isfinite(f) or g==0: break
            s=f/g; 
            if abs(s)>.5/N: s*=.5/N/abs(s)
            z=z-s
            if abs(s)<1e-13: out.append(z); break
    return out
Kc=.5*math.log(1+math.sqrt(2)); Ks={}
for n in (4,8,16,32,64,128,256): Ks[n]=bis(DI,n,.02,Kc)
for n in (16,32,64,128):
    zs=[z for N in (n,2*n) for z in zeros(N,W,[Kc+(a+1j*c)/N for a in (-.6,-.3,0,.3) for c in (.3,.7,1.1,1.6)]) if abs(z.imag)>1e-6]
    for j in (1,2):
        x1=Ks[n>>j]; r=min(abs(z-x1) for z in zs); zz=min(zs,key=lambda z:abs(z.imag))
        print("  n=%d j=%d x1=%.5f radius=%.4f step=%.5f step/radius=%.3f  lowest zero %.4f%+.4fi, n*Im=%.3f"%(n,j,x1,r,Ks[n]-x1,(Ks[n]-x1)/r,zz.real,zz.imag,n*abs(zz.imag)))
print("## 2D SU(2): same")
def WS(N,b):
    k=np.arange(1,120); I=ive(k,complex(b)); r=I/I[0]; return np.sum(np.exp(N*N*np.log(r[np.abs(r)>1e-250])))
def DS(b,n):
    k=np.arange(1,140); I=ive(k,b); I=I[I>1e-290]; l=np.log(I/I[0])[1:]; return (4*np.log1p(np.exp(n*n*l).sum())-np.log1p(np.exp(4*n*n*l).sum()),0)
Bs={n:bis(DS,n,.01,40*n*n/16.) for n in (2,4,8,16,32)}
for n in (4,8,16):
    x1=Bs[n//2]; best=9e9
    for N in (n,2*n):
        for a in np.linspace(-.5,3,12):
            for c in np.linspace(.3,3.5,12):
                z=x1*(1+a)+1j*x1*c
                for _ in range(80):
                    d=1e-6*abs(z)/N; f=WS(N,z); g=(WS(N,z+d)-WS(N,z-d))/(2*d)
                    if not np.isfinite(f) or not np.isfinite(g) or g==0: z=None;break
                    s=f/g; lim=.05*abs(z)
                    if abs(s)>lim: s*=lim/abs(s)
                    z=z-s
                    if abs(s)<1e-11*abs(z): break
                else: z=None
                if z is not None and abs(WS(N,z))<1e-6: best=min(best,abs(z-x1))
    print("  n=%d x1=b*(n/2)=%.3f radius=%.3f radius/x1=%.2f step=%.3f"%(n,x1,best,best/x1,Bs[n]-x1))
print("[%.1fs]"%(time.time()-t0))
