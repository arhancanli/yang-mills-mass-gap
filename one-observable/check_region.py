# 2D SU(2): are the zeros of Z_b(n) confined to Re(n^2*1.5/b) <= const, uniformly in n?  (region hypothesis of Theorem 6)
# Also: heat-kernel limit sum_{k>=1} exp(-A(k^2-1)/2), and 2-constants inequality on that exact D.
import numpy as np, math
from scipy.special import ive
def W(N,b):
    k=np.arange(1,140); I=ive(k,complex(b)); r=I/I[0]; ok=np.abs(r)>1e-200; return np.sum(np.exp(N*N*np.log(r[ok])))
def H(A): k=np.arange(1,400); return np.sum(np.exp(-A*(k*k-1)/2))
def newton(f,z,scale):
    for _ in range(100):
        d=1e-6*abs(z)*scale; v=f(z); g=(f(z+d)-f(z-d))/(2*d)
        if not(np.isfinite(v) and np.isfinite(g)) or g==0: return None
        s=v/g; m=.05*abs(z); s=s if abs(s)<m else s*m/abs(s); z=z-s
        if abs(s)<1e-11*abs(z): return z if abs(f(z))<1e-7 else None
    return None
hz=[]
for re in np.geomspace(.02,3,14):
    for im in np.geomspace(.05,12,26):
        z=newton(H,complex(re,im),1.)
        if z is not None and z.real>1e-3: hz.append(z)
print("heat kernel: zeros A found %d, max Re A = %.4f at A=%s"%(len(hz),max(z.real for z in hz),max(hz,key=lambda z:z.real)))
for N in (4,8,16,32):
    zs=[]
    for z in {complex(round(z.real,6),round(z.imag,6)) for z in hz}:
        w=newton(lambda b:W(N,b),1.5*N*N/np.conj(z)/1.0*0+ (N*N/z),1./N)   # start from A=N^2/b (Casimir (k^2-1)/2 -> r_k ~ exp(-(k^2-1)/(2b)))
        if w is not None and w.real>0: zs.append(w)
    if zs: print("  N=%d zeros %d  max Re(N^2/b)=%.4f"%(N,len(zs),max((N*N/w).real for w in zs)))
def D(A): return 4*np.log(H(A))-np.log(H(4*A))
A1=max(z.real for z in hz)+.05; gl=np.linspace(-60,60,4001)
def Dc(re):  # continuous branch along vertical line from the real axis
    y=np.linspace(0,60,6001); l1=np.unwrap([np.angle(H(re+1j*t)) for t in y]); l4=np.unwrap([np.angle(H(4*(re+1j*t))) for t in y])
    m1=np.array([math.log(abs(H(re+1j*t))) for t in y]); m4=np.array([math.log(abs(H(4*(re+1j*t)))) for t in y]); return np.abs(4*(m1+1j*l1)-(m4+1j*l4)).max()
print("heat kernel: sup |D| on Re A = A1 = %.3f is %.4f (bounded); D(real A): "%(A1,Dc(A1)),[(a,float("%.3g"%D(a).real)) for a in (A1,1,2,4,8)])
b1=4*22/(24*math.pi**2); print("SU(2): slope b_1 in beta=4/g^2 units %.4f, critical half-width pi b1/2 = %.4f, per doubling %.4f"%(b1,math.pi*b1/2,b1*math.log(2)))
K2=10;q=2;B=max(q+K2-1,8*q);A=math.log10(3)+B*math.log10(9)+(q+1)*math.log10(2*q*(q+1)); print("Q=1: q=2, B=%d, log10 A=%.2f, log10 eps(1) about %.1f"%(B,A,-6*A-math.log10(9*4.5)))
