"""2D O(N) model, weight exp(b N sum s.s'), torus n^2: leading order and first 1/N correction.
   log Z = N F0 + F1 + O(1/N);  F1 = V log b - (1/2) sum_p log B(p), B(p) = Fourier transform of G(x)^2, b = G(0; m^2).
   D = 4 log Z_n - log Z_2n = N D0 + D1.  Step function at fixed b: D(2n) as a function of D(n) = N d:  D(2n) = N s0(d) + s1(d) + O(1/N).
   Exact derivatives in b. Floating point, not a proof."""
import numpy as np
from scipy.optimize import brentq
def base(n):
    k=4*np.sin(np.pi*np.arange(n)/n)**2; return k[:,None]+k[None,:]
P={n:base(n) for n in (4,8,16,32,64,128,256,512)}
def solve(n,b):
    q=P[n]; f=lambda x: np.mean(1/(q+np.exp(x)))-b
    return np.exp(brentq(f,-60,12,xtol=1e-14,rtol=1e-15))
def F(n,b,plant=False):
    q=P[n]; V=n*n; m=solve(n,b); g=1/(q+m); G=np.fft.ifft2(g).real; dG=-np.fft.ifft2(g*g).real   # G(x), dG/dm2, with (1/V) sum_p
    B=np.fft.fft2(G*G).real; dB=np.fft.fft2(2*G*dG).real; dm=-1/B[0,0]                          # B(0)=sum_x G^2 = (1/V) sum g^2
    F0=b*m*V/2-0.5*np.sum(np.log(q+m))-V/2*np.log(b); F1=V*np.log(b)-0.5*np.sum(np.log(B))
    return m,F0,V*(m-1/b)/2,F1,V/b-0.5*(np.sum(dB/B)-(dB[0,0]/B[0,0] if plant else 0))*dm      # m2, F0, F0', F1, F1'
def D(n,b,**k):
    A,B=F(n,b,**k),F(2*n,b,**k); return [4*x-y for x,y in zip(A[1:],B[1:])]+[A[0]]
if __name__=="__main__":
    h=1e-5
    for n,b in ((8,.3),(16,.6)): print("derivative check n=%d b=%.1f:"%(n,b),[float(round((F(n,b+h)[i]-F(n,b-h)[i])/2/h-F(n,b)[i+1],6)) for i in (1,3)])
    print("large b, n=8,b=300: b D0' = %.4f (3/2), b D1' = %.4f (-3/2);  PLANTED without the constant mode of B: %.2f"%(300*D(8,300.)[1],300*D(8,300.)[3],300*D(8,300.,plant=True)[3]))
    print("fixed b: D' = N D0' + D1'; ratio r = -D1'/D0' : first-order sign holds for N > r")
    for n in (4,16,64,256):
        r=[]
        for b in np.concatenate([np.arange(.02,1.0,.02),np.arange(1,12,.25)]):
            d=D(n,b); 
            if d[1]>1e-7: r.append((-d[3]/d[1],b,d[1]>0))
        print("  n=%d  largest r = %.2f at b = %.2f; r at b=11.75: %.3f; D0'>0 at all %d points: %s"%(n,max(r)[0],max(r)[1],r[-1][0],len(r),all(x[2] for x in r)))
    print("step function: d, d-s0, thr = s1/(d-s0): D(n) - D(2n) = N (d-s0) - s1 > 0 iff N > thr;\n thr2 = the same with D = (N-1) d held fixed instead of D = N d. Columns: d-s0, thr, thr2 for n = 16, 64, 128")
    for t in (1e-3,1e-2,.05,.1,.2,.4,.6,.8,1.0,1.25,1.5,2.0,2.5,3.5,4.5,6.,8.):
        out=[]
        for n in (16,64,128):
            f=lambda b: D(n,b)[0]-t
            b=brentq(f,.03,3000.); a,c=D(n,b),D(2*n,b); q=c[1]/a[1]; s1=c[2]-q*a[2]; out.append((a[0]-c[0],s1/(a[0]-c[0]),(s1+c[0]-t*q)/(a[0]-c[0]),b,n*a[4]**.5))
        print("  d=%.3f"%t,"  ".join("| %.5f %.3f %.3f (b=%.3f R=%.2f)"%o for o in out),flush=True)
    print("RESULT bign done")
