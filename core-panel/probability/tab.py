# P by integration of P' (cubic interpolation from P'(0)=0), b P', slope at P=.058, mean curvature is separate
import numpy as np,sys
from scipy.interpolate import CubicSpline
d=[l.split() for l in open('on_mc.log') if l[0] in '23' and len(l.split())==5]
for N in ('3','2'):
    for T in ('2','4','8'):
        r=np.array([[float(x) for x in l[2:]] for l in d if l[0]==N and l[1]==T])
        if len(r)<5: continue
        z=[0,.1,.2] if T=='8' else [0]; o=[0]*len(z); b=np.r_[z,r[:,0]]; p=np.r_[o,r[:,1]]; e=np.r_[o,r[:,2]]; # P' = O(b^(2T-1))
        cs=CubicSpline(b,p); P=np.array([cs.integrate(0,x) for x in b])
        g=np.arange(.02,2.6,.005); Pg=np.array([cs.integrate(0,x) for x in g]); i=np.argmax(Pg>.058)
        ok=P>=.058; q=b*p; j=np.where(ok)[0][np.argmin(q[ok])]
        print("O(%s) T=%s | at P=.058: b=%.2f slope P'=%.2f bP'=%.2f | max P' %.2f | min b P' where P>=.058 (grid): %.2f(%.2f) at b=%.1f"%(N,T,g[i],cs(g[i]),g[i]*cs(g[i]),p.max(),q[j],b[j]*e[j],b[j]))
        print("   b:P:bP'(err) "+"  ".join("%.1f:%.2f:%.2f(%.2f)"%(b[k],P[k],q[k],b[k]*e[k]) for k in range(1,len(b)) if b[k]>=.8 and (round(b[k]*5)%2==0 or b[k]>2.6)))
