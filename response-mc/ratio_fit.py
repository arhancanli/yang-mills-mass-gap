# polynomial q(y), y = 2.4 t - 1, t = B/(B+4), with I2(B)/I1(B) = t q(y), 0 <= B <= 18 ; used by box.c
import numpy as np, sys
from scipy.special import ive
B=np.concatenate([np.linspace(1e-3,1,400),np.linspace(1,18,4000)]);t=B/(B+4);r=ive(2,B)/ive(1,B);y=2.4*t-1
c=np.polynomial.chebyshev.Chebyshev.fit(y,r/t,10,domain=[-1,1]).convert(kind=np.polynomial.Polynomial).coef
print("#define RD %d\nstatic const float RC[RD+1]={%s};"%(len(c)-1,",".join("%.9ef"%x for x in c)))
c32=c.astype(np.float32);t32=t.astype(np.float32);y=np.float32(2.4)*t32-np.float32(1);q=np.zeros_like(t32)
for a in c32[::-1]: q=q*y+a
print("max abs error float32",np.abs(q*t32-r).max(),file=sys.stderr)
