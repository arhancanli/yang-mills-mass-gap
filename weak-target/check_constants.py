import math
from scipy.optimize import brentq
tau=lambda s: brentq(lambda t:(1+t)**2/(1+t*t)-(1+s)**4,0,1)
# (a) tau(x)<=2x(1+2x) for 0<x<=0.06 : margin of g(2x+4x^2)-(1+x)^4
g=lambda t:(1+t)**2/(1+t*t)
print("min margin/x^2",min((g(2*x+4*x*x)-(1+x)**4)/x**2 for x in [0.06*k/2000 for k in range(1,2001)]))
s=1/90;x=s
for _ in range(3): x=2*x*(1+2*x); print("bound",x)
print("(tau^3/s)^2 <=",(x/s)**2,"needs <= 90")
P=1/46; r=math.exp(P)-1; t=brentq(lambda t:2*t/(1+t*t)-r,0,1); print("P=1/46 -> t<=",t,"1/90=",1/90)
# (b) D(2^k L) from P(L)<=1/46
for k in range(1,12):
    s=(90*t)**(2**(k-1))/90; a=[s]
    for _ in range(3): a.append(2*a[-1]*(1+2*a[-1]))
    D=sum(c*2*y*y for c,y in zip((8,4,2,1),a)); print(k,"D(2^k L)<=%.3g"%D,"ok" if D<2**-13 else "")
# (c) constraints of CORE Theorem 2 for Z_z=1+(-1)^{z01z23+z02z13+z03z12}
import itertools
bad=0
for m in itertools.product((0,1),repeat=3):           # spatial twist (12),(13),(23)
    for e in itertools.product((0,1),repeat=3):       # temporal (01),(02),(03)
        par=(e[0]*m[2]+e[1]*m[1]+e[2]*m[0])%2; Z=1+(-1)**par
        vals=[1,(-1)**par]                             # two levels, eigenvalue of the centre flip on each
        bad+= (sum(vals)!=Z)
print("two-vacuum family: 64 twisted numbers = traces of two levels, mismatches",bad)
