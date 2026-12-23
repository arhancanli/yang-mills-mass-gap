# Referee 5: (1) 0.07 by seven stages, L -> infinity and L = 10^6; (2) is 0.030 / 1/46 kept by one doubling at small L; (3) 0.030 contains 1/46
import math,re
exec(open('recursion5.py').read().split("for P,L0,mL in")[0])
def best(z,c0=None):
    # z = -log r; largest z-3C(b) with b slightly above r (L->infinity: b -> r)
    return z-3*C(math.exp(-z))
for L in (None,10**6):
    t=[1,2,3,5,8,14,25]; z=-math.log(phinv(0.058)); 
    for a,b in zip(t,t[1:]):
        if L is None: c=3*C(math.exp(-z)); z=(z-c)*b/a+c
        else:
            s=a*L; B=math.exp(-z)*(1+4e-5); c=3*C(B); assert math.exp(-z)*math.exp(c/s)<B
            m=(z-c*(1+1/s))/s; z=m*b*L+c
    print("L",L,"rate*L after stage 25:",(z-3*C(math.exp(-z)))/25)
print("one stage:",best(-math.log(phinv(0.058))))
def double(P,L):
    r=phinv(P)
    for s in range(L,2*L):
        x=r
        for _ in range(3): x=U(1+1/s,x)
        r=x**(1+1/s)
    return phi(r)
for P,n in ((0.030,'0.030'),(1/46,'1/46'),(0.058,'0.058')):
    print(n,"bound on P(2L) by the recursion:",{L:round(double(P,L),5) for L in (1,2,3,4,8,17,64) if not(P>0.05 and L<17)})
