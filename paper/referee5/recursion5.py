# Referee 5: the finite recursion of Appendix H, step 5, with upward margins, for every L in 1..255 (floats + safety),
# thresholds 0.058 (L>=17) and 0.030 (L>=1), closing with step 6; and the continuum flow for 0.07.
import math
def phi(r): return 2*math.log1p(r)-math.log1p(r*r)
def phinv(p):
    lo,hi=0.0,1.0
    for _ in range(52):
        m=(lo+hi)/2
        if phi(m)<p: lo=m
        else: hi=m
    return hi*(1+1e-13)
def U(v,r): 
    p=2*v*math.log1p(r)-math.log1p(r**(2*v))
    if p>=math.log(2): return None
    return phinv(p+1e-15)
def C(b): return (1+b)/(1-b)*((1+b*b)*math.log1p(b)/b-b*math.log(b))
def closes(r,s,L,mL):
    # best b: scan; need -log r >= m s + c(1+1/s), r e^{c/s}<b, b<=1/4
    m=mL/L
    for i in range(1,60):
        b=r*(1+0.0008*i*i**0.5)
        if b>0.25: break
        c=3*C(b)*(1+1e-12)
        if r*math.exp(c/s)<b and -math.log(r)>=m*s+c*(1+1/s): return True
    return False
def run(P,L,mL,smax=3000):
    # tail wanted: r_s<=exp(-mL s/L) finally only for ratio bound: need closing at some s
    r=phinv(P); s=L; tail=r<=math.exp(-mL)
    while s<smax:
        if (s-L)%8==0 and closes(r,s,L,mL): return s,tail
        x=r
        for _ in range(3):
            if x>0.25: return None
            x=U(1+1/s,x)
            if x is None: return None
        if x>0.25: return None
        r=x**(1+1/s)*(1+1e-12); s+=1
        if r>math.exp(-mL*s/L): tail=False
    return None
for P,L0,mL in ((0.058,1,0.01),(0.030,1,0.01),(0.030,1,0.001),(0.058,1,0.001),(0.04445,1,0.01),(0.04445,1,0.0001)):
    ok=[];tails=[]
    T=list(range(L0,40))+list(range(40,257,24))+[255,256]
    for L in T:
        t=run(P,L,mL)
        if t: ok.append(L)
        if t and t[1]: tails.append(L)
    bad=[L for L in T if L not in ok]
    print("P",P,"mL",mL,"ratio bound not reached at L =",bad[:25],"; tail r_s<=e^(-mL s/L) fails before closing up to L =",[L for L in T if L not in tails][-1:],flush=True)
for L in (2,3):
  for P in (0.0444,0.04445,0.0445,0.0446,0.0448,0.045,0.046): print("L",L,P,run(P,L,1e-4))
# best rate at L=2 for given P
for P in (0.04445,0.0444,0.04439,0.02171):
    lo,hi=0,2.0
    for _ in range(14):
        m=(lo+hi)/2
        if run(P,2,m): lo=m
        else: hi=m
    print("L=2 P",P,"best m per lattice step (this recursion)",lo/2)
# continuum flow: dz/dt = z-3C(e^-z), rate = lim z e^-t
z=-math.log(phinv(0.058)); t=0; h=1e-3
f=lambda z:z-3*C(math.exp(-z))
while t<12:
    k1=f(z);k2=f(z+h*k1/2);k3=f(z+h*k2/2);k4=f(z+h*k3); z+=h*(k1+2*k2+2*k3+k4)/6; t+=h
    if z>600: break
print("continuum flow from 0.058: rate*L ->",z*math.exp(-t),"at t",t)
