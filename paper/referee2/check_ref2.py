# Referee 2, floating point checks. Not proofs. Planted wrong cases are marked.
import math
from math import log, exp, sqrt, pi, sin
def bis(f,a,b):
    for _ in range(200):
        m=(a+b)/2
        if f(a)*f(m)<=0: b=m
        else: a=m
    return (a+b)/2
# 1. Lemma 3.1
f=lambda s: 2*log(1+s)-log(1+s*s)-1/46
s=bis(f,0,.1); g=.01095
print("1 s=%.6f 90s=%.6f e^-g=%.6f ok=%s planted g=.01097 ok=%s"%(s,90*s,exp(-g),90*s<=exp(-g),90*s<=exp(-.01097)))
P=lambda k: exp(-g*2**k)/45
print("1 P(L6)<=1/108:",P(6)<=1/108,"P(L7):",P(7)<=1/108," D(L9)=%.2e D(L10)=%.3e 2^-13=%.3e"%(2431*P(8)**2,2431*P(9)**2,2**-13))
print("1 smallest finite-R constant times R0, k=10,11,12,14:",[round(g-log(2401)/2**k,5) for k in(8,9,10,11,12,14)])
# 2. range of periods: for R/R0>=2^11 is there k>=10 with 2^k in [R/4,R/2]
bad=[r for r in [2**11+0.25*i for i in range(200000)] if not any(r/4<=2**k<=r/2 for k in range(10,40))]
bad2=[r for r in [2**11-1-0.25*i for i in range(4000)] if any(r/4<=2**k<=r/2 for k in range(10,40))]
print("2 failures above 2^11:",len(bad)," successes just below 2^11 (must be 0):",len(bad2))
# 3. one-torus test
S=(1/.995)**2-1
print("3 S from tv=1/200: %.6f <=.01099 %s; planted tv=1/180: %.6f %s"%(S,S<=.01099,(1/(1-1/180))**2-1,(1/(1-1/180))**2-1<=.01099))
# 4. ladder
c1=11/(3*pi**2)
print("4 c1=%.6f c1 log2=%.5f (2/3)c1=%.5f drop=%.5f 1/4.03 log2=%.5f 1.5/c1=%.5f"%(c1,c1*log(2),2*c1/3,2*c1/3*log(2),log(2)/4.03,1.5/c1))
print("4 budget 3.4863e-5+1.6e-4=%.4e < 1/4160=%.4e"%(3.4863e-5+1.6e-4,1/4160))
# average drop: a chain with alternating drops, mean above the threshold, violates the fixed-drop condition
k=log(2)/4.03; ch=[.30,.05]*20
print("4 chain drops .30,.05: mean %.3f >= .172 %s; every step >= .172 %s"%(sum(ch)/len(ch),sum(ch)/len(ch)>=.172,all(x>=k for x in ch)))
# 5. Lemma 5.1 (ii): symbol of one alias, f f^*, depth K against N; power of the denominator
sinc=lambda x: 1.0 if x==0 else sin(x)/x
def term(u,Jm,k,L,line=True):
    # M=L^k; J grows by one per level up to Jm+k (largest allowed), all eps_j=1 for j=2..k (level m=0)
    M=L**k; b=(sinc(u/2)/sinc(u/(2*M)))**Jm
    for j in range(2,k+1): b*=sinc(u/(2*L**(j-1)))/sinc(u/(2*M))
    if line: b*=sinc(u/2)/sinc(u/(2*M))
    return b*b, 4*M*M*sin(u/(2*M))**2
for u in (1.1,7.3,13.0):
    t=[term(u,4,k,3)for k in range(2,9)]
    r=[abs(t[i][0]/t[-1][0]*t[-1][1]/t[i][1]-1) for i in range(6)]
    print("5 u=%.1f rel. change to deep limit, ratios per level:"%u,[round(r[i]/r[i+1],2) for i in range(5)])
Jm,k=4,6; u=5.0; M=3**k
pw=2*(Jm+(k-1)+1)  # power in f f^*: 2(J_K+1) with J_K=Jm+k-1
print("5 power of sinc(u/2M) in f f^*: %d; printed bound J_m+K-m = %d; printed bound holds: %s"%(pw,Jm+k,pw<=Jm+k))
# phase: with the adjoint left out (planted) the change is linear
import cmath
ph=[abs(cmath.exp(-1j*1.1/(2*3**k))-1) for k in range(2,8)]
print("5 planted, no adjoint: ratios",[round(ph[i]/ph[i+1],2) for i in range(5)])
# 6. S34 sum: with the disk radius it is small for large bbar; with (log b)^2 it is not summable
def tail(bb,h,n=2000000): return sum(h(bb+.0929*1.0986*0+.3715*1.0986*i) for i in range(1,n))
for bb in (1e2,1e4,1e6): 
    p=1.1-.02-.01; print("6 bbar=%.0e  int bound b^(1-p)/(.408(p-1)) = %.3f"%(bb,bb**(1-p)/(.408*(p-1))))
print("6 exponent with r_i=(log b)^2: 1/10-nu=0.09 <1: diverges")
