# Hierarchical (Migdal-Kadanoff) step for SU(2): f -> (f^{*4})^{p}, p=4 (D=4 gauge), p=8 (D=5); U(1) for comparison. High precision (mpmath-free: flint arb).
import sys, time
from flint import arb, arb_mat, ctx
ctx.prec=int(sys.argv[2]) if len(sys.argv)>2 else 700
mode=sys.argv[1]
from math import floor
N=240  # Gauss-Chebyshev (2nd kind) nodes theta_i = i pi/(N+1), exact for products of degree < 2N+1
pi=arb.pi()
if mode!='u1':
    th=[pi*i/(N+1) for i in range(1,N+1)]
    S=[[ (th[i]*(l+1)).sin()/th[i].sin() for l in range(N)] for i in range(N)]   # chi_l(theta_i), d=l+1
    w=[2*(t.sin()**2)/(N+1) for t in th]
    toF=arb_mat(S)                                   # coeffs a_l -> values
    toC=arb_mat([[w[i]*S[i][l] for i in range(N)] for l in range(N)])  # values -> a_l = int f chi_l
    dim=[l+1 for l in range(N)]
else:
    th=[2*pi*i/(2*N+1) for i in range(N+1)]           # even functions on the circle
    S=[[ (th[i]*l).cos()*(1 if l==0 else 2) for l in range(N+1)] for i in range(N+1)]
    w=[arb(1 if i==0 else 2)/(2*N+1) for i in range(N+1)]
    toF=arb_mat(S); toC=arb_mat([[w[i]*(th[i]*l).cos() for i in range(N+1)] for l in range(N+1)]); dim=[1]*(N+1)
def step(vals,p):
    a=(toC*arb_mat([[v] for v in vals])).entries()
    a=[a[l]/a[0]/dim[l] for l in range(len(a))]       # c_l
    f=(toF*arb_mat([[dim[l]*a[l]**4] for l in range(len(a))])).entries()
    return [x**p for x in f]
def coef(vals):
    a=(toC*arb_mat([[v] for v in vals])).entries(); return [a[l]/a[0]/dim[l] for l in range(4)]
def wil(b): return [ (arb(b)*(t.cos()-1)).exp() for t in th]
def beff(c1):  # Wilson coupling with the same c_1
    lo,hi=0.0,4000.0
    from scipy.special import ive
    f=(lambda b: ive(2,b)/ive(1,b)) if mode!='u1' else (lambda b: ive(1,b)/ive(0,b))
    c=float(c1)
    for _ in range(80):
        m=(lo+hi)/2
        if m==0 or f(m)<c: lo=m
        else: hi=m
    return lo
if __name__=='__main__':
    p=8 if mode=='d5' else 4
    for b in ([60,30,15,8] if mode=='su2' else [2,4,6,8] if mode=='u1' else [1,2,3,6]):
        v=wil(b); out=[]
        for k in range(400):
            be=beff(coef(v)[1]); out.append(be)
            if be<0.05 or be>2000 or k>(12 if mode!='su2' else 400): break
            v=step(v,p)
        print(mode,'b=',b,'steps',len(out)-1,'rad',float(v[len(v)//2].rad()),'b_eff:',' '.join('%.3f'%x for x in out[:16]),'... last',' '.join('%.3f'%x for x in out[-8:]),flush=True)
