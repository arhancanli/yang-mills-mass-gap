# (1) zeros of the hierarchical-lattice partition function Z_n itself (torus closing sum_j c_j) in ONE FIXED window of b while n = 2^K grows
# (2) second program (Clebsch-Gordan, 40 digits, Bessel start) on such a zero, and a planted error
import numpy as np, sys, os, mpmath as mp
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); import mk
def nsig(b,K,p,dim):
    k=next(k for k in range(1,K+1) if mk.run(b,k,p)[k][1][0].real<0.01); c=p*np.log(p)/(p-1)
    s=(-np.log(mk.run(b,k,p)[k][1][0].real)-c)/float(p)**k; return 2.0**K*s**(1/dim)
for name,p,dim,(a,b),(y0,y1),Ks in (("d=4 SU(2) gauge MK",4,2,(1.90,2.16),(0.24,0.34),(6,7,8,9,10)),("d=2 O(4) spin MK",2,1,(1.90,2.08),(0.36,0.50),(8,10,12,14))):
    print("##",name,"window Re b in [%.2f,%.2f], Im b in [%.2f,%.2f]"%(a,b,y0,y1))
    for K in Ks:
        z=mk.scan(lambda q:mk.run(q,K,p)[K][0],np.arange(a,b,0.0013),np.arange(y0,y1,0.0013))
        print(" n=2^%d, n*(mass scale) at Re b=%.2f..%.2f: %.1f..%.1f ; zeros found %d ; lowest: %s"%(K,a,b,nsig(a,K+4,p,dim)/16,nsig(b,K+4,p,dim)/16,len(z)," ".join("%.4f%+.4fi"%(q.real,q.imag) for q in z[:4])),flush=True)
mp.mp.dps=40
def torus(b,K,p2=4,J=34):
    a=[mp.besseli(j+1,b)/mp.besseli(1,b) for j in range(J)]   # c_j/c_0
    def mul(x,y):
        o=[mp.mpc(0)]*J
        for i,u in enumerate(x):
            if abs(u)<1e-42: continue
            for j,v in enumerate(y):
                if abs(v)<1e-42: continue
                for l in range(abs(i-j),min(i+j,J-1)+1,2): o[l]+=u*v
        return o
    for q in range(K):
        f=[(j+1)*a[j] for j in range(J)]; g=mul(f,f); g=mul(g,g) if p2==4 else mul(g,f)
        a=[(g[j]/(j+1)/g[0])**4 for j in range(J)]
    return sum(a)
z=mk.newton(lambda b:mk.run(b,4,4)[4][0],1.071+0.345j); print("torus zero, n=16, mk.py:",z)
for p2,lab in ((4,"second program"),(3,"planted error (three plaquettes moved instead of four)")):
    v=[torus(mp.mpc(z)+mp.mpf('1e-3')*mp.expjpi(mp.mpf(2*i)/8),4,p2) for i in range(8)]
    print("  ",lab,": winding number on |b-z|=1e-3:",mp.nstr(sum(mp.arg(v[(i+1)%8]/v[i]) for i in range(8))/(2*mp.pi),6))
