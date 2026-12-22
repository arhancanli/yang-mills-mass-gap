import numpy as np, sys, os, time, mpmath as mp
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from ref_mk import *
t0=time.time()
# (1) is anything below the listed zeros?  (2) does the lowest height settle?  (3) the same in a scaling window one unit of b higher
for K in (8,9,10,11): 
    print("n=2^%d, Re b 1.90..2.16: zeros with 0.02<Im b<0.2700: %s ; <0.2826: %s"%(K,count(K,(1.90,2.16,0.02,0.2700))[0],count(K,(1.90,2.16,0.02,0.2826))[0]),flush=True)
for K in (12,13,14):
    print("n=2^%d, Re b 2.90..3.16:"%K," ".join("Im b in (.02,%.3f): %d/%d"%(y,*[round(v) for v in list(count(K,(2.90,3.16,0.02,y),which=("Z","neutral"))[0].values())]) for y in (0.270,0.275,0.280,0.285,0.290,0.300)),"(Z/neutral) ; %.0fs"%(time.time()-t0),flush=True)
# (4) 40-digit confirmation of one zero that the document's list misses, by weight-multiplicity convolution
mp.mp.dps=40
def S(b,K,mv=4,JJ=36):
    a=[mp.besseli(j+1,b)/mp.besseli(1,b) for j in range(JJ)]
    for k in range(K):
        u=[a[j]*(j+1) for j in range(JJ)]
        for j in range(JJ-3,-1,-1): u[j]+=u[j+2]
        f=u[:0:-1]+u                                  # weights -(JJ-1)..JJ-1
        conv=lambda x,y,keep:[mp.fdot((x[i],y[s-i]) for i in range(max(0,s-len(y)+1),min(len(x)-1,s)+1)) for s in range(len(x)+len(y)-1)]
        f2=conv(f,f,0); mid=len(f2)//2; f4=conv(f2,f2,0) if mv==4 else conv(f2,f,0); mid=len(f4)//2
        g=[(f4[mid+j]-(f4[mid+j+2] if mid+j+2<len(f4) else 0))/(j+1) for j in range(JJ)]; a=[(x/g[0])**4 for x in g]
    return sum(a)
for K,z0 in ((9,1.9547+0.2749j),(10,1.9551+0.2734j)):
    z=newton(K,z0); r=mp.mpf('2e-7')
    for mv in (4,3):
        v=[S(mp.mpc(z)+r*mp.expjpi(mp.mpf(i)/3),K,mv) for i in range(6)]
        print("n=2^%d zero %.9f%+.9fi, 40 digits, moving power %d: winding on |b-z|=2e-7: %s ; %.0fs"%(K,z.real,z.imag,mv,mp.nstr(sum(mp.arg(v[(i+1)%6]/v[i]) for i in range(6))/(2*mp.pi),4),time.time()-t0),flush=True)
