# deeper Migdal-Kadanoff: lowest zeros followed level by level; scaling slope C measured along the flow; envelope of all zeros at fixed n
import numpy as np, sys
import os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); import mk
from scipy.optimize import brentq
def slope(p,ks=(4,6,8,10,12)):
    # b_k(rho): real b at which c1/c0 at level k equals rho; shift per level = b_{k+1}-b_k
    r=[]
    for rho in (0.3,0.7):
        bs=[brentq(lambda q: mk.run(q,k,p)[k][1][0].real-rho,0.05,9.5,xtol=1e-10) for k in ks]
        r.append((bs,[ (bs[i+1]-bs[i])/(ks[i+1]-ks[i]) for i in range(len(ks)-1)]))
    return r
for name,p in (("d=4 SU(2) gauge MK",4),("d=2 O(4) spin MK",2)):
    print("##",name)
    R=slope(p)
    for rho,(bs,sh) in zip((0.3,0.7),R): print(" b_k at c1/c0=%.1f, k=4,6,8,10,12:"%rho,np.round(bs,4)," shift per level",np.round(sh,4)," C=log2/shift",np.round(np.log(2)/np.array(sh),3))
    B=lambda k: np.interp(k,(4,6,8,10,12),R[0][0])
    Cl=lambda k: np.log(2)/np.interp(k,(5,7,9,11),R[0][1])
    for k in (7,10):
        c=B(k); re=np.arange(max(0.4,c-1.4),c+1.0,0.014); im=np.arange(0.2,0.62,0.014)
        for nm,idx in (("bulk",2),("torus",0)):
            z=mk.scan(lambda b:mk.run(b,k,p)[k][idx],re,im)
            z=z[:400]
            s=" ".join("%.3f%+.4fi"%(q.real,q.imag) for q in z[:4])
            # lower envelope against distance below b_k(0.3)
            env=[]
            for lo in (0.6,0.3,0.0,-0.3,-0.6,-0.9,-1.2):
                y=[q.imag for q in z if c+lo-0.3<=q.real<c+lo]
                env.append("%.3f"%min(y) if y else "-")
            print(" k=%d (b_k=%.3f) %-5s N=%d lowest: %s | angle of lowest %.1f deg | min Im in windows of width .3 ending at b_k+.6,.3,0,-.3,-.6,-.9,-1.2: %s"%(k,c,nm,len(z),s,np.degrees(Cl(k)*z[0].imag),env),flush=True)
