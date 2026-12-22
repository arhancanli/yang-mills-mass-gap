# driver: 'c' = direct c(l,4l) from prog_a; 'm' = mass shifts from mass_a
import sys,time,numpy as np
from prog_a import W,c
from mass_a import dmass,m0
from gam import Gam
mode=sys.argv[1]
for l in [int(x) for x in sys.argv[2].split(",") if x]:
    t=time.time()
    if mode=='c':
        K=4; V=l*l*(K*l)**2; a=W((l,l,K*l,K*l),sym=True)/V; b=W((l,l,2*K*l,2*K*l),sym=True)/(4*V); cc=4*V*(a-b)
        print(f"C l={l} L={K*l} c={cc:+.10e} Gamma={Gam(l,K*l):.10e} w={b:.14f} t={time.time()-t:.1f}s",flush=True)
    else:
        T,S=(12*l,8*l) if l<=16 else (10*l,6*l)
        A=dmass(l,1,T,S);B=dmass(l,3,T,S); print(f"M l={l} m0*l={m0(l)*l:.10f} dmA*l={A*l:+.10f} dmB*l={B*l:+.10f} t={time.time()-t:.1f}s",flush=True)
