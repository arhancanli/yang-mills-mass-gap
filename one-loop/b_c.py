# c(l,L) from program B alone against program A (diff_a.py), and Gamma from the Hessian of program B (+3 log 8: constant part of the residual gauge-fixing Jacobian)
import numpy as np,time
from prog_b import WB
from diff_a import cdiff
from gam import Gam
for l,L in [tuple(map(int,s.split(","))) for s in __import__("sys").argv[1:]]:
    t=time.time(); g=4*WB((l,l,L,L),gauss=True)-WB((l,l,2*L,2*L),gauss=True)+3*np.log(8); b=4*WB((l,l,L,L))-WB((l,l,2*L,2*L)); a=cdiff(l,L)
    print(f"  l={l} L={L}: c program B {b:+.12e}  program A {a:+.12e}  rel diff {abs(b/a-1):.1e} | Gamma B {g:.8e} closed form {Gam(l,L):.8e} ({time.time()-t:.0f}s)",flush=True)
