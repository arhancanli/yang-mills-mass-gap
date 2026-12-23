# oscillator part of p(1;4,2,2) - p(2;2,2,2) in 4D: photon (2 polarisations, k != 0) and massive scalar
import numpy as np
def p(n,w,m,pol,c=9.0):
    r=[2*np.pi*np.arange(-int(c*x),int(c*x)+1)/x for x in w]; g=np.meshgrid(*r,indexing='ij'); o=np.sqrt(sum(x*x for x in g)+m*m).ravel(); o=o[o>1e-12]
    return -pol*np.log(np.tanh(n*o/2)).sum()
a,b=p(1,(4,2,2),0,2,6),p(2,(2,2,2),0,2,6); print("photon oscillators: %.4f %.4f difference %.4f"%(a,b,a-b))
for m in (1,4,8,16): a,b=p(1,(4,2,2),m,1,6),p(2,(2,2,2),m,1,6); print("scalar m=%d: %.3e %.3e difference %.3e"%(m,a,b,a-b))
