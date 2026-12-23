# Idea 1: mean of the local curvature term. Generator L = Delta + grad(b S).grad, unit spheres.
# O(3), 2D: c_x = 1 - b sum_{y~x}(1 - s_x.s_y); mean = 1 - 4 b (1-u).  Pointwise worst case 1 - 8 b.
# SU(2), 4D: c_l = 2 + b sum_{p>l} s_p - 18 b; mean = 2 + 6 b u - 18 b. Pointwise worst case 2 - 24 b.
import numpy as np
from scipy.optimize import brentq
L=lambda x: 1/np.tanh(x)-1/x
u3=lambda b: L(b)+2*L(b)**3      # strong coupling, first correction of the square lattice
print("O(3) 2D : pointwise b<%.4f ; mean curvature > 0 needs b<%.4f"%(1/8,brentq(lambda b:1-4*b*(1-u3(b)),.01,.6)))
from scipy.special import iv
u4=lambda b: iv(2,b)/iv(1,b)+4*(iv(2,b)/iv(1,b))**5
print("SU(2) 4D: pointwise b<%.4f ; mean curvature > 0 needs b<%.4f"%(1/12,brentq(lambda b:2+6*b*u4(b)-18*b,.01,.5)))
d=[l.split() for l in open('on_mc.log') if l[0]=='3' and len(l.split())==5]
# weak coupling limit of the O(n+1) mean: (n-1)-n=-1 by equipartition; check on a Gaussian count: b*2d*(1-u)=n(1-1/V)
for V in (64,256): print("O(3) weak coupling, V=%d: mean curvature -> %.3f"%(V,1-2*(1-1/V)))
print("SU(2) 4D weak coupling: 2 - 12 b - 6*(3/4) = 2 - 4.5 - 12 b -> -inf")
# photon: covariance of the field strength against relaxation time, L^4 torus, weight exp(-b/2 |F|^2)
for n in (4,8,16,64): print("photon L=%d: b*||Cov F|| = 1.000 ; b * relaxation time = %.2f"%(n,1/(4*np.sin(np.pi/n)**2)))
