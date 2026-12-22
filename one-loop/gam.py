# Gaussian limit Gamma(l,L), closed form in one direction (same formula as core/check_corridor.py)
import numpy as np
def Gam(l,L):
    t=0.
    for s0,s1 in ((.5,0),(.5,.5),(0,.5)):
        M2=(4*np.sin(np.pi*(np.arange(l)+s0)/l)**2)[:,None]+(4*np.sin(np.pi*(np.arange(l)+s1)/l)**2)[None,:]
        def ld(n):
            e=2*np.arcsinh(np.sqrt(M2[...,None]+4*np.sin(np.pi*np.arange(n)/n)**2)/2); return np.sum(n*e+2*np.log1p(-np.exp(-n*e)))
        t+=4*ld(L)-ld(2*L)
    return -t
