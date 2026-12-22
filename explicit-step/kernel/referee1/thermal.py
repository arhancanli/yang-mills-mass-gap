#!/usr/bin/env python3
"""Referee 1: how firm are the thermal numbers? Smallest eigenvalue of the complete-step Hessian (45 variables per block) over many independent
fields and in a larger volume; share of irregular links; usage: thermal.py a | b"""
import numpy as np, sys, os, time
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from midlib import *
from scipy.linalg import eigh
t0=time.time(); part=sys.argv[1]
low=lambda H:eigh(H,eigvals_only=True,subset_by_index=[0,0],driver='evr',overwrite_a=True,check_finite=False)[0]
if part=='a':
    for b in (12,14,16,20,24):
        rng=np.random.default_rng(100+b); U=None; v=[]; pq=[]
        for k in range(8):
            U=heat(rng,(4,4,4,4),b,40 if k==0 else 12,U); pq.append(S(U)/1536*b); v.append(low(hessian(*cycle(U))[1]))
        v=np.array(v); print('4^4, b=%d, 8 fields: smallest eigenvalue %s ; negative in %d of 8 ; b x mean plaquette %.3f'%(b,' '.join('%.2f'%x for x in v),(v<0).sum(),np.mean(pq)),flush=True)
else:
    for b,n in ((12,3),(16,2)):
        rng=np.random.default_rng(300+b); U=None; v=[]
        for k in range(n):
            U=heat(rng,(8,4,4,4),b,30 if k==0 else 12,U); v.append(low(hessian(*cycle(U))[1]))
        print('8x4^3, b=%d: smallest eigenvalue %s'%(b,' '.join('%.2f'%x for x in v)),flush=True)
    rng=np.random.default_rng(9)
    for b,r in ((9100,.03),(2290,.06)):
        U=heat(rng,(4,4,4,4),b,40); V,u,_=block(U,0); t=np.arccos(np.clip(u[1:,...,0],-1,1)); se=np.sin(np.arccos(np.clip(np.concatenate([plaq(V,0,m)[...,0].ravel() for m in (1,2,3)]),-1,1)))
        print('b=%d: share of links with t > %.2f: %.4f, largest t %.4f; sin of the block plaquettes (e,m): mean %.4f, max %.4f; Theorem 4 at r=0.03 asks for all of them < 0.03/37 = %.5f (share below: %.4f)'%(b,r,(t>r).mean(),t.max(),se.mean(),se.max(),.03/37,(se<.03/37).mean()))
print('%.0f s'%(time.time()-t0))
