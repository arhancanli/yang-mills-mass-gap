#!/usr/bin/env python3
"""Controls. (1) 2D SU(2), one midpoint sub-step, constant block flux theta: the full fluctuation integral (no cut) by a transfer matrix against
b*classical + one loop; the remainder must be of order 1/b.  (2) the same number from nested.py: -1/(4 sqrt 2).  (3) U(1) (Wilson): shifts from the
neutral part alone.  Floating point (CHECKED)."""
import sys,os,time; sys.dont_write_bytecode=True; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.special import ive
from nested import Chain
t0=time.time(); ok=True
def top(b,th,nr=26,nz=40):           # operator exp(-b[pin(u) + 1 - Re(h u' u)]) on functions of (rho,z), u = w + z k + rho(cos,sin), weight w rho
    c=min(6.5/np.sqrt(4*b),.99); x,wx=np.polynomial.legendre.leggauss(nr); R=(x+1)/2*c; wr=wx/2*c; z0=-np.sin(th/4)
    x,wz=np.polynomial.legendre.leggauss(nz); Z=z0+x*c; wz=wz*c; r,z=[a.ravel() for a in np.meshgrid(R,Z,indexing='ij')]; W=np.outer(wr,wz).ravel(); w=np.sqrt(np.maximum(1-r*r-z*z,1e-300))
    A=np.cos(th)*(np.outer(w,w)-np.outer(z,z))-np.sin(th)*(np.outer(w,z)+np.outer(z,w)); B=np.outer(r,r)
    pin=2*(r*r+z*z); m=np.sqrt(W*w*r*16)*np.exp(-b*pin/2); K=m[:,None]*np.exp(-b*(1-A)+b*B)*ive(0,b*B)*m[None,:]
    K=(K+K.T)/2 if np.allclose(K,K.T) else K; return -np.log(np.linalg.eigvalsh(K)[-1])
def one(th): A=2+4*np.cos(th/2); return np.log((A+np.sqrt(A*A-4))/2)-np.log((6+np.sqrt(32))/2)+.5*np.log(np.cos(th/2))-2*np.log(np.cos(th/4))
print('1. 2D SU(2): f(theta)-f(0) - 2b(1-cos(theta/2)) against the one-loop term; [difference] x b')
for th in (.2,.6,1.0):
    row=[]
    for b in (20,40,80,160): row.append((top(b,th)-top(b,0.)-2*b*(1-np.cos(th/2)),))
    d=[(x[0]-one(th))*b for x,b in zip(row,(20,40,80,160))]; g=abs(d[-1]-d[-2])<.15*abs(d[-1])+1e-3; ok&=g
    print('  theta %.1f: one loop %.6f; exact minus classical'%(th,one(th)),' '.join('%.6f'%x[0] for x in row),' remainder x b:',' '.join('%.4f'%v for v in d),'PASS' if g else 'FAIL')
print('  coefficient of theta^2/2 as theta -> 0: %.6f = -1/(4 sqrt 2) = %.6f; planted -0.25:'%(2*one(1e-3)/1e-6,-1/4/2**.5),'REFUSED' if abs(2*one(1e-3)/1e-6+.25)>.01 else 'BAD')
C=Chain(2,[0]); v=C.shift([1,],0,8,64)[1][0]; g=abs(v+1/4/2**.5)<2e-3; ok&=g; print('2. nested.py, 2D, momentum 2 pi/64: %.5f'%v,'PASS' if g else 'FAIL')
def u1(C,m,q,Nt,Nq):                 # neutral part only
    d=C.d; p=np.zeros(d); p[q]=2*np.pi/Nq; bg=C.background(m,p); half=[2*np.pi*(n+.5)/Nt for n in range(Nt)]; import itertools
    half=[(k,1. if abs(k-np.pi)<1e-9 else 2.) for k in half if k<np.pi+1e-9]; tot=0; s=0; oth=[r for r in range(d) if r!=q]
    for tr in itertools.product(half,repeat=d-1):
        w=np.prod([t[1] for t in tr])
        for n in range(8):
            k=np.zeros(d); k[oth]=[t[0] for t in tr]; k[q]=2*np.pi*(n+.5)/8; G=C.G(k); D=C.D(k).toarray(); s+=w*(-.5*abs(bg[1])**2/4*C.w*np.einsum('ia,ab,ib->i',D,G,D.conj()).real).sum(); tot+=w
    return s/tot/((2-2*np.cos(p[q]))/4), (C.w*abs(bg[1])**2).sum()/4/((2-2*np.cos(p[q]))/4)
print('3. U(1), Wilson action: additive shift of b after n complete steps (total after infinitely many: -1/4, the mean plaquette)')
for n in (1,2): print('  n = %d:'%n,'  '.join('%d%d: %.5f'%(q,m,u1(Chain(4,[0,1,2,3]*n),m,q,4 if n==1 else 2,48)[0]) for m,q in (((1,0),(2,0),(3,0),(2,1),(3,1),(3,2)) if n==1 else ((3,2),(1,0)))),flush=True)
print('RESULT','OK' if ok else 'NOT OK','%.0f s'%(time.time()-t0))
