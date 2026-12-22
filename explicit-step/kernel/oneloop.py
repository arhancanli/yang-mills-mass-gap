#!/usr/bin/env python3
"""First order in 1/b (one loop) for the four midpoint sub-steps, abelian plane-wave block field; Wilson action with the weights of the phase
(for the later sub-steps this replaces the true classical action by its lower bound: ESTIMATE).  delta(p) = Gamma_1/S'_2 is the shift of b."""
import sys,os,itertools,time; sys.dont_write_bytecode=True; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from fibre import *
t0=time.time(); np.seterr(all='ignore')
def gamma(e,a,m,q,L,nmom,eps,Lp):
    D=[1]*4; D[q]=L; lat=Lat(D); y=lat.co[:,q]; p=2*np.pi*nmom/L; am=eps*np.cos(p*y); nxt=(y+1)%L
    ang=np.zeros((4,L)); ang[m]=am; x=np.zeros((4,L))
    if q==e:      # 4x + (1+T*)(f+(1+T)x) = 0, f = am(y+1)-am(y)
        T=np.zeros((L,L)); T[np.arange(L),nxt]=1; A=4*np.eye(L)+(np.eye(L)+T.T)@(np.eye(L)+T); x[m]=-np.linalg.solve(A,(np.eye(L)+T.T)@(T@am-am))
    elif m==e: x[q]=-(am-am[nxt])/4
    V=np.zeros((4,L,4)); V[...,0]=np.cos(ang); V[...,3]=np.sin(ang); u=np.zeros((4,L,4)); u[...,0]=np.cos(x); u[...,3]=np.sin(x)
    ks=2*np.pi*(np.arange(Lp)+0.5)/Lp; oth=[r for r in range(4) if r!=q]; K=np.zeros((Lp**3,4))
    for i,r in enumerate(oth): K[:,r]=np.stack(np.meshgrid(ks,ks,ks,indexing='ij'),-1).reshape(-1,3)[:,i]
    K=K[K[:,oth[0]]<np.pi]     # k -> -k symmetry
    S,rec,H=evaluate(lat,e,V,u,a,k=K); H=(H+np.conj(np.swapaxes(H,-1,-2)))/2
    ld=np.linalg.slogdet(H)[1].mean()*0.5; assert np.isfinite(ld)
    return S, ld-2*np.log(np.cos(x)).sum(), np.linalg.eigvalsh(H[:4]).min()
def delta(e,a,m,q,L,n,Lp,eps=.06):
    S0,G0,_=gamma(e,a,m,q,L,n,0.,Lp); r=[]
    for ep in (eps,eps/2): S,G,_=gamma(e,a,m,q,L,n,ep,Lp); r.append((G-G0)/(S-S0))
    return (4*r[1]-r[0])/3
L=8; Lp=8; tot={}
print('shift delta(p) of b by one sub-step (one loop), L = %d block sites along p; rows: orientation (m,n) by position relative to e'%L)
allv=[]
for e in range(4):
    a=[2]*e+[1]*(4-e)
    for m,q in [(m,q) for m in range(4) for q in range(4) if m!=q]:
        if (m,q)!=(min(m,q),max(m,q)) and q!=e: continue       # both momentum directions only when q = e
        v=[delta(e,a,m,q,L,n,Lp) for n in (1,2,3,4)]
        allv.append(v); tot.setdefault((min(m,q),max(m,q)),{}).setdefault(e,[]).append(v[0])
        print('  e=%d A_%d(y_%d):'%(e,m,q),' '.join('%8.4f'%z for z in v),'  spread over p %.4f'%(max(v)-min(v)))
    print('   %.0f s'%(time.time()-t0),flush=True)
allv=np.array(allv); print('largest |delta| %.4f, largest spread over p in one sub-step %.4f'%(abs(allv).max(),(allv.max(1)-allv.min(1)).max()))
s={pl:sum(np.mean(z) for z in d.values()) for pl,d in tot.items()}
print('sum over the four sub-steps at the smallest momentum, by plane:',{k:round(float(v),4) for k,v in s.items()},' mean %.4f ; continuum one-loop value -11 log 2/(3 pi^2) = %.4f'%(np.mean(list(s.values())),-11*np.log(2)/3/np.pi**2))

print('gauge invariance: for one plane (e,m) the two momentum directions must agree as p -> 0 (L = 16, Lp = 10, extrapolated in 1-cos p)')
print('(in too small a transverse box, e.g. L = 32, Lp = 6, the test fails: errors of size e^(-1.3 Lp)/p^2)'); good=True; c1,c2=1-np.cos(np.pi/8),1-np.cos(np.pi/4)
for e,m in ((0,1),(1,0),(1,2),(3,0)):
    a=[2]*e+[1]*(4-e); r=[]
    for pol,q in ((e,m),(m,e)):
        d1,d2=delta(e,a,pol,q,16,1,10),delta(e,a,pol,q,16,2,10); r.append((c2*d1-c1*d2)/(c2-c1))
    g=abs(r[0]-r[1])<2e-3; good&=g; print('  e=%d, m=%d: %.4f and %.4f'%(e,m,r[0],r[1]),'PASS' if g else 'FAIL')
print('RESULT','OK' if good else 'NOT OK','%.0f s'%(time.time()-t0))
