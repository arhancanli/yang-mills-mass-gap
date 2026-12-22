#!/usr/bin/env python3
"""Referee 1: is the midpoint fibre an exact product, is Z preserved, what does a reflection do to the block field."""
import numpy as np, sys, time, os
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from midlib import *
from scipy.special import iv
rng=np.random.default_rng(31); t0=time.time(); ok=True
def say(n,g,t): 
    global ok; ok&=bool(g); print(('PASS ' if g else 'FAIL ')+n+': '+t,flush=True)
# 1 Jacobian of (V,u) -> (P,P') = (Vu, V u^-1) in orthonormal frames, against 8 cos^2 t
err=0; e=1e-5
for i in range(200):
    V=haar(rng,()); u=haar(rng,()); u=u*np.sign(u[0]); J=np.zeros((6,6)); P0,Q0=mul(V,u),mul(V,inv(u))
    for a in range(6):
        d=[]
        for s in (1,-1):
            X=np.zeros(6); X[a]=s*e; V1=mul(exp(X[:3]),V); u1=mul(exp(X[3:]),u); d.append(np.concatenate([mul(mul(V1,u1),inv(P0))[1:],mul(mul(V1,inv(u1)),inv(Q0))[1:]]))
        J[:,a]=(d[0]-d[1])/(2*e)
    err=max(err,abs(abs(np.linalg.det(J))-8*u[0]**2))
say('1 Jacobian = 8 (Re u)^2',err<1e-7,'largest error %.1e over 200 points'%err)
# 2 round trip on random fields, four sub-steps; reflections
D=(4,4,4,4); U=haar(rng,(4,)+D); V,lev=cycle(U); say('2 action in (V, 45 u per block) for a random field',abs(S(rebuild(V,lev))-S(U))<1e-9,'difference %.1e'%abs(S(rebuild(V,lev))-S(U)))
V1,_,_=block(U,0); al=max(abs(plaq(block(U,0)[0],m,n)[...,0]-plaq(block(np.stack([mul(mul(inv(g),U[k]),sh(g,k)) for k in range(4)]),0)[0],m,n)[...,0]).max() for g in [haar(rng,D)] for m in range(4) for n in range(m+1,4)); say('2 block plaquettes are gauge invariant',al<1e-12,'%.1e'%al)
def reflect(U,d,c):   # x_d -> c - x_d
    f=lambda A,s:np.roll(np.flip(A,axis=d),(c+1)+s,axis=d); return np.stack([inv(f(U[m],-1)) if m==d else f(U[m],0) for m in range(4)])
pl=lambda U:[plaq(U,m,n)[...,0] for m in range(4) for n in range(m+1,4)]
for d,c,txt,want in ((1,-1,'plane between sites, direction not blocked',True),(1,0,'plane through sites, direction not blocked',True),(0,-1,'plane between the pairs, blocked direction',True),(0,1,'plane inside the pairs, blocked direction',True)):
    A=block(reflect(U,d,c),0)[0]; cb=(c if d!=0 else (c-1)//2); B=reflect(block(U,0)[0],d,cb); r=max(abs(a-b).max() for a,b in zip(pl(A),pl(B))); r2=abs(A-B).max()
    print('     reflection x_%d -> %d - x_%d (%s): block plaquettes differ by %.1e, block links by %.1e'%(d+1,c,d+1,txt,r,r2)); ok&=r<1e-12
# dependence on the two sides of the plane through a block site in the blocked direction
W=U.copy(); W[1:][:,1]=haar(rng,(3,4,4,4)); print('     links with block position y_1 = 0 change by %.2f when only the fine slice x_1 = 1 is changed: no reflection positivity through block sites in direction 1 by this argument'%abs(block(W,0)[0][1:][:,0]-block(U,0)[0][1:][:,0]).max())
# 3 partition function: exact character sum in 2D (torus 2x2 and 4x2), against sampling the product measure of (V,u)
def nu(shape,cos2=True):       # law 8 (Re u)^2 du on the hemisphere, by rejection
    n=int(np.prod(shape)); out=np.zeros((0,4))
    while len(out)<n:
        g=haar(rng,(3*n,)); g*=np.sign(g[:,:1]); out=np.concatenate([out,g[rng.random(3*n)<g[:,0]**2] if cos2 else g])
    return out[:n].reshape(tuple(shape)+(4,))
sh2=lambda A,m:np.roll(A,-1,axis=m+1)
def S2(U): return (1-mul(mul(U[0],sh2(U[1],0)),inv(mul(U[1],sh2(U[0],1))))[...,0]).sum(axis=(1,2))
def Zexact(b,A): n=np.arange(1,60); return ((np.exp(-b)*2*iv(n,b)/b)**A).sum()
M=400000
for b,L in ((1.,(2,2)),(2.,(2,2)),(1.,(4,2))):
    est=[]
    for c2 in (True,False):
        # sub-step in direction 1, then in direction 2
        n1=L[0]//2; n2=L[1]//2; V=[haar(rng,(M,n1,n2)) for _ in (0,1)]; w=nu((M,n1,n2),c2)      # second sub-step: only direction 1 links fluctuate
        X=[np.empty((M,n1,L[1],4)),np.empty((M,n1,L[1],4))]; X[0][:,:,0::2]=mul(V[0],w); X[0][:,:,1::2]=mul(V[0],inv(w)); X[1][:,:,0::2]=np.array([1.,0,0,0]); X[1][:,:,1::2]=V[1]
        u=nu((M,n1,L[1]),c2); Y=[np.empty((M,L[0],L[1],4)),np.empty((M,L[0],L[1],4))]; Y[0][:,0::2]=np.array([1.,0,0,0]); Y[0][:,1::2]=X[0]; Y[1][:,0::2]=mul(X[1],u); Y[1][:,1::2]=mul(X[1],inv(u))
        z=np.exp(-b*S2(Y)); est.append((z.mean(),z.std()/M**.5))
    ex=Zexact(b,L[0]*L[1]); good=abs(est[0][0]-ex)<4*est[0][1]; bad=abs(est[1][0]-ex)>6*est[1][1]
    say('3 2D torus %s, b=%g, two sub-steps'%(L,b),good and bad,'exact Z %.6f, product measure %.6f +- %.6f; planted (no factor cos^2) %.6f refused'%(ex,est[0][0],est[0][1],est[1][0]))
# 4 four dimensions, 2^4, all four sub-steps: Z and block observables, Haar links against the 4 + 45 variables
b=0.35; K=40; m=5000; A=[];B=[];Bw=[]
move=lambda F:np.moveaxis(F,0,-2)     # batch axis next to last
def Sb(U): # U (4,2,2,2,2,batch,4)
    return sum((1-plaq(U,p,q)[...,0]).sum(axis=(0,1,2,3)) for p in range(4) for q in range(p+1,4))
def obs(V): return np.stack([plaq(V,0,1)[0,0,0,0,:,0],plaq(V,2,3)[0,0,0,0,:,0],V[0][0,0,0,0,:,0]**2])
for i in range(K):
    U=haar(rng,(4,2,2,2,2,m)); z=np.exp(-b*(Sb(U)-96)); X=U
    for e_ in range(4): X=block(X,e_)[0]
    A.append(np.concatenate([[z.mean()],(obs(X)*z).mean(1)]))
    for c2,out in ((True,B),(False,Bw)):
        X=haar(rng,(4,1,1,1,1,m)); X0=X
        for e_ in (3,2,1,0): X=unblock(X,nu(X.shape[:-1],c2),e_)
        z=np.exp(-b*(Sb(X)-96)); out.append(np.concatenate([[z.mean()],(obs(X0)*z).mean(1)]))
A,B,Bw=map(np.array,(A,B,Bw)); se=lambda X:X.std(0,ddof=1)/K**.5; d=(A.mean(0)-B.mean(0))/np.hypot(se(A),se(B)); dw=(A.mean(0)-Bw.mean(0))/np.hypot(se(A),se(Bw))
say('4 4D torus 2^4, b=0.35, Z and three block observables',abs(d).max()<4 and abs(dw).max()>8,'Z e^(96b): links %.4f +- %.4f, (V,45 u) %.4f +- %.4f; deviations in sigma %s; planted without cos^2: %s refused'%(A.mean(0)[0],se(A)[0],B.mean(0)[0],se(B)[0],np.round(d,1),np.round(dw,1)))
print('RESULT','OK' if ok else 'NOT OK','%.0f s'%(time.time()-t0))
