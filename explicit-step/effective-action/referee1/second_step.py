#!/usr/bin/env python3
"""Referee program for EFFECTIVE.md, Theorem 5.  Part 1: the constants from an own count of the rotation errors.  Part 2: search for bad fields: exact
non-abelian Hessian of two sub-steps on 2^4 blocks (own list of loops), Schur complement after the first links minus diag(D_0, D_2, D_2)."""
import sys,os,time,itertools; sys.dont_write_bytecode=True; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from oneloop_logdet import build
t0=time.time(); ok=True
def need(c,s,planted=False):
    global ok; g=bool(c)!=planted; ok&=g; print(('  ok   ' if g else '  FAIL ')+('[planted, refused] ' if planted and g else '')+s,flush=True)
M=1j*np.sign(np.arange(4)[None,:]-np.arange(4)[:,None]); Pr=np.eye(4)-np.ones((4,4))/4; e=np.linalg.eigvalsh(Pr@M@Pr).max(); c=2*np.arange(4)-3; print('1. four letters: largest eigenvalue of the cross form on sum zero %.6f (1), mixed part %.6f (sqrt 5)'%(e,.5*np.sqrt((c**2).sum())))
need(abs(e-1)<1e-12 and abs(.5*np.sqrt((c**2).sum())-5**.5)<1e-12,'constants 1 and sqrt 5 of the one-loop bound')
om=lambda n,ch:(lambda th:np.sin(th)/np.tan((np.pi-th)/n))(2*np.arcsin(ch/2))
def D(d,r2,r1,own=True,want=1.):
    d1=d+4*r2; cc,co=d1+4*r1,d1+2*r1; best=None; E=672 if own else 1152          # own: letters turn by 2,6,10,14 r_1 between the copies, 336 = sum of squares, 4 pairs per link, weight 1/2
    for tau,tp,hc,ho in itertools.product(np.geomspace(.03,.4,12),np.geomspace(.01,.2,12),np.geomspace(.03,.5,14),np.geomspace(.02,.4,14)):
        lc,lo=1-cc*cc/2-hc,1-co*co/2-ho; wc=max(cc+5*cc*cc/4/hc,om(4,cc)); wo=co+5*co*co/4/ho; w6=om(6,co); Lc=2*wc+cc; Lo=max(wo,w6); k=4*np.cos(2*r1)-8*Lc-2*Lo-E*(1/tau-1)*r1*r1*lc
        if k<=0: continue
        lop=lo*(1-tp); ly=4*(1/tp-1)*(r1+r2)**2*lo+4*wo+8*w6; D0=4/(4/k+1/lop)-ly; D2=lc/2*(1-tau)*(4-4*(r2+3*r1))**2-2*(8*Lc+2*Lo)
        a,b,o=4*lop-ly,2*lop+k/2,2*2**.5*lop; g=(a+b)/2-np.hypot((a-b)/2,o)
        if D2>=want and (best is None or D0>best[0]): best=(D0,D2,g,k)
    return best
tab={(.001,.001):(1.75,2.84,1.03),(.005,.003):(1.23,1.64,.71),(.005,.005):(.79,1.07,.44),(.01,.005):(.61,1.27,.34),(.01,.006):(.31,1.08,.17)}
for (d,r),v in tab.items():
    x=D(d,r,r,want=v[1]); need(x[0]>=v[0]-1e-9,'delta %.3f, angles %.3f: own D_0 %.3f with D_2 %.3f, joint %.3f, first links keep %.3f (document %.2f, %.2f, %.2f)'%(d,r,*x,*v))
y=D(.02,.015,.015); need(y is not None and y[0]>0,'delta 0.02, angles 0.015',True)
# ---- part 2
L,n,_=build([0,1]); T=2; NB=T**4; co=np.stack(np.unravel_index(np.arange(NB),(T,)*4),-1); lev=np.zeros(n,int); dirn=np.zeros(n,int)
# which letters belong to the second sub-step: those of the coarser refinement; recovered from the words: a fine link word is V, w^(+-1), u^(+-1)
for p,W in L:
    for a in range(len(W)-2):
        if W[a][0]=='V' and W[a][2]==1 and W[a+1][0]=='u' and W[a+1][2]!=0:
            if W[a+2][0]=='u' and W[a][1] not in (0,1): lev[W[a+1][1]]=1; dirn[W[a+1][1]]=W[a][1]
        if W[a][0]=='V' and W[a][2]==1 and W[a][1]==0 and W[a+1][0]=='u': lev[W[a+1][1]]=1; dirn[W[a+1][1]]=0
assert lev.sum()==3 and sorted(dirn[lev==1])==[0,2,3]
def mul(a,b): return np.concatenate([a[...,:1]*b[...,:1]-(a[...,1:]*b[...,1:]).sum(-1,keepdims=True),a[...,:1]*b[...,1:]+b[...,:1]*a[...,1:]+np.cross(a[...,1:],b[...,1:])],-1)
inv=lambda a:a*np.array([1.,-1,-1,-1]); ex=lambda v:(lambda t:np.concatenate([np.cos(t),np.sinc(t/np.pi)*v],-1))(np.sqrt((v**2).sum(-1,keepdims=True)))
def crs(v): o=0*v[...,0]; a,b,c=np.moveaxis(v,-1,0); return np.stack([np.stack([o,-c,b],-1),np.stack([c,o,-a],-1),np.stack([-b,a,o],-1)],-2)
def rot(p): v=p[...,1:]; return (p[...,0]**2-(v**2).sum(-1))[...,None,None]*np.eye(3)+2*v[...,None]*v[...,None,:]+2*p[...,0][...,None,None]*crs(v)
IDX=[[np.ravel_multi_index(tuple(((co+np.array(o))%T).T),(T,)*4) for _,_,_,o in W] for _,W in L]
def hess(V,u):                          # V [block,4,4], u [block,n,4]; velocities: u -> e^(sX) u
    H=np.zeros((NB*n,NB*n,3,3)); S=0
    for (p,W),ix in zip(L,IDX):
        pre=np.tile([1.,0,0,0],(NB,1)); R=[];I=[];s=[]
        for (k,i,c,o),j in zip(W,ix):
            g=V[j,i] if k=='V' else u[j,i]
            if c>0:
                if k=='u': R.append(rot(pre)); I.append(j*n+i); s.append(1.)
                pre=mul(pre,g)
            else:
                pre=mul(pre,inv(g))
                if k=='u': R.append(rot(pre)); I.append(j*n+i); s.append(-1.)
        S+=(1-pre[:,0]).sum(); R=np.stack(R,1)*np.array(s)[None,:,None,None]; I=np.stack(I,1); m=I.shape[1]; q0,q=pre[:,0],crs(pre[:,1:])
        for a in range(m):
            for b in range(m):          # cos th X_a.X_b + v.(X_a x X_b) for a < b;  v.(x x y) = - x.[v]_x y
                K=q0[:,None,None]*np.eye(3)-np.sign(b-a)*q; np.add.at(H,(I[:,a],I[:,b]),np.einsum('nji,njk,nkl->nil',R[:,a],K,R[:,b]))
    return S,H.transpose(0,2,1,3).reshape(3*NB*n,3*NB*n)
wi=np.array([3*(b*n+i)+a for b in range(NB) for i in np.where(lev==1)[0] for a in range(3)]); ui=np.setdiff1d(np.arange(3*NB*n),wi); w0=np.tile(np.repeat(dirn[lev==1]==0,3),NB)
def bplaq(V): 
    s=lambda f,m:f[np.ravel_multi_index(tuple(((co+np.eye(4,dtype=int)[m])%T).T),(T,)*4)]; return max(np.sqrt(1e-30+abs(2-2*mul(mul(V[:,m],s(V[:,q],m)),mul(inv(s(V[:,m],q)),inv(V[:,q])))[:,0])).max() for m in range(4) for q in range(m+1,4))
rng=np.random.default_rng(5); nrm=lambda z:z/np.sqrt((z**2).sum(-1,keepdims=True))
z=rng.normal(size=(NB,n,3)); V=ex(.3*rng.normal(size=(NB,4,3))); u=ex(.2*rng.normal(size=(NB,n,3))); S0,H=hess(V,u); f=lambda s:hess(V,mul(ex(s*1e-3*z),u))[0]; x=1e-3*z.ravel(); need(abs(f(1)+f(-1)-2*S0-x@H@x)<1e-4*abs(x@H@x),'Hessian against a second difference')
def low(A,Z,d,r2,r1,DD):
    t=d
    for _ in range(3): V=ex(A*t); t*=d/bplaq(V)*.9999
    V=ex(A*t); x=Z.copy(); x[:,lev==1]*=r2; x[:,lev==0]*=r1; H=hess(V,ex(x))[1]; Sc=H[np.ix_(wi,wi)]-H[np.ix_(wi,ui)]@np.linalg.solve(H[np.ix_(ui,ui)],H[np.ix_(ui,wi)])
    ev=np.linalg.eigvalsh(Sc-np.diag(np.where(w0,DD[0],DD[1])))[0]; return ev,np.linalg.eigvalsh(H)[0]
o=np.ones((NB,n,3)); print('   flat field: joint gap %.4f'%np.linalg.eigvalsh(hess(ex(np.zeros((NB,4,3))),ex(0*z))[1])[0])
for (d,r) in ((.005,.003),(.01,.006)):
    DD=tab[d,r]; best=np.inf; jg=np.inf; t1=time.time(); it=0
    while time.time()-t1<20:            # restarts with constant-colour fields, then local moves
        if it%25==0: A=nrm(rng.normal(size=(NB,4,3))) if it%50 else nrm(np.sign(rng.normal(size=(NB,4,1)))*rng.normal(size=3)); Z=nrm(rng.normal(size=(NB,n,3))) if it%50 else np.sign(rng.normal(size=(NB,n,1)))*nrm(rng.normal(size=3)); cur=low(A,Z,d,r,r,DD)[0]
        A2=nrm(A+.6*rng.normal(size=A.shape)*(rng.random((NB,4,1))<.2)); Z2=nrm(Z+1.5*rng.normal(size=Z.shape)*(rng.random((NB,n,1))<.15)); v,j=low(A2,Z2,d,r,r,DD); it+=1; jg=min(jg,j)
        if v<cur: cur,A,Z=v,A2,Z2
        best=min(best,cur)
    need(best>0 and jg>DD[2],'delta %.3f, angles %.3f: smallest eigenvalue of (Schur complement - bound) in %d fields %.3f, smallest joint eigenvalue %.3f (bound %.2f)'%(d,r,it,best,jg,DD[2]))
print('RESULT','OK' if ok else 'NOT OK','%.0f s'%(time.time()-t0))
