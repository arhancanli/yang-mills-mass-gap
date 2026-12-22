#!/usr/bin/env python3
"""Floating-point checks of KERNEL.md (CHECKED, not proofs)."""
import sys,os,time; sys.dont_write_bytecode=True; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from fibre import *
np.seterr(all='ignore'); rng=np.random.default_rng(7); t0=time.time(); ok=True
def say(name,good,txt): 
    global ok; ok&=bool(good); print(('PASS ' if good else 'FAIL ')+name+': '+txt,flush=True)
def haar(sh): g=rng.normal(size=sh+(4,)); return g/np.linalg.norm(g,axis=-1,keepdims=True)
def small(sh,sig): return exp(sig*rng.normal(size=sh+(3,)))
# 1. sharp loop bound: eigenvalues of the n-letter form
w=0
for n in (2,3,4,8):
    for th in np.linspace(0.01,3.13,40):
        M=np.array([[np.cos(th) if i==j else np.exp(1j*th*np.sign(i-j)) for j in range(n)] for i in range(n)]); ev=np.linalg.eigvalsh(M)
        fm=np.sort([np.sin(th)/np.tan((th-np.pi*m)/n) for m in range(n)]); w=max(w,abs(ev-fm).max(),abs(ev[0]+omega(n,th)))
say('1 loop lemma, eigenvalues sin(th)cot((th-pi m)/n)',w<1e-10,'largest error %.1e'%w)
say('1 planted: 0.97 of omega_4 at angle 1',not (np.linalg.eigvalsh(np.array([[np.cos(1) if i==j else np.exp(1j*np.sign(i-j)) for j in range(4)] for i in range(4)]))[0]>=-0.97*omega(4,1.)),'refused')
# 2. exact change of variables: Haar(P) Haar(P') = Haar(V) x 8 (Re u)^2 Haar(u) on the hemisphere, independent
n=400000; P,Q=haar((n,)),haar((n,)); V=P+Q; V/=np.linalg.norm(V,axis=-1,keepdims=True); u=mul(inv(V),P); u2=mul(inv(V),Q)
e1=abs(u2-inv(u)).max(); m1=(u[:,0]**2).mean(); m2=(u[:,0]**2*V[:,1]**2).mean(); m3=(u[:,0]*u[:,1]*V[:,0]*V[:,1]).mean()
say('2 fibre coordinates',e1<1e-9 and abs(m1-.5)<3e-3 and abs(m2-.125)<2e-3 and abs(m3)<1e-3,'V^-1 P\' = u^-1 to %.0e; E(Re u)^2 = %.4f (1/2), E(Re u)^2 V_1^2 = %.4f (1/8), mixed %.4f (0)'%(e1,m1,m2,m3))
# 3. action in the letters (V,u) = Wilson action of the fine lattice; Hessian against differences
D=(2,3,2,3); e=0; lat=Lat(D); Vb=haar((4,lat.N)); ub=exp(0.4*rng.normal(size=(4,lat.N,3))); 
def fine(V,u):
    f=Lat((2*D[0],)+D[1:]); U=np.zeros((4,f.N,4)); y=lat.co; i0=np.ravel_multi_index((2*y[:,0],y[:,1],y[:,2],y[:,3]),f.D); i1=np.ravel_multi_index((2*y[:,0]+1,y[:,1],y[:,2],y[:,3]),f.D)
    U[0,i0]=[1,0,0,0]; U[0,i1]=V[0]
    for m in (1,2,3): U[m,i0]=mul(V[m],u[m]); U[m,i1]=mul(V[m],inv(u[m]))
    return f,U
def wil(f,U):
    S=0
    for m in range(4):
        for n in range(m+1,4):
            jm,_=f.hop(np.eye(4,dtype=int)[m]); jn,_=f.hop(np.eye(4,dtype=int)[n]); S+=(1-mul(mul(U[m],U[n][jm]),inv(mul(U[n],U[m][jn])))[:,0]).sum()
    return S
S,rec,H=evaluate(lat,0,Vb,ub); f,U=fine(Vb,ub); say('3 action in the new variables',abs(S-wil(f,U))<1e-9,'difference %.1e'%abs(S-wil(f,U)))
Y=rng.normal(size=(3,lat.N,3)); h=1e-3
def Sat(s): u=ub.copy(); u[1:]=mul(exp(s*Y),ub[1:]); return evaluate(lat,0,Vb,u,hess=False)[0]
num=(-Sat(2*h)+16*Sat(h)-30*Sat(0)+16*Sat(-h)-Sat(-2*h))/12/h/h; ex=Y.ravel()@H@Y.ravel(); say('3 Hessian against differences',abs(num-ex)<1e-5*abs(ex),'relative %.1e'%abs(num/ex-1))
Db=np.repeat(diag_bound(lat,rec,0),3); say('3 Theorem 2, random block field, large u',np.linalg.eigvalsh(H-np.diag(Db))[0]>-1e-9,'smallest eigenvalue of S\'\' - diag(D) = %.3f'%np.linalg.eigvalsh(H-np.diag(Db))[0])
# 4. thermal lattices: heat bath on 4^4, then the fibre Hessian
def heat(b,L=4,sweeps=60):
    f=Lat((L,)*4); U=small((4,f.N),.2); par=f.co.sum(1)%2; un=np.eye(4,dtype=int)
    for it in range(sweeps):
        for m in range(4):
            for p in (0,1):
                A=np.zeros((f.N,4)); jm,_=f.hop(un[m])
                for n in range(4):
                    if n==m: continue
                    jn,_=f.hop(un[n]); jmn,_=f.hop(un[m]-un[n]); jb,_=f.hop(-un[n])
                    A+=mul(mul(U[n][jm],inv(U[m][jn])),inv(U[n])); A+=mul(mul(inv(U[n][jmn]),inv(U[m][jb])),U[n][jb])
                sel=np.where(par==p)[0]; k=np.linalg.norm(A[sel],axis=1); B=A[sel]/k[:,None]; al=b*k; x0=np.zeros(len(sel)); todo=np.ones(len(sel),bool)
                while todo.any():
                    c=todo.sum(); r=rng.random((4,c)); lam=-(np.log(1-r[0])+np.cos(2*np.pi*r[1])**2*np.log(1-r[2]))/al[todo]; good=(r[3]**2<=1-lam/2)
                    ix=np.where(todo)[0][good]; x0[ix]=1-lam[good]; todo[ix]=False
                v=rng.normal(size=(len(sel),3)); v*=(np.sqrt(np.maximum(1-x0**2,0))/np.linalg.norm(v,axis=1))[:,None]
                U[m][sel]=mul(np.concatenate([x0[:,None],v],1),inv(B))
    return f,U
def block(f,U,e=0):
    D=list(f.D); D[e]//=2; lat=Lat(D); un=np.eye(4,dtype=int); c=lat.co.copy(); c[:,e]*=2; i0=np.ravel_multi_index(tuple(c.T),f.D); je,_=f.hop(un[e])
    V=np.zeros((4,lat.N,4)); u=np.zeros((4,lat.N,4)); u[...,0]=1; V[e]=mul(U[e],U[e][je])[i0]
    for m in range(4):
        if m==e: continue
        jm,_=f.hop(un[m]); P=U[m][i0]; Q=mul(mul(U[e],U[m][je]),inv(U[e][jm]))[i0]; V[m]=P+Q; V[m]/=np.linalg.norm(V[m],axis=1,keepdims=True); u[m]=mul(inv(V[m]),P)
    return lat,V,u
def wa(f,U,a):
    w=weights(a); S=0
    for m in range(4):
        for n in range(m+1,4):
            jm,_=f.hop(np.eye(4,dtype=int)[m]); jn,_=f.hop(np.eye(4,dtype=int)[n]); S+=w(m,n)*(1-mul(mul(U[m],U[n][jm]),inv(mul(U[n],U[m][jn])))[:,0]).sum()
    return S
print('4 thermal 4^4 lattices: smallest eigenvalue of the fibre Hessian S\'\' (flat: 4), of S\'\' + 4/b (with the measure), and min D_l of Theorem 2; largest u angle')
lo=None
for b in (6,8,10,12,16,24,40,100,1000,3000):
    f,U=heat(b); lat,V,u=block(f,U); S,rec,H=evaluate(lat,0,V,u); D=np.repeat(diag_bound(lat,rec,0),3); ev=np.linalg.eigvalsh(H)[0]; g=np.linalg.eigvalsh(H-np.diag(D))[0]
    t=np.arccos(u[1:,:,0]).max(); pl=S/6/256; W0=wa(f,U,(1,1,1,1)); W1=wa(lat,V,(2,1,1,1)); ok&=g>-1e-9 and W1<=21.4*W0
    print('   b=%5g  mean plaquette %.4f (3/4b=%.4f)  min eig %.3f  with measure %.3f  min D %.2f  max angle u %.3f  block/fine action %.3f'%(b,pl,.75/b,ev,ev+4/b,D.min(),t,W1/W0),flush=True)
print('   %.0f s'%(time.time()-t0))
# 5. how sharp: plaquette values chosen adversarially at fixed angle for the 8 plaquettes (Bianchi ignored)
print('5 search at fixed plaquette angle th (block lattice 2x3x3x3, plaquette axes free, u=1 on the pins): min eigenvalue against 4 - 8 omega_4(th)')
lat=Lat((2,4,4,2)); base=np.zeros((4,lat.N,4)); base[...,0]=1; L=[l for l in loops(0)]
from numpy.linalg import eigh
def form(vs,th):
    pos={1:0,2:1,3:2}; n9=9*lat.N; H=np.zeros((n9,n9)); k=0
    for kind,pl,let in L:
        ins=[(pos[m]*lat.N+lat.hop(off)[0],pw) for f_,m,off,pw in let if f_=='u']
        if kind=='pm': c=np.cos(th); v=np.sin(th)*vs[k]; k+=1
        else: c=1.; v=np.zeros((lat.N,3))
        up=c*np.eye(3)-crossm(v); lo=c*np.eye(3)+crossm(v)
        for x,(ja,sa) in enumerate(ins):
            for y,(jb,sb) in enumerate(ins):
                B=sa*sb*(np.broadcast_to(c*np.eye(3),up.shape) if x==y else up if x<y else lo); I=3*ja[:,None,None]+np.arange(3)[None,:,None]; J=3*jb[:,None,None]+np.arange(3)[None,None,:]; np.add.at(H,np.broadcast_arrays(I,J),B)
    return H
for th in (0.1,0.2,0.4,0.6):
    best=9
    for tr in range(2):
        vs=[small((lat.N,),1.)[:,1:] for _ in range(6)]; vs=[v/np.linalg.norm(v,axis=1,keepdims=True) for v in vs]
        for it in range(10):
            wv,X=eigh(form(vs,th)); z=X[:,0].reshape(-1,3); best=min(best,wv[0]); k=0; new=[]
            for kind,pl,let in L:
                if kind!='pm': continue
                X_=[pw*z[{1:0,2:1,3:2}[m]*lat.N+lat.hop(off)[0]] for f_,m,off,pw in let if f_=='u']; Bv=sum(np.cross(X_[i],X_[j]) for i in range(4) for j in range(i+1,4)); new.append(-Bv/(np.linalg.norm(Bv,axis=1,keepdims=True)+1e-12))
            vs=new
    print('   th=%.1f: found %.3f, bound %.3f'%(th,best,4-8*omega(4,th))); ok&=best>=4-8*omega(4,th)-1e-9
print('   %.0f s'%(time.time()-t0))
# 6. one sub-step on the Wilson form: random fields, all sizes
r=[]
for sig in (0.05,.2,.5,1.,3.):
    for a in ((1,1,1,1),):
        f=Lat((4,4,4,4)); U=small((4,f.N),sig); lat,V,u=block(f,U); r.append(wa(lat,V,(2,1,1,1))/wa(f,U,a))
say('6 block Wilson form / fine Wilson form, random fields',max(r)<21.4,' '.join('%.3f'%z for z in r)+' (smooth fields: <= 1 + O(angle))')
print('RESULT','OK' if ok else 'NOT OK','%.0f s'%(time.time()-t0))
