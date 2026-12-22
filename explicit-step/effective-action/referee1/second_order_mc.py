#!/usr/bin/env python3
"""Referee checks for FRAMES.md, sections 4 and 5, with own blocking code on group elements (no expansion).
A side samples j seed: b^2 E|Q|^2 on Gaussian fields in the limit of small fields, Q = 2 Vec V^(1/2) - flux with averaged frames, after 1..j steps, common samples.
B: the inequality of Lemma 3 at base points of an 8^4 torus (thin frames, middle of the time step), R from frames_rows.py of this folder."""
import numpy as np, sys, os, time
sys.dont_write_bytecode=True; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
def mul(a,b):
    a0,a1,a2,a3=np.moveaxis(a,-1,0); b0,b1,b2,b3=np.moveaxis(b,-1,0)
    return np.stack([a0*b0-a1*b1-a2*b2-a3*b3,a0*b1+a1*b0+a2*b3-a3*b2,a0*b2+a2*b0+a3*b1-a1*b3,a0*b3+a3*b0+a1*b2-a2*b1],-1)
C=np.array([1.,-1,-1,-1]); inv=lambda a:a*C
def ex(v): t=np.sqrt((v**2).sum(-1,keepdims=True)); return np.concatenate([np.cos(t),np.sinc(t/np.pi)*v],-1)
def Ad(g,v): u=g[...,1:]; t=2*np.cross(u,v); return v+g[...,:1]*t+np.cross(u,t)
sh=lambda f,D,k=1:np.roll(f,-k,axis=D)
def plaq(U,e,m): return mul(mul(U[e],sh(U[m],e)),mul(inv(sh(U[e],m)),inv(U[m])))
def even(f,D): return np.take(f,range(0,f.shape[D],2),axis=D)
def sub(U,D,psi):
    """midpoint sub-step in direction D; psi: dict (e,m) -> flux field"""
    X=U[D]; X2=mul(X,sh(X,D)); new={}
    for (e,m),f in psi.items():
        if D in (e,m): g=.5*f+Ad(X,sh(f,D))+.5*Ad(X2,sh(f,D,2))
        else: g=.5*(f+Ad(X,sh(f,D)))
        new[e,m]=even(g,D)
    W=[]
    for m in range(4):
        if m==D: W.append(even(X2,D)); continue
        p=U[m]+mul(mul(X,sh(U[m],D)),inv(sh(X,m))); W.append(even(p/np.sqrt((p**2).sum(-1,keepdims=True)),D))
    return W,new
def two_half(V): c=np.sqrt((1+V[...,:1])/2); return V[...,1:]/c         # 2 Vec V^(1/2)
def gauss(n,rng):
    k=2*np.sin(np.pi*np.arange(n)/n); k2=(k[:,None,None,None]**2+k[None,:,None,None]**2+k[None,None,:,None]**2+k[None,None,None,:]**2); k2[0,0,0,0]=np.inf; f=1/np.sqrt(k2[...,:n//2+1])
    return [np.stack([np.fft.irfftn(np.fft.rfftn(rng.normal(size=(n,)*4))*f,s=(n,)*4,axes=(0,1,2,3)) for a in range(3)],-1) for m in range(4)]
if __name__=='__main__':
    t0=time.time(); pl=[(3,0),(1,0),(3,2)]
    if sys.argv[1]=='A':
        n,N,J=map(int,sys.argv[2:5]); rng=np.random.default_rng(int(sys.argv[5])); eps=1e-4; rec=[]; var=[]
        for s in range(N):
            U=[ex(eps*a) for a in gauss(n,rng)]; psi={p:plaq(U,*p)[...,1:] for p in pl}; row=[]; vr=[]
            for j in range(J):
                for D in range(4): U,psi=sub(U,D,psi)
                for p in pl: v=two_half(plaq(U,*p)); row.append((((v-psi[p])/eps**2)**2).sum(-1).mean()); vr.append(((v/eps)**2).mean())
            rec.append(row); var.append(vr)
        r=np.array(rec).reshape(N,J,3); v=np.array(var).reshape(N,J,3).mean(0); se=lambda x:x.std(0,ddof=1)/np.sqrt(N); m,s=r.mean(0),se(r); d=np.diff(r,axis=1); dm,ds=d.mean(0),se(d); av=r.mean(2); da=np.diff(av,axis=1)
        print('A. %d^4, %d samples, small-field limit: b^2 E|Q|^2'%(n,N))
        for j in range(J): print('  j=%d: '%(j+1)+'  '.join('%d%d %.3f(%.0f)'%(*p,m[j,i],1e3*s[j,i]) for i,p in enumerate(pl))+'  mean %.3f(%.0f)'%(av[:,j].mean(),1e3*se(av)[j])+'   b x variance %.3f'%v[j].mean())
        print('  increments of the mean: '+', '.join('%.3f(%.0f)'%(a,1e3*b) for a,b in zip(da.mean(0),se(da))),' %.0f s'%(time.time()-t0))
    if sys.argv[1]=='B':
        import frames_rows as F
        rng=np.random.default_rng(7); n=8; ok=True
        for j in (1,2):
            L=2**j; rows={}
            for e,m in [(3,0),(0,3),(2,1)]:
                worst=0
                for kind in range(5):
                    if kind==0: A=gauss(n,rng); A=[a*(.01 if j==1 else .003) for a in A]
                    elif kind==1: A=[rng.normal(size=(n,)*4+(3,))*(rng.random((n,)*4+(1,))<.01)*.02 for _ in range(4)]
                    elif kind==2: x=np.stack(np.meshgrid(*[np.arange(n)]*4,indexing='ij'),-1)*2*np.pi/n; A=[sum(np.sin(x[...,i]+c)[...,None]*rng.normal(size=3) for i,c in enumerate(rng.uniform(0,6,4)))*.004/L for _ in range(4)]
                    elif kind==3: A=[np.ones((n,)*4+(1,))*rng.normal(size=3)*.03/L for _ in range(4)]     # constant non-commuting links: only commutators
                    else: A=gauss(n,rng); A=[a*.003/L*np.array([1,1,.02]) for a in A]
                    U=[ex(a) for a in A]; f=(.04 if j==1 else .006)/np.sqrt(max((2-2*plaq(U,*p)[...,0]).max() for p in F.P6)); f=np.sqrt(f) if kind==3 else f; U=[ex(a*f) for a in A]; c2=np.stack([2-2*plaq(U,*p)[...,0] for p in F.P6]); d=np.sqrt(c2.max()); Rc=F.Rec(j,e,m,d); path=Rc.path
                    half=lambda a,b:(a+b)/np.sqrt(((a+b)**2).sum(-1,keepdims=True)); Mid=[None]*4
                    for q in range(4):
                        if q!=e: Mid[q]=half(U[q],mul(mul(U[e],sh(U[q],e)),inv(sh(U[e],q))))
                    x=plaq(U,e,m)[...,1:]; Psi=0; k1,k2=path[1],path[2]; one=np.zeros((n,)*4+(4,)); one[...,0]=1
                    at=lambda f,Y:np.roll(f,[-y for y in Y],axis=(0,1,2,3))
                    w=lambda a:L-abs(a+1-L); T0=one; Y=[0]*4
                    for a in range(2*L-1):
                        T1=T0
                        for b in range(L):
                            T2=T1
                            for c in range(L):
                                T3=T2
                                for f in range(2*L-1):
                                    Y[e],Y[k1],Y[k2],Y[m]=a,b,c,f; Psi=Psi+w(a)*w(f)/L**4*Ad(T3,at(x,Y)); T3=mul(T3,at(Mid[m],Y))
                                Y[m]=0; T2=mul(T2,at(Mid[k2],Y))
                            Y[k2]=0; T1=mul(T1,at(Mid[k1],Y))
                        Y[k1]=0; T0=mul(T0,at(U[e],Y))
                    W=U
                    for s in range(j):
                        for D in range(4): W,_=sub(W,D,{})
                    v=two_half(plaq(W,e,m)); pick=tuple(slice(None,None,L) for _ in range(4)); lhs=np.sqrt((v**2).sum(-1))-np.sqrt((Psi[pick]**2).sum(-1)); rhs=np.zeros(lhs.shape)
                    for i in range(6):
                        for Z in np.argwhere(Rc.R[i]>0): rhs=rhs+Rc.R[i][tuple(Z)]*at(c2[i],Z)[pick]
                    worst=max(worst,np.where(rhs>1e-13,lhs/np.maximum(rhs,1e-13),0).max()); ok&=(lhs-rhs).max()<1e-13
                rows[e,m]=round(float(worst),4); ok&=worst<1
            print('B. j=%d: largest (|2 Vec V^(1/2)| - |Psi|)/sum R c^2 by plane:'%j,rows,'  %.0f s'%(time.time()-t0),flush=True)
        print('  [planted] R/100:','refused' if max(rows.values())>.01 else 'NOT refused','  RESULT','OK' if ok else 'NOT OK')
