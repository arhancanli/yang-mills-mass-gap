#!/usr/bin/env python3
"""Second midpoint sub-step after the first fluctuation has been integrated over balls (Theorem 5 of EFFECTIVE.md).
A: certified constants D_0 (block links in the direction blocked first), D_2 (directions 2,3), joint constant g; ball arithmetic.
B: exact nonabelian Hessian of the two sub-steps on a small torus against the bound (floating point)."""
import sys,os,time; sys.dont_write_bytecode=True; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from flint import arb,ctx
import numpy as np
from nested import Chain
ctx.prec=120; q=arb; ok=True; t0=time.time()
def need(n,c,t='',planted=False):
    global ok; g=bool(c)!=planted; ok&=g; print(('PASS ' if g else 'FAIL ')+('(planted, refused) ' if planted else '')+n+(': '+t if t else ''))
f=lambda x,n=4: arb(x).str(n,radius=False)
def best(d,r2,r1):       # floating search for the free parameters; the result is then evaluated in ball arithmetic
    import itertools; top=None
    for p in itertools.product(('0.05','0.1','0.2','0.3'),('0.02','0.05','0.1'),('0.05','0.1','0.2','0.3','0.4'),('0.03','0.06','0.1','0.15','0.2')):
        k,D0,D2,g=bound(d,r2,r1,*p)
        if D0 is None or not D2>1: continue
        if top is None or float(D0.mid())>top[0]: top=(float(D0.mid()),p)
    return bound(d,r2,r1,*(top[1] if top else ()))
def bound(d,r2,r1,tau='0.1',taup='0.05',ec='0.3',eo='0.1'):
    d,r2,r1,tau,taup,ec,eo=map(q,(d,r2,r1,tau,taup,ec,eo)); d1=d+4*r2; cc=d1+4*r1; co=d1+2*r1          # chords: V plaquettes, fine copies, fine odd
    def om(n,c): th=2*(c/2).asin(); x=(arb.pi()-th)/n; return th.sin()*x.cos()/x.sin()
    def fl(c,eta): return 1-c*c/2-eta, c+5*c*c/(4*eta)                                           # flux kept with factor, loss per velocity^2
    lc,wc=fl(cc,ec); lo,wo=fl(co,eo); w4=cc+cc*cc/2; wc=wc if wc>w4 else w4; Lc=2*wc+cc; w6=om(6,co); Lo=wo if wo>w6 else w6; Ly=4*wo+8*w6
    k=4*(2*r1).cos()-8*Lc-2*Lo-4*(1/tau-1)*288*r1*r1*lc
    lop=lo*(1-taup); D2=lc/2*(1-tau)*(4-4*(r2+3*r1))**2-2*(8*Lc+2*Lo)
    if not k>0: return k,None,None,None
    D0=4/(4/k+1/lop)-4*(1/taup-1)*(r1+r2)**2*lo-Ly
    e=4*(1/taup-1)*(r1+r2)**2*lo+Ly                                                             # joint form [[4 lop - e, 2 sqrt2 lop],[.,2 lop + k/2]]
    a,c,o=4*lop-e,2*lop+k/2,2*arb(2).sqrt()*lop; g=(a+c)/2-(((a-c)/2)**2+o*o).sqrt(); return k,D0,D2,g
if __name__=='__main__':
    print('A. V-plaquettes: chord <= delta + 4 r2; first links t <= r1, second links t <= r2')
    for d,r2,r1 in (('0','0','0'),('0.001','0.001','0.001'),('0.005','0.003','0.003'),('0.005','0.005','0.005'),('0.01','0.005','0.005'),('0.01','0.006','0.006')):
        k,D0,D2,g=best(d,r2,r1) if d!='0' else bound('0','0','0','1e-12','1e-12','1e-9','1e-9'); need('  delta %s, r2 %s, r1 %s'%(d,r2,r1),D0 is not None and D0>0 and D2>0 and g>0,'D_0 = %s, D_2,3 = %s, joint g = %s (first links keep %s)'%(f(D0),f(D2),f(g),f(k)))
    k,D0,D2,g=best('0.02','0.015','0.015'); need('  delta 0.02, r = 0.015',D0 is not None and D0>0,planted=True)
    def mul(a,b): w=a[...,0]*b[...,0]-(a[...,1:]*b[...,1:]).sum(-1); return np.concatenate([w[...,None],a[...,0,None]*b[...,1:]+b[...,0,None]*a[...,1:]+np.cross(a[...,1:],b[...,1:])],-1)
    inv=lambda a:a*np.array([1.,-1,-1,-1])
    def ex(X): t=np.sqrt((X**2).sum(-1,keepdims=True)); return np.concatenate([np.cos(t),np.sinc(t/np.pi)*X],-1)
    def rot(p):
        w,x,y,z=np.moveaxis(p,-1,0); return np.stack([np.stack([1-2*(y*y+z*z),2*(x*y-w*z),2*(x*z+w*y)],-1),np.stack([2*(x*y+w*z),1-2*(x*x+z*z),2*(y*z-w*x)],-1),np.stack([2*(x*z-w*y),2*(y*z+w*x),1-2*(x*x+y*y)],-1)],-2)
    def cr(v): o=0*v[...,0]; a,b,c=np.moveaxis(v,-1,0); return np.stack([np.stack([o,-c,b],-1),np.stack([c,o,-a],-1),np.stack([-b,a,o],-1)],-2)
    C=Chain(4,[0,1]); side=np.array([2,2,2,2]); NB=16; co=np.stack(np.unravel_index(np.arange(NB),side),-1); n=C.n
    def ev(W,u,hess=True):          # W (NB,4,4) block links, u (NB,n,4)
        S=0.; H=np.zeros((3*NB*n,)*2) if hess else None; mx=0
        for i in range(C.nl):
            pre=np.tile([1.,0,0,0],(NB,1)); ins=[]
            for a in range(C.start[i],C.start[i+1] if i+1<C.nl else len(C.lo)):
                j=np.ravel_multi_index(tuple(((co+C.of[a])%side).T),side); l=C.id[a]; g=u[j,l] if l>=0 else W[j,-1-l]; s=C.sg[a]
                if s<0 and l>=0: ins.append((j*n+l,-1.,rot(pre)))
                pre=mul(pre,g if s>0 else inv(g))
                if s>0 and l>=0: ins.append((j*n+l,1.,rot(pre)))
            c,v=pre[:,0],pre[:,1:]; S+=(1-c).sum(); mx=max(mx,(2-2*c).max()**.5)
            if hess:
                I=c[:,None,None]*np.eye(3); up,lo=I-cr(v),I+cr(v)
                for x,(ia,sa,Ra) in enumerate(ins):
                    for y,(ib,sb,Rb) in enumerate(ins):
                        B=sa*sb*np.einsum('nji,njk,nkl->nil',Ra,I if x==y else (up if x<y else lo),Rb)
                        for al in range(3):
                            for be in range(3): np.add.at(H,(3*ia+al,3*ib+be),B[:,al,be])
        return S,H,mx
    rng=np.random.default_rng(3); w_ids=np.concatenate([3*(b*n+l)+np.arange(3) for b in range(NB) for l in range(n-3,n)]); u_ids=np.setdiff1d(np.arange(3*NB*n),w_ids)
    def schur(H): return H[np.ix_(w_ids,w_ids)]-H[np.ix_(w_ids,u_ids)]@np.linalg.solve(H[np.ix_(u_ids,u_ids)],H[np.ix_(u_ids,w_ids)])
    one=np.zeros((NB,4,4)); one[...,0]=1; U1=np.zeros((NB,n,4)); U1[...,0]=1
    H=ev(one,U1)[1]; Sc=schur(H); tp=np.tile(np.repeat([0,1,1],3),NB); m0,m2=[np.linalg.eigvalsh(np.linalg.inv(np.linalg.inv(Sc)[np.ix_(tp==t,tp==t)])).min() for t in (0,1)]
    print('B. flat field: smallest eigenvalue after integrating the first links: %.4f (links of direction 0), %.4f (directions 2,3); joint %.4f'%(m0,m2,np.linalg.eigvalsh(H).min()))
    need('  D_0 = 2.2 at the flat field',m0>=2.2,planted=True)
    X=1e-3*rng.normal(size=(NB,n,3)); W=ex(.3*rng.normal(size=(NB,4,3))); uu=ex(.2*rng.normal(size=(NB,n,3))); S0,H,_=ev(W,uu); Sp=ev(W,mul(uu,ex(X)),False)[0]; Sm=ev(W,mul(uu,ex(-X)),False)[0]
    need('  Hessian against a second difference',abs((Sp+Sm-2*S0)-X.ravel()@H@X.ravel())<1e-4*abs(X.ravel()@H@X.ravel()),'%.6e %.6e'%(Sp+Sm-2*S0,X.ravel()@H@X.ravel()))
    for d,r2,r1 in (('0.005','0.003','0.003'),('0.01','0.006','0.006')):
        k,D0,D2,g=[float(x.mid()) for x in best(d,r2,r1)]; worst=[]
        for tr in range(12):
            Z=rng.normal(size=(NB,4,3)); Z/=np.sqrt((Z**2).sum(-1,keepdims=True)); W=ex(float(d)/4*Z); X=rng.normal(size=(NB,n,3)); X/=np.sqrt((X**2).sum(-1,keepdims=True)); X[:,:-3]*=float(r1); X[:,-3:]*=float(r2)
            _,H,mx=ev(W,ex(X)); Sc=schur(H)-np.diag(np.tile(np.repeat([D0,D2,D2],3),NB)); worst.append(np.linalg.eigvalsh(Sc).min())
        need('  random fields at the edge of the region, delta %s, r %s: S'' - bound'%(d,r1),min(worst)>0,'smallest eigenvalue %.3f (bound D_0 = %.3f, D_2 = %.3f)'%(min(worst),D0,D2))
    print('RESULT','OK' if ok else 'NOT OK','%.0f s'%(time.time()-t0))
