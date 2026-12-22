#!/usr/bin/env python3
"""Referee 1: Lemma 1, Theorem 2, the star constant, the caps, the 25 plaquettes, the 26 neighbours, the weighted form of Theorem 3(ii).
Blocked direction = axis 0 here."""
import numpy as np, sys, os, time
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from midlib import *
rng=np.random.default_rng(77); t0=time.time(); ok=True
def say(n,g,t):
    global ok; ok&=bool(g); print(('PASS ' if g else 'FAIL ')+n+': '+t,flush=True)
om=lambda s:s+np.sqrt(2*s)
def loops(V,u):
    """lists (kind, action, [flat link ids]) ; link id = (m-1)*N+site"""
    U=unblock(V,u,0); D=V.shape[1:5]; N=int(np.prod(D)); y=np.arange(N).reshape(D); f=lambda A,m:np.roll(A,-1,axis=m); out=[]
    ev,od=slice(0,None,2),slice(1,None,2)
    for m in (1,2,3):
        s=1-plaq(U,0,m)[...,0]; k=(m-1)*N; out.append(('pin',s[ev],[k+y])); out.append(('odd',s[od],[k+y,k+f(y,0)]))
        for n in range(m+1,4):
            s=1-plaq(U,m,n)[...,0]; j=(n-1)*N
            for p in (ev,od): out.append(('cop',s[p],[k+y,j+f(y,m),k+f(y,n),j+y]))
    return out,3*N
def star_D(V,u,fac=1.):
    L,n=loops(V,u); h=np.zeros(n); D=np.full(n,4.)
    for kind,s,ids in L:
        for i in ids:
            np.add.at(h,i.ravel(),s.ravel()); np.add.at(D,i.ravel(),-(4*s if kind=='pin' else s if kind=='odd' else fac*om(np.clip(s,0,None))).ravel())
    return h,D
def upack(x,D): u=np.zeros((4,)+D+(4,)); u[0,...,0]=1; u[1:]=exp(x.reshape((3,)+D+(3,))); return u
def move(u,Y): D=u.shape[1:5]; w=u.copy(); w[1:]=mul(exp(Y.reshape((3,)+D+(3,))),u[1:]); return w
# 1 Lemma 1: smallest eigenvalue of the form for n moved factors, against sin(th)cot((pi-th)/n), axes in R^3
bad=0
for n in (2,3,4,5,8,12):
    for th in rng.uniform(0,np.pi,40):
        v=unit(rng.normal(size=3))*np.sin(th); c=np.cos(th); X=np.array([[0,-v[2],v[1]],[v[2],0,-v[0]],[-v[1],v[0],0]]); M=np.block([[c*np.eye(3)+(-X if b>a else X if b<a else 0*X) for b in range(n)] for a in range(n)])
        bad=max(bad,abs(np.linalg.eigvalsh(M)[0]+np.sin(th)/np.tan((np.pi-th)/n)))
say('1 Lemma 1, n = 2,3,4,5,8,12',bad<1e-11,'largest error %.1e'%bad)
# 2 Hessian against finite differences, first sub-step and complete step
D=(2,2,2,2)
V=haar(rng,(4,)+D); u=upack(rng.normal(size=(144))*.5,D); s0,H=hessian(V,[(0,u)]); Y=rng.normal(size=144); e=1e-3; g=lambda s:S(unblock(V,move(u,s*Y),0)); fd=(-g(2*e)+16*g(e)-30*g(0)+16*g(-e)-g(-2*e))/(12*e*e)
say('2 first sub-step, S and S\'\'',abs(s0-g(0))<1e-9 and abs(fd/(Y@H@Y)-1)<1e-6,'relative %.1e'%abs(fd/(Y@H@Y)-1))
U=haar(rng,(4,4,4,4,4)); Vc,lev=cycle(U); s0,Hc=hessian(Vc,lev); Y=rng.normal(size=Hc.shape[0])
def mv(s):
    k=0; out=[]
    for e_,w in lev:
        w=w.copy()
        for m in range(4):
            if m!=e_: z=w[m].size//4; w[m]=mul(exp(s*Y[3*k:3*(k+z)].reshape(w[m].shape[:-1]+(3,))),w[m]); k+=z
        out.append((e_,w))
    return S(rebuild(Vc,out))
fd=(-mv(2*e)+16*mv(e)-30*mv(0)+16*mv(-e)-mv(-2*e))/(12*e*e); say('2 complete step (45 per block), S and S\'\'',abs(s0-S(U))<1e-8 and abs(fd/(Y@Hc@Y)-1)<1e-5,'S = %.3f, difference %.1e, relative %.1e'%(s0,abs(s0-S(U)),abs(fd/(Y@Hc@Y)-1)))
I=np.zeros((4,4,4,4,4,4)); I[...,0]=1; ev=np.linalg.eigvalsh(hessian(*cycle(I))[1])[0]; say('2 one-shot gap at the flat field',abs(ev-1.5279)<1e-3,'%.4f'%ev)
# 3 Theorem 2: adversarial search for lambda_min(S'' - diag D) and for lambda_min(S'') at given largest star action
def search(obj,x,steps,sig):
    f=obj(x)
    for i in range(steps):
        z=x+sig*rng.normal(size=x.shape)*(rng.random(x.shape)<rng.choice([.03,.2,1])); g=obj(z)
        if g<f: x,f=z,g; sig*=1.15
        else: sig*=.985
        sig=max(sig,1e-4)
    return x,f
D3=(2,3,3,3); nl=54; nV=4*nl*3; dims=3*nl*3        # sides 3: no link meets a plaquette twice in the copies
mk=lambda x:(exp(x[:nV].reshape((4,)+D3+(3,))),upack(x[nV:],D3))
def norm_to(x,h):
    for _ in range(4): x=x*np.sqrt(h/star_D(*mk(x))[0].max())
    return x
def f1(x,fac=1.):
    V,u=mk(x); _,H=hessian(V,[(0,u)]); _,d=star_D(V,u,fac); return np.linalg.eigvalsh(H-np.diag(np.repeat(d,3)))[0]
best=9
for h in (.05,.38,1.5):
    x,f=search(lambda x:f1(norm_to(x,h)),rng.normal(size=nV+dims)*np.concatenate([np.ones(nV),.3*np.ones(dims)])*.05,220,.01); best=min(best,f); print('     3 largest star action %.2f: smallest eigenvalue of S\'\' - diag(D) found %.4f'%(h,f))
say('3 Theorem 2 not violated',best>-1e-9,'%.4f'%best)
for h in (.05,.2,.38):
    def f2(x): V,u=mk(norm_to(x,h)); return np.linalg.eigvalsh(hessian(V,[(0,u)])[1])[0]
    x,f=search(f2,rng.normal(size=nV+dims)*np.concatenate([np.ones(nV),.2*np.ones(dims)])*.05,260,.01); print('     3 largest star action = %.2f: smallest eigenvalue of S\'\' found on lattice fields %.3f, bound 4(1-sqrt h-h) = %.3f'%(h,f,4*(1-h**.5-h))); ok&=f>=4*(1-h**.5-h)
# 3b Lemma 1 is the only loss: one plaquette alone with 0.97 omega_4 must be refused
th=.3; v=np.array([0,0,np.sin(th)]); X=np.array([[0,-v[2],v[1]],[v[2],0,-v[0]],[-v[1],v[0],0]]); M=np.block([[np.cos(th)*np.eye(3)+(-X if b>a else X if b<a else 0*X) for b in range(4)] for a in range(4)]); say('3 planted 0.97 omega_4',np.linalg.eigvalsh(M)[0]<-.97*om(1-np.cos(th)),'refused')
# 4 the star region {h_l < 0.38 for all l} is not geodesically convex
D4=(4,4,4,4); V=np.zeros((4,)+D4+(4,)); V[...,0]=1; al=np.arccos(1-.03805); V[1,0,0,0,0]=exp(np.array([0,0,al])); l0=0
N=256; one=np.zeros(3*N*3); hh=lambda Y:star_D(V,move(upack(one,D4),Y))[0]
site=lambda *y:np.ravel_multi_index(tuple(np.array(y)%4),D4); par=[1*N+site(0,1,0,0),0*N+site(0,0,1,0),1*N+site(0,0,0,0)]
def Yof(z): Y=np.zeros((3*N,3)); Y[par]=z.reshape(3,3); return Y
B=np.zeros((9,9)); E=np.eye(9)*1e-2; F=lambda z:hh(Yof(z))[l0]; f0=F(np.zeros(9))
for i in range(9):
    for j in range(9): B[i,j]=(F(E[i]+E[j])-F(E[i]-E[j])-F(E[j]-E[i])+F(-E[i]-E[j]))/4e-4
w,Z=np.linalg.eigh((B+B.T)/2); z=Z[:,0]*.1; hp,hm,h0=hh(Yof(z)),hh(Yof(-z)),hh(Yof(0*z))
say('4 star region not geodesically convex',hp.max()<.38 and hm.max()<.38 and h0.max()>.38,'largest star action at the two ends %.5f, %.5f, at the midpoint of the geodesic %.5f'%(hp.max(),hm.max(),h0.max()))
# 5 caps: maximise the angle of the block plaquette given both copies <= 2r and t <= r
for r in (.03,.06):
    s_0=1-np.cos(2*r); tau=np.arccos(np.cos(2*r)-2*r*r*om(1-np.cos(6*r))); best=0
    for rep in range(12):
        def ob(x):
            Q=exp(x[:3]); W=[Q]+[np.array([1.,0,0,0])]*3; t=x[3:].reshape(4,3); L=np.linalg.norm(t,axis=1).max(); us=[exp(q) for q in t]; p=[]
            for sg in (1,-1):
                q=Q
                for a in range(4): q=mul(q,us[a] if (sg>0)==(a<2) else inv(us[a]))
                p.append(np.arccos(np.clip(q[0],-1,1)))
            return -np.linalg.norm(x[:3])+20*max(0,max(p)-2*r)+20*max(0,L-r)
        x,f=search(ob,rng.normal(size=15)*r/2,1500,r/5); best=max(best,-f)
    say('5 cap tau(%.2f)'%r,best<=tau*(1+1e-9),'largest block angle found %.5f <= tau = %.5f (2r = %.2f)'%(best,tau,2*r))
# 6 geometry: 25 plaquettes, 26 couplings
V1=np.zeros((4,)+D4+(4,)); V1[...,0]=1; L,n=loops(V1,upack(one,D4)); inc=[]
for a,(kind,s,ids) in enumerate(L):
    I=np.stack([i.ravel() for i in ids],1); inc+= [(kind,(a,k),set(row)) for k,row in enumerate(I)]
at0=[x for x in inc if l0 in x[2]]; nb=set().union(*[x[2] for x in at0]); P={x[1] for x in at0 if x[0]!='pin'}|{x[1] for x in inc if x[0]=='pin' and x[2]&nb}
H=hessian(V1,[(0,upack(one,D4))])[1]; row=sum(np.linalg.norm(H[:3,3*k:3*k+3],2) for k in range(1,n)); say('6 counts',len(at0)==11 and len(P)==25 and abs(row-26)<1e-9,'fine plaquettes on a link %d, links sharing one %d, plaquettes that decide regularity %d, sum of coupling norms at the flat field %.3f'%(len(at0),len(nb)-1,len(P),row))
# 7 weighted form at a regular field: long block lattice, weights e^(m rho) from midpoint distances
r=.03; DL=(2,2,2,8); U=heat(rng,(4,2,2,8),2500.,30); Vb,ub,_=block(U,0); t=np.arccos(np.clip(ub[1:,...,0],-1,1)); H=hessian(Vb,[(0,ub)])[1]; h,d=star_D(Vb,ub)
co=np.array([np.unravel_index(i%64,DL) for i in range(192)],float); mm=np.arange(192)//64+1; co[np.arange(192),mm]+=.5; dd=np.abs(co-co[0]); dd=np.minimum(dd,np.array(DL)-dd).sum(1); lam=2.33
for m,pl in ((.27,False),(1.2,True)):
    w=np.repeat(np.exp(m*dd),3); K=w[:,None]*H/w[None]; e0=np.linalg.eigvalsh((K+K.T)/2)[0]; need=lam-26*(np.cosh(.27)-1)
    say('7 weighted Hessian, m=%.2f%s'%(m,' (planted, too large)' if pl else ''),(e0<need) if pl else e0>=need,'smallest eigenvalue %.3f, proof needs %.3f; largest t %.3f, min D_l %.2f'%(e0,need,t.max(),d.min()))
print('RESULT','OK' if ok else 'NOT OK','%.0f s'%(time.time()-t0))
