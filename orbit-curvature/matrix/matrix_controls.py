"""Exact finite checks and controls for MATRIX.md."""
import os; os.environ.setdefault('OMP_NUM_THREADS','4')
import sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import time,numpy as np; from itertools import product; from matlib import *
t0=time.time(); rng=np.random.default_rng(9); bad=[]
def say(nm,ok,t=''): print(('PASS ' if ok else 'FAIL ')+nm+'  '+t,flush=True); bad.extend([] if ok else [nm])
print('--- 1. geometry: Bochner identity int |Hess f|^2 + V(grad f, grad f) = lambda int |grad f|^2 on two plaquettes, exact quadrature')
r=Row(2); U,w=r.quad2(16); G=r.geometry(U); X=G['J']; A=G['A']
for i,l in ((0,3),(1,3),(2,4.5)): q=(w@((A[:,i]**2).sum((1,2))+np.einsum('na,nab,nb->n',X[:,i],G['V'],X[:,i])))/(w@(X[:,i]**2).sum(1)); say(f'1 loop {i}',abs(q-l)<1e-9,f'{q:.10f}')
T0=terms(r,2); Bq,Zq=features(r,G,T0,1); wd=0                          # int <div_F B, p p> = - int <B_i, nabla_i (p p)> for p = grad a, grad c, all polynomial terms (rails excluded: last column)
for i in (0,2): p=X[:,i]; l=np.einsum('n,nkjl,nj,nl->k',w,Zq,p,p,optimize=True); q=-2*np.einsum('n,nkijl,nij,nl->k',w,Bq,A[:,i],p,optimize=True); wd=max(wd,abs(l-q)[:len(T0)].max())
say('1 divergence identity for all weight terms',wd<1e-8,f'{wd:.1e} ({len(T0)} terms)')
print('--- 2. two flavours: loss = int |[grad a, grad b]|^2/(|grad a|^2+|grad b|^2) / int (|grad a|^2+|grad b|^2)')
com=np.einsum('nihj,nj->nih',A[:,1:2],X[:,0])[:,0]-np.einsum('nihj,nj->nih',A[:,0:1],X[:,1])[:,0]; s=(X[:,0]**2).sum(1)+(X[:,1]**2).sum(1); loss=(w@((com**2).sum(1)/s))/(w@s); print(f'   loss {loss:.5f}, so mu <= {3-loss:.5f}'); lo2=(w@(com**2).sum(1))/(2*w@s)
D=Dual(r,G,G['V'],None,w,0); C=np.diag([1.,1.,0]); v=D.value(C+1e-12*np.eye(3)); say('2 same value from the general formula',abs(v-3+loss)<1e-6,f'{v:.6f}'); say('2 loss is positive',loss>.005)
print('--- 3. 3D torus of period 4, gauge transformations 1 on (4Z)^3: pointwise bound from the scalar Green function')
L=4; S=list(product(range(L),repeat=3)); ix={p:i for i,p in enumerate(S)}; K=6*np.eye(L**3); nb=[]
for p in S:
    for m in range(3): q=list(p); q[m]=(q[m]+1)%L; K[ix[p],ix[tuple(q)]]-=1; K[ix[tuple(q)],ix[p]]-=1; nb.append((ix[p],ix[tuple(q)]))
GD=np.zeros((L**3,L**3)); GD[1:,1:]=np.linalg.inv(K[1:,1:]); k=np.array([(GD[a,a]+GD[b,b]+2*GD[a,b])/4 for a,b in nb]); mx,av=k.max(),k.mean(); print(f'   largest k_l {mx:.5f}, mean {av:.5f}; bound 1/2 + 4 max k_l = {.5+4*mx:.4f}'); say('3 below the gap 3',.5+4*mx<3)
g0=np.linalg.inv(K[1:,1:]); say('3 trace identity sum_l k_l = 3 tr G - (number of free sites)/4',abs(k.sum()-3*np.trace(GD)+63/4)<1e-9)
print('--- 4. R^(3N)/SO(3), F = sum w_k |a_k|^2 (weak-coupling limit of a row): gap 4 w_1, matrix weights between 2 w_1 and the trial value')
for N in (2,3,5,10,20,40):
    om=np.sqrt(4-2*np.cos(np.pi*np.arange(1,N+1)/(N+1))); M=4000; a=rng.normal(size=(M,N,3))/np.sqrt(2*om)[None,:,None]; I=np.einsum('nk,ij->nij',(a**2).sum(2),np.eye(3))-np.einsum('nki,nkj->nij',a,a); Ii=np.linalg.inv(I); eps=np.zeros((3,3,3))
    for i,j,l in ((0,1,2),(1,2,0),(2,0,1)): eps[i,j,l]=1; eps[i,l,j]=-1
    J=np.einsum('ijl,nkj->nkli',eps,a); J=np.swapaxes(J,2,3); Kv=np.einsum('ijl,nkj->nkil',eps,a)                           # vertical field of xi: (xi x a_k)_i = eps_{i j l} xi_j a_l
    Vt=np.einsum('ijl,nkl->nkij',eps,a).reshape(M,3*N,3); Pv=Vt@Ii@np.swapaxes(Vt,1,2); Ph=np.eye(3*N)-Pv; E1=np.zeros((3*N,3)); E1[:3]=np.eye(3); Xa=Ph@E1; H2=np.repeat(2*om,3); hess=np.einsum('npa,p,npa->n',Xa,H2,Xa); tr=(Xa**2).sum((1,2))
    IX=(Xa**2).sum(1); Xk=Xa.reshape(M,N,3,3); IXm=np.einsum('nkia,nkia->n',Xk,Xk)[:,None,None]*np.eye(3)-np.einsum('nkia,nkja->nij',Xk,Xk); Sx=np.einsum('nij,nij->n',Ii,IXm)
    # horizontal derivatives of X^a = P_h e_1a by finite differences along an orthonormal horizontal basis (first 400 fields)
    kin=[]; h=1e-4
    for n in range(200):
        e,Q=np.linalg.eigh(Ph[n]); Q=Q[:,e>.5]
        def XX(da): b=a[n]+da.reshape(N,3); i_=(b**2).sum()*np.eye(3)-b.T@b; v=np.einsum('ijl,kl->kij',eps,b).reshape(3*N,3); return E1-v@np.linalg.solve(i_,v.T@E1)
        kin.append(sum((((XX(h*q)-XX(-h*q))/(2*h))**2).sum() for q in Q.T))
    val=(hess.mean()+Sx.mean()+np.mean(kin))/tr.mean(); print(f'   N={N}: trial value / gap = {val/(4*om[0]):.3f}   (lower bound 0.5)',flush=True)
say('4 ratio tends to 1/2',val/(4*om[0])<.6)
print('--- 5. double well on two plaquettes: F = -kap (a^2+b^2) given, matrix weights must stay below the small gap')
def galerkin(G,F,gF,w,deg):
    ex=[e for e in monos(3,[1,1,1],deg)]; v,g=poly(G['x'],ex); g=np.einsum('nki,nih->nkh',g,G['J']); W=w*np.exp(-(F-F.min())); W/=W.sum(); N0=np.einsum('n,nk,nl->kl',W,v,v); H0=np.einsum('n,nkh,nlh->kl',W,g,g); e,Q=np.linalg.eigh(N0); q=e>1e-11*e[-1]; T=Q[:,q]/np.sqrt(e[q]); return np.linalg.eigvalsh(T.T@H0@T)[:4],W
Gt=r.geometry(r.fields(rng,2200)); T=terms(r,3); Bt=features(r,Gt,T,2)
for kap in (0.,2.,5.,8.):
    ex=[(2,0,0),(0,2,0)]; c=np.array([-kap,-kap]); F,gF,HF=Ffield(G,c,ex); ev,W=galerkin(G,F,gF,w,9); Ft,gt,Ht=Ffield(Gt,c,ex); q=slice(0,1000); cc,mu=primal((Gt['V']+Ht)[q],Bt[0][q],Bt[1][q],gt[q],tol=2e-2); e=np.linalg.eigvalsh(crit(Gt['V']+Ht,*Bt,gt,cc)).min(); wr=np.linalg.eigvalsh(crit(Gt['V']+Ht,*Bt,gt,cc,sgn=1)).min(); D=Dual(r,G,G['V']+HF,gF,W,2); C=np.zeros((D.K,D.K)); g=[i for i,(k_,b) in enumerate(D.lab) if sum(D.ex[k_])==0]
    vv,CC,_=D.minimise(rng,it=60); print(f'   kap={kap}: gap {ev[1]:.4f}; matrix weights: fit {mu:.3f}, untouched {e:.3f}; trial upper bound {vv:.4f}; planted sign +B^2 would claim {wr:.3f}'); say(f'5 kap={kap} criterion does not exceed the gap',e<ev[1]+1e-3)
say('5 the gap is small at the last kap',ev[1]<.4)
r1=Row(1); G1=r1.geometry(r1.fields(rng,1500)); B1=features(r1,G1,terms(r1,1),1); z1=np.zeros((1500,1)); c1,mu1=primal(G1['V'],*B1,z1,tol=1e-3); wv=np.linalg.eigvalsh(crit(G1['V'],*B1,z1,8*c1,sgn=1)).min(); rv=np.linalg.eigvalsh(crit(G1['V'],*B1,z1,8*c1)).min()
say('5 one plaquette, g = infinity: criterion returns 3',abs(mu1-3)<5e-3,f'{mu1:.4f}'); say('5 PLANTED +B^2 in place of -B^2 is refused: it would claim more than the true gap 3',wv>4 and rv<0,f'{wv:.2f}, correct sign gives {rv:.1f}')
print('--- 6. U(1): two plaquettes, compact; constant one-form along a cycle of the orbit torus: value 0 for every matrix weight')
M=64; t=np.arange(M)*2*np.pi/M; K1=np.fft.fftfreq(M,1/M); T1,T2=np.meshgrid(t,t,indexing='ij')
for x in (0.,1.,3.):                                # orbit space: angles (t1,t2), inverse metric 4 on the diagonal, -1 off the diagonal; potential -2x(cos t1+cos t2) in the angle metric
    lin=4*K1[:,None]**2+4*K1[None]**2-2*K1[:,None]*K1[None]; Vp=-2*x*(np.cos(T1)+np.cos(T2)); psi=np.ones((M,M)); dt=.002
    for _ in range(4000): psi=np.exp(-dt*Vp/2)*np.fft.ifft2(np.exp(-dt*lin)*np.fft.fft2(np.exp(-dt*Vp/2)*psi)).real; psi/=np.sqrt((psi**2).sum())
    F=-2*np.log(np.abs(psi)); Fh=np.fft.fft2(F); d=lambda a,b: np.fft.ifft2(-(K1[:,None]**a*K1[None]**b)*Fh).real; F11,F12,F22=d(2,0),d(1,1),d(0,2); W=psi**2
    # one-form harmonic for the weighted measure: X = dt1 + grad u, div_F X = 0, solved by the weighted Hodge projection: minimum of int |X|^2
    g=np.array([[4.,-1],[-1,4.]]); from numpy.linalg import lstsq
    E=np.exp(1j*(np.arange(-12,13)[:,None,None,None]*T1+np.arange(-12,13)[None,:,None,None]*T2)).reshape(-1,M*M); k1=np.repeat(np.arange(-12,13),25); k2=np.tile(np.arange(-12,13),25); sq=np.sqrt(W.ravel()); Lc=np.linalg.cholesky(g); A1=np.stack([1j*k1[:,None]*E,1j*k2[:,None]*E]); A1=np.einsum('ab,akn->bkn',Lc,A1)*sq; b1=np.einsum('ab,an->bn',Lc,np.stack([np.ones(M*M),np.zeros(M*M)]))*sq
    c=lstsq(np.concatenate(list(A1),1).T,-np.concatenate(list(b1)),rcond=1e-10)[0]; X=np.stack([1+(1j*k1*c)@E,(1j*k2*c)@E]).reshape(2,M,M).real; Xu=np.einsum('ab,bij->aij',g,X)
    dX=np.stack([np.fft.ifft2(1j*K1[:,None]*np.fft.fft2(X,axes=(1,2)),axes=(1,2)).real,np.fft.ifft2(1j*K1[None]*np.fft.fft2(X,axes=(1,2)),axes=(1,2)).real]); nab=np.einsum('ab,cd,acij,bdij->ij',g,g,dX,dX); hs=F11*Xu[0]**2+2*F12*Xu[0]*Xu[1]+F22*Xu[1]**2; val=(W*(nab+hs)).sum()/(W*np.einsum('aij,aij->ij',X,Xu)).sum(); say(f'6 x={x}: harmonic form gives an upper bound for mu near 0',abs(val)<2e-2,f'{val:.1e}')
print('RESULT','OK' if not bad else 'FAILED '+str(bad),f'[{time.time()-t0:.0f}s]')
