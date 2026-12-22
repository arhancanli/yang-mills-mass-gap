#!/usr/bin/env python3
"""1: complete factor-2 step (four sub-steps) in one shot: Hessian in all 45 fluctuation variables per block, flat and thermal.
2: thermal lattices 8^4: how often the hypotheses of Theorem 2 hold. 3: repeated blocking, midpoints against decimation. CHECKED."""
import sys,os,time; sys.dont_write_bytecode=True; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sl
from fibre import *
np.seterr(all='ignore'); rng=np.random.default_rng(11); t0=time.time(); un=np.eye(4,dtype=int)
src=open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'fibre_check.py')).read()
ns={'np':np,'rng':rng}; ns.update({k:globals()[k] for k in ('Lat','mul','inv','exp','rot','crossm','omega','weights','loops','evaluate','diag_bound')})
exec('def small'+src.split('def small')[1].split('\n')[0],ns); exec('def heat'+src.split('def heat')[1].split("print('4 thermal")[0],ns); heat,block,wa=ns['heat'],ns['block'],ns['wa']
def cycle(f,U):                 # words of the fine links in the letters V, u_1..u_4
    lats=[f]; us=[]; X=U
    for e in range(4):
        top=lats[-1]; par=top.co[:,e]%2; h=np.zeros((top.N,4)); h[:,0]=1; o=par==1; h[o]=X[e][top.hop(-un[e])[0]][o]   # gauge in which the pair links are 1
        for j in range(1,len(lats)):             # earlier u (on lattice j, at the end point of the link) turn with it
            c=lats[j].co.copy()
            for m in range(4):
                a=(c+un[m])%np.array(lats[j].D)
                for d in range(j,len(lats)-1): a[:,d]//=2
                g=h[np.ravel_multi_index(tuple(a.T),top.D)]; us[j-1][m]=mul(mul(g,us[j-1][m]),inv(g))
        lat,X,u=block(top,X,e); lats.append(lat); us.append(u)
    V=X; vals=[]; mult=[]; ids={}
    word=[[[('V',m,y,1)] for y in range(lats[4].N)] for m in range(4)]
    for k in (4,3,2,1):
        e=k-1; lo,up=lats[k-1],lats[k]; new=[[None]*lo.N for _ in range(4)]
        y=lo.co.copy(); par=y[:,e]%2; y[:,e]//=2; iy=np.ravel_multi_index(tuple(y.T),up.D)
        for m in range(4):
            for x in range(lo.N):
                if m==e: new[m][x]=[] if par[x]==0 else word[m][iy[x]]
                else: new[m][x]=word[m][iy[x]]+[(k,m,iy[x],1 if par[x]==0 else -1)]
        word=new
    return lats,V,us,word
def hess(lats,V,us,word,flat=False):
    f=lats[0]; ids={}; val=[]; mult=[]
    for k in (1,2,3,4):
        for m in range(4):
            if m!=k-1:
                for y in range(lats[k].N): ids[(k,m,y)]=len(val); val.append(us[k-1][m][y]); mult.append(0)
    n=len(val); val=np.array(val); S=0; R=[];C=[];B=[]
    for m in range(4):
        for x in range(f.N):
            for l in word[m][x]:
                if l[0]!='V': mult[ids[l[:3]]]+=1
    J=[f.hop(un[m])[0] for m in range(4)]; g=lambda l: (V[l[1]][l[2]] if l[0]=='V' else val[ids[l[:3]]])*(1 if l[3]==1 else np.array([1,-1,-1,-1]))
    iw=lambda w: [(a,b,c,-s) for a,b,c,s in reversed(w)]
    for m in range(4):
        for q in range(m+1,4):
            for x in range(f.N):
                w=word[m][x]+word[q][J[m][x]]+iw(word[m][J[q][x]])+iw(word[q][x])
                if flat:
                    I=[ids[l[:3]] for l in w if l[0]!='V']; sg=np.array([l[3] for l in w if l[0]!='V'],float)
                    for i,a in enumerate(I): R+= [a]*len(I); C+=I; B+=list(sg[i]*sg)
                    continue
                pre=np.array([1.,0,0,0]); ins=[]
                for l in w:
                    if l[0]!='V' and l[3]==1: ins.append((ids[l[:3]],1.,rot(pre)))
                    pre=mul(pre,g(l))
                    if l[0]!='V' and l[3]==-1: ins.append((ids[l[:3]],-1.,rot(pre)))
                S+=1-pre[0]; c=pre[0]; cr=crossm(pre[1:]); Rm=np.stack([s*r for _,s,r in ins]); I=np.array([i for i,_,_ in ins]); K=len(I)
                tri=np.sign(np.arange(K)[:,None]-np.arange(K)[None]); M=c*np.eye(3)[None,None]+tri[:,:,None,None]*cr
                Z=np.einsum('aji,abjk,bkl->abil',Rm,M,Rm); R.append((3*I[:,None,None,None]+np.arange(3)[None,None,:,None]+np.zeros((K,K,3,3),int)).ravel()); C.append((3*I[None,:,None,None]+np.arange(3)[None,None,None,:]+np.zeros((K,K,3,3),int)).ravel()); B.append(Z.ravel())
    if flat: return sp.csc_matrix((B,(R,C)),shape=(n,n)),np.array(mult,float)
    return S,sp.csc_matrix((np.concatenate(B),(np.concatenate(R),np.concatenate(C))),shape=(3*n,3*n)).toarray(),np.repeat(np.array(mult,float),3)
good=True; print('1. complete factor-2 step in one shot, 45 variables per block')
for L in (4,8):
    f=Lat((L,)*4); U=np.zeros((4,f.N,4)); U[...,0]=1; l,V,us,w=cycle(f,U); H,mu=hess(l,V,us,w,flat=True)
    a=sl.eigsh(H,k=1,sigma=0.01,return_eigenvectors=False)[0]; D=sp.diags(1/np.sqrt(mu)); b=sl.eigsh((D@H@D).tocsc(),k=1,sigma=0.01,return_eigenvectors=False)[0]
    print('   flat, fine side %d: smallest eigenvalue %.4f (PROVED lower bound 8/9 = 0.889); in the metric counting fine links (multiplicities %s) %.4f (PROVED 2/7 = 0.286)'%(L,a,sorted(set(int(z) for z in mu)),b))
for b in (6,8,12,16,24,40):
    f,U=heat(b); l,V,us,w=cycle(f,U); S,H,mu=hess(l,V,us,w); S0=wa(f,U,(1,1,1,1)); ev=np.linalg.eigvalsh(H)[0]; q=1/np.sqrt(mu); ev2=np.linalg.eigvalsh(q[:,None]*H*q)[0]
    good&=abs(S-S0)<1e-8; print('   b=%4g: action check %.0e, smallest eigenvalue %.3f, with the measure %.3f; fine-link metric %.3f'%(b,abs(S-S0),ev,ev+4/b,ev2),flush=True)
print('   %.0f s'%(time.time()-t0))
print('2/3. lattice 8^4. first sub-step: share of links with D_l <= 0, with star action > 0.38, with Phi_l > 4;  then b x mean plaquette after 0,1,2 complete steps')
for b in (12,16,24,40,80,160,320):
    f,U=heat(b,8,40); lat,V,u=block(f,U); S,rec,_=evaluate(lat,0,V,u,hess=False); D=diag_bound(lat,rec,0); pos={1:0,2:1,3:2}; N=lat.N
    star=np.zeros(3*N); Phi=np.zeros(3*N); t=np.arccos(u[...,0]); Vp={}
    for kind,pl,th,ids in rec:
        for i in (ids[:1] if kind=='pin' else ids): np.add.at(star,i,1-np.cos(th))
    for m in (1,2,3):
        i=pos[m]*N+np.arange(N); Phi[i]+=8*t[m]**2
    for m in range(4):
        for q in range(m+1,4):
            jm,_=lat.hop(un[m]); jq,_=lat.hop(un[q]); tau=np.arccos(np.clip(mul(mul(V[m],V[q][jm]),inv(mul(V[q],V[m][jq])))[:,0],-1,1)); y=np.arange(N)
            if m==0:
                x=tau+t[q]+t[q][jm]; np.add.at(Phi,pos[q]*N+y,x*x/2); np.add.at(Phi,pos[q]*N+jm,x*x/2)
            else:
                x=tau+t[m]+t[q][jm]+t[m][jq]+t[q]; z=2*(x+x*x/2)
                for i in (pos[m]*N+y,pos[q]*N+jm,pos[m]*N+jq,pos[q]*N+y): np.add.at(Phi,i,z)
    av=[wa(f,U,(1,)*4)/6/f.N*b]; X,la=U,f
    for c in (1,2):
        for e in range(4): la,X,_=block(la,X,e)
        av.append(wa(la,X,(1,)*4)/6/la.N*b)
    de=[av[0]]; X,la=U,f
    for c in (1,2):
        Dn=tuple(d//2 for d in la.D); ln=Lat(Dn); i0=np.ravel_multi_index(tuple((2*ln.co).T),la.D); X=np.stack([mul(X[m],X[m][la.hop(un[m])[0]])[i0] for m in range(4)]); la=ln; de.append(wa(la,X,(1,)*4)/6/la.N*b)
    print('   b=%4g: D<=0 %.4f  star>0.38 %.4f  Phi>4 %.4f | midpoints %s | decimation %s'%(b,(D<=0).mean(),(star>.38).mean(),(Phi>4).mean(),' '.join('%.3f'%z for z in av),' '.join('%.3f'%z for z in de)),flush=True)
print('   free theory for comparison (1.5 x variances of compare.py): midpoints 0.750 0.352 0.258; decimation 0.750 2.05 4.89')
print('   %.0f s'%(time.time()-t0))
print('RESULT','OK (action reproduced in the 45 variables)' if good else 'NOT OK')
