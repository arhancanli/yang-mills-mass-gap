"""Trace bound at g = infinity: every matrix weight has mu <= <tr_h (1/2 + Q)> / dim h. Any graph; gauge group full or frozen on given sites."""
import os; os.environ.setdefault('OMP_NUM_THREADS','4')
import sys,time; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np; from itertools import product; from matlib import rot
rng=np.random.default_rng(4); t0=time.time(); eps=np.zeros((3,3,3))
for i,j,k in ((0,1,2),(1,2,0),(2,0,1)): eps[i,j,k]=1; eps[i,k,j]=-1
def sample(V,links,frozen,U=None):
    E=len(links); U=rng.normal(size=(E,4)) if U is None else U; U/=np.linalg.norm(U,axis=1)[:,None]; R=rot(U); D=np.zeros((3*E,3*V)); M=D.copy(); I=np.eye(3)
    for l,(x,y) in enumerate(links): D[3*l:3*l+3,3*x:3*x+3]+=I; D[3*l:3*l+3,3*y:3*y+3]-=R[l]; M[3*l:3*l+3,3*x:3*x+3]+=I/2; M[3*l:3*l+3,3*y:3*y+3]+=R[l]/2
    fr=[3*x+a for x in range(V) if x not in frozen for a in range(3)]; D=D[:,fr]; M=M[:,fr]; u,s,vt=np.linalg.svd(D,full_matrices=True); k=int((s>1e-7).sum()); hz=u[:,k:]; W=vt[:k].T/s[:k]; MW=M@W; h=hz.shape[1]
    trS=0; c=0; H3=hz.reshape(E,3,h); W3=MW.reshape(E,3,k)
    for l in range(E): K=W3[l]@W3[l].T; trS+=np.trace(K)*(H3[l]**2).sum()-np.einsum('ia,ij,ja->',H3[l],K,H3[l])
    # sum over horizontal pairs |(MW)^T [X_a, X_b]|^2
    A=np.einsum('abc,lak->lbck',eps,W3); T=np.einsum('lbck,lbi->lcki',A,H3); T=np.tensordot(T,H3,axes=([0,1],[0,1])); return .5*h+trS+(T**2).sum(),h
def row(n): s=lambda i,k:2*i+k; return 2*n+2,[(s(i,0),s(i+1,0)) for i in range(n)]+[(s(i,1),s(i+1,1)) for i in range(n)]+[(s(i,0),s(i,1)) for i in range(n+1)]
def box(dims,per=False):
    S=list(product(*[range(a) for a in dims])); ix={p:i for i,p in enumerate(S)}; L=[]
    for p in S:
        for m in range(len(dims)):
            q=list(p); q[m]+=1
            if per: q[m]%=dims[m]
            if tuple(q) in ix: L.append((ix[p],ix[tuple(q)]))
    fr={ix[p] for p in S if any(c in (0,a-1) for c,a in zip(p,dims))}; return len(S),L,fr
def mean(V,L,fr,reps): r=np.array([sample(V,L,fr) for _ in range(reps)]); v=r[:,0]/r[0,1]; return v.mean(),v.std()/np.sqrt(reps),int(r[0,1])
if __name__=='__main__':
    for n,reps in ((3,3000),(4,1500),(6,600),(10,200),(16,60)): m=mean(*row(n),set(),reps); print(f'row of {n}: trace bound {m[0]:.3f} +- {m[1]:.3f}, dim h {m[2]}',flush=True)
    V,L,fr=box((4,4,4),1); m=mean(V,L,{0},4); print(f'torus (4, 4, 4), gauge transformations 1 at one site: trace bound {m[0]:.3f} +- {m[1]:.3f} (proved pointwise bound 1.895)',flush=True)
    for d,per,full,reps in (((3,3),0,1,400),((5,5),0,1,60),((9,9),0,1,8),((3,3),1,1,300),((6,6),1,1,20),((2,2,2),0,1,800),((3,3,3),0,1,30),((4,4,4),0,1,5),((3,3,3),1,1,15),((4,4,4),1,1,4),((4,4,4),0,0,8),((5,5,5),0,0,3)):
        V,L,fr=box(d,per); m=mean(V,L,set() if full else fr,reps); print(f'{"torus" if per else "box"} {d} sites, {"all" if full else "interior"} gauge transformations: trace bound {m[0]:.3f} +- {m[1]:.3f}, dim h {m[2]} [{time.time()-t0:.0f}s]',flush=True)
