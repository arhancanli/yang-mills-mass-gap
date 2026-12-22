import os; os.environ.setdefault('OMP_NUM_THREADS','4')
import sys; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import time,numpy as np; from matlib import *
t0=time.time(); rng=np.random.default_rng(1)
r=Row(2); G=r.geometry(r.haar(rng,4000)); print('mirror',r.sup,r.mir)
x=G['x']; J=G['J']; Gm=np.einsum('nih,njh->nij',J,J); a,b,c=x.T
print('gram check',abs(Gm[:,0,0]-(1-a*a)).max(),abs(Gm[:,0,1]-(c-a*b)/4).max(),abs(Gm[:,0,2]-.75*(b-a*c)).max(),'lap',abs(G['lap'][:,2]+4.5*c).max())
U,w=r.quad2(16); G=r.geometry(U); print('quadrature: int a^2',w@G['x'][:,0]**2,'c^2',w@G['x'][:,2]**2,'(1/4)')
for i,l in ((0,3),(1,3),(2,4.5)): print(' Bochner',i,(w@((G['A'][:,i]**2).sum((1,2))+np.einsum('na,nab,nb->n',G['J'][:,i],G['V'],G['J'][:,i])))/(w@(G['J'][:,i]**2).sum(1)),l)
print('no weights: min V',np.linalg.eigvalsh(r.geometry(r.fields(rng,5000))['V']).min())
# derivative check of div B by the divergence theorem: int div B : S = - int B : nabla S with S = grad a grad a etc
T=terms(r,2); print('params deg2',len(T)); B,Z=features(r,G,T,rails=2); Y=G['J'][:,0]; DY=G['A'][:,0]; Y2=G['J'][:,2]; D2=G['A'][:,2]
for (p,dp) in ((Y,DY),(Y2,D2)):
    l=np.einsum('n,nkjl,nj,nl->k',w,Z,p,p,optimize=True); q=-2*np.einsum('n,nkijl,nij,nl->k',w,B,dp,p,optimize=True); e=abs(l-q)/(abs(l)+abs(q)+1e-9); print(' divergence identity: worst',np.sort(abs(l-q))[-6:].round(6),'of size',abs(l).max().round(3))
print(time.time()-t0)
