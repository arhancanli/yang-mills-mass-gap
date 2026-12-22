# Deterministic second check of the tube kernel: 4 plaquettes around a square. Convolution on SU(2) by class-function quadrature.
import numpy as np
from scipy.special import iv
b,t,tp=2.0,0.7,1.1; G=4000; x=(np.arange(G)+.5)/G*np.pi; h=np.pi/G
f=np.exp(b*np.cos(x)); n=(2/np.pi*np.sin(x)**2*f).sum()*h; f/=n
c=np.array([(2/np.pi*np.sin(x)*np.sin((q+1)*x)*f).sum()*h for q in range(40)])/np.arange(1,41)   # f = sum d c chi
F=lambda a:sum((q+1)*c[q]**4*np.sin((q+1)*a)/np.sin(a) for q in range(40))
v=(np.arange(20000)+.5)/10000-1; ang=np.arccos(np.cos(t)*np.cos(tp)+np.sin(t)*np.sin(tp)*v)
K1=F(ang).mean(); u=np.array([iv(q+1,b)/iv(1,b) for q in range(40)]); q=np.arange(40)
K2=(u**4*np.sin((q+1)*t)/np.sin(t)*np.sin((q+1)*tp)/np.sin(tp)).sum(); print('RESULT',K1,K2,'I1 norm',n,2*iv(1,b)/b)
rng=np.random.default_rng(11); 
def r(N): q=rng.normal(size=(N,4)); return q/np.linalg.norm(q,axis=1)[:,None]
def mul(a,b): return np.concatenate([(a[:,:1]*b[:,:1]-(a[:,1:]*b[:,1:]).sum(1,keepdims=True)),a[:,:1]*b[:,1:]+b[:,:1]*a[:,1:]+np.cross(a[:,1:],b[:,1:])],1)
J=np.array([1,-1,-1,-1]); m=[]
for _ in range(20):
    N=500000; L=[r(N) for _ in range(4)]; I=np.tile([1.,0,0,0],(N,1)); A=np.tile([np.cos(t),np.sin(t),0,0],(N,1)); B=np.tile([np.cos(tp),0,np.sin(tp),0],(N,1))
    s=0
    for i in range(4):
        a,bb=(A,B) if i==3 else (I,I); s=s+b*mul(mul(a,L[(i+1)%4]),mul(bb*J,L[i]*J))[:,0]
    m.append((np.exp(s)/n**4).mean())
print('RESULT direct Monte Carlo over the four links, 1e7 samples:',np.mean(m),'+-',np.std(m)/20**.5)
