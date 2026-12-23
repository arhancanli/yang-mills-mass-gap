import numpy as np
rng=np.random.default_rng(1)
def meanS(N,L1,L2,b,M=4000000,ch=200000):
    n=d=0
    out=[]
    for _ in range(M//ch):
        s=rng.normal(size=(ch,L1,L2,N)); s/=np.linalg.norm(s,axis=-1,keepdims=True)
        S=np.sum(s*np.roll(s,1,1),axis=(1,2,3))+np.sum(s*np.roll(s,1,2),axis=(1,2,3)); w=np.exp(b*S)
        out.append((np.mean(w*S),np.mean(w)))
    o=np.array(out); r=o[:,0].sum()/o[:,1].sum(); e=np.std(o[:,0]-r*o[:,1])/o[:,1].mean()/np.sqrt(len(o)); return r,e
for N in (2,3):
    a=meanS(N,2,4,.5); c=meanS(N,4,4,.5,2000000)
    print("Haar",N,2,.5,round(2*a[0]-c[0],4),round((4*a[1]**2+c[1]**2)**.5,4))
