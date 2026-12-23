# Topological cut of codimension 3: R_k = {U_p1 = - N/|N|}, N = 1 + k * sum Im(neighbour loops based at the same site). F = U_p1 (N/|N|)^* is homotopic to U_p1.
# min phi over R_k bounds the 3-width from below. d=3, period L.
import numpy as np, sys
sys.path.insert(0,'.')
from agmon import *
from scipy.optimize import minimize
def loops(L,mode):   # loop = list of (x,y,z,mu,dir); p1 = (0;0,1): links a,b,c*,d*
    def step(x,m,s):
        x=list(x)
        if s>0: l=(x[0]%L,x[1]%L,x[2]%L,m,1); x[m]+=1
        else: x[m]-=1; l=(x[0]%L,x[1]%L,x[2]%L,m,-1)
        return tuple(x),l
    def path(x,mv):
        r=[]
        for m,s in mv: x,l=step(x,m,s); r.append(l)
        return r,x
    P=[(0,1),(1,1),(0,-1),(1,-1)]; p1=path((0,0,0),P)[0]; out=[]
    for i in range(4 if mode=='all' else 1):
        pre,x=path((0,0,0),P[:i]); m,s=P[i]
        for (n,t) in [(n,t) for n in range(3) if n!=m for t in (1,-1)]:
            if (n,t)==P[(i+1)%4]: continue     # that loop is p1 itself
            q,_=path(x,[(m,s),(n,t),(m,-s),(n,-t)]); back=[(a,b,c,d,-e) for a,b,c,d,e in pre[::-1]]; out.append(pre+q+back)
    return p1,out
def loopval(e,lp):
    qs=[e[0][l[:4]] if l[4]>0 else cj(e[0][l[:4]]) for l in lp]; pr=[np.array([1.,0,0,0])]
    for q in qs: pr.append(qm(pr[-1],q))
    return qs,pr
def back(e,lp,qs,pr,c,g):   # add gradient of <c, product> to g
    su=np.array([1.,0,0,0])
    for i in range(len(lp)-1,-1,-1):
        d=qm(cj(pr[i]),qm(c,cj(su))); 
        if lp[i][4]<0: d=cj(d)
        g[0][lp[i][:4]]+=d; su=qm(qs[i],su)
def cutpen(L,k,mode,MU):
    p1,nb=loops(L,mode)
    def f(e):
        q1,r1=loopval(e,p1); U=r1[-1]; V=[loopval(e,l) for l in nb]; N=np.array([1.,0,0,0])
        for _,r in V: N=N+k*np.array([0,1,1,1])*r[-1]
        nn=np.linalg.norm(N); g=np.zeros_like(e); back(e,p1,q1,r1,MU*N,g); c=k*np.array([0,1,1,1])*(N/nn+U)*MU
        if k: 
            for l,(qs,r) in zip(nb,V): back(e,l,qs,r,c,g)
        f.info=(U,N/nn); return MU*(nn+U@N),g
    return f
if __name__=='__main__':
    L=3; K=int(sys.argv[1]) if len(sys.argv)>1 else 12
    e=np.random.default_rng(0).normal(size=(1,L,L,L,3,4)); e/=np.linalg.norm(e,axis=-1,keepdims=True); f=cutpen(L,.7,'all',3.); v=np.random.default_rng(1).normal(size=e.shape); h=1e-6
    print("gradient check",(f(e+h*v)[0]-f(e-h*v)[0])/(2*h),(f(e)[1]*v).sum())
    for mode,ks in (('one',(0,.3,.6,1.,2.)),('all',(.1,.2,.4,.8))):
        for k in ks:
            res=[]
            for seed in range(4):
                a=np.zeros((L,)*3+(3,)); 
                if seed==0: a[0,0,0,0]=np.pi
                elif seed==1: a[0,0,0,0]=a[1,0,0,1]=np.pi/4; a[0,1,0,0]=a[0,0,0,1]=-np.pi/4
                elif seed==2: a[0,0,0,0]=np.pi/2; a[0,1,0,0]=-np.pi/2
                else: a[0,0,0,0]=a[1,0,0,1]=np.pi/3; a[0,1,0,0]=a[0,0,0,1]=-np.pi/3; a+=.3*np.random.default_rng(7).normal(size=a.shape)
                q0=straight(a,K); f=cutpen(L,k,mode,400.); q,ph,n=solve(q0,None,free_end=f,it=350,n0=0.08); pj=f(q[-1:])[0]; U=f.info[0]; res.append((np.sqrt(max(ph**2-pj,0)),length(q),pj,U[0]))
            r=min(res); print(f"cut {mode} k={k}: phi by seed {[round(float(z[0]),3) for z in res]}  length {[round(float(z[1]),3) for z in res]} | min: phi {r[0]:.3f}, Re U_p1 {r[3]:+.3f}, penalty {r[2]:.1e} | (4/3) phi = {4/3*min(z[1] for z in res):.3f} (needs > 4.0376)",flush=True)
