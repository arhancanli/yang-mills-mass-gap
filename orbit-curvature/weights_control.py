"""Controls and constants for WEIGHTS.md."""
import numpy as np, sys, os
from scipy.optimize import minimize_scalar
from scipy.integrate import quad
src=open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'weights_num.py')).read()
def load(n): sys.argv=['x',str(n),'light']; g={}; exec(compile(src.split("if __name__")[0],'weights_num.py','exec'),g); return g
rng=np.random.default_rng(3); bad=[]
def say(nm,ok,t=''): print(('PASS ' if ok else 'FAIL ')+nm+'  '+t); bad.extend([] if ok else [nm])
print('--- 1. trial field grad t_p at g = infinity: E = 1/2 + <S> + 1/3 against the volume')
def mul(p,q): return np.concatenate([p[...,:1]*q[...,:1]-(p[...,1:]*q[...,1:]).sum(-1,keepdims=True), p[...,:1]*q[...,1:]+q[...,:1]*p[...,1:]+np.cross(p[...,1:],q[...,1:])],-1)
cj=np.array([1,-1,-1,-1.])
def rot(q):
    a,b,c,d=q; return np.array([[1-2*(c*c+d*d),2*(b*c-a*d),2*(b*d+a*c)],[2*(b*c+a*d),1-2*(b*b+d*d),2*(c*d-a*b)],[2*(b*d-a*c),2*(c*d+a*b),1-2*(b*b+c*c)]])
def trialS(V,links,plaq,reps):
    nu=de=0; low=9
    for _ in range(reps):
        U=rng.normal(size=(len(links),4)); U/=np.linalg.norm(U,axis=1)[:,None]; D=np.zeros((3*len(links),3*V)); M=D.copy()
        for l,(x,y) in enumerate(links):
            R=rot(U[l]); D[3*l:3*l+3,3*x:3*x+3]+=np.eye(3); D[3*l:3*l+3,3*y:3*y+3]-=R; M[3*l:3*l+3,3*x:3*x+3]+=np.eye(3)/2; M[3*l:3*l+3,3*y:3*y+3]+=R/2
        e,W=np.linalg.eigh(D.T@D); W=W[:,e>1e-9]/np.sqrt(e[e>1e-9])
        for p in plaq:
            q=np.array([1.,0,0,0]); ys=[]
            for l,s in p:
                if s>0: ys.append((l,rot(q))); q=mul(q,U[l])
                else: q=mul(q,U[l]*cj); ys.append((l,-rot(q)))
            for l,Y in ys: X=-.5*Y.T@q[1:]; K=(M[3*l:3*l+3]@W); K=K@K.T; nu+=np.trace(K)*X@X-X@K@X; de+=X@X
    return nu/de
def row(n):
    s=lambda i,k:2*i+k; L=[(s(i,0),s(i+1,0)) for i in range(n)]+[(s(i,1),s(i+1,1)) for i in range(n)]+[(s(i,0),s(i,1)) for i in range(n+1)]; i=n//2
    return 2*n+2,L,[[(i,1),(2*n+i+1,1),(n+i,-1),(2*n+i,-1)]]
def torus(N,d):
    from itertools import product; idx=lambda p: sum((c%N)*N**k for k,c in enumerate(p)); S=list(product(range(N),repeat=d)); L=[];lid={}
    for p in S:
        for m in range(d): r=list(p); r[m]+=1; lid[idx(p),m]=len(L); L.append((idx(p),idx(r)))
    pl=[]
    for p in S[::max(1,len(S)//12)]: a,b=0,1; pa=list(p);pa[a]+=1;pb=list(p);pb[b]+=1; pl.append([(lid[idx(p),a],1),(lid[idx(pa),b],1),(lid[idx(pb),a],-1),(lid[idx(p),b],-1)])
    return N**d,L,pl
r=[(n,.5+trialS(*row(n),reps)+1/3) for n,reps in ((1,300),(2,3000),(3,3000),(5,2000),(9,1200),(15,500))]; print('   row of n plaquettes, middle one:',' '.join(f'{a}:{b:.3f}' for a,b in r))
r3=[(N,.5+trialS(*torus(N,3),reps)+1/3) for N,reps in ((3,25),(5,5))]; print('   3D torus N^3:',' '.join(f'{a}:{b:.3f}' for a,b in r3),'; true gap 3, no-weight lower bound 0.7')
say('1 one plaquette gives 3 (sampling error)',abs(r[0][1]-3)<.03); say('1 the 3D value respects the bound 1.172',.7<r3[-1][1]<1.172)
print('--- 2. Euclidean Wilson measure: constants of Theorem 5')
mth=lambda t: np.sin(t)/np.tan((np.pi-t)/4); T=np.linspace(1e-6,np.pi-1e-6,400001)
def lam_min(t):                                       # direct: least eigenvalue of -4 Hess_{(1/2)tr U_p} ... in the 12 link directions
    n=np.array([0,0,1.]); H=np.cos(t)*np.kron(np.ones((4,4)),np.eye(3)); C=np.array([[0,-1,0],[1,0,0],[0,0,0.]])
    for i in range(4):
        for j in range(4):
            if i!=j: H[3*i:3*i+3,3*j:3*j+3]+=(1 if i<j else -1)*np.sin(t)*(-C)
    return np.linalg.eigvalsh(H)[0]
say('2 plaquette eigenvalue formula',max(abs(lam_min(t)+max(mth(t),0)) for t in np.linspace(.05,3.1,40))<1e-9)
a=(3+2*np.sqrt(2))/ (8+4*np.sqrt(2))*1.0; a=1/(16*np.sin(np.pi/8)**2); cs=(mth(T)/4+a*np.cos(T)).max(); say('2 c_* = (1+sqrt 2)/4',abs(cs-(1+np.sqrt(2))/4)<1e-9,f'a={a:.5f} c_*={cs:.6f} (without weights 1)')
av=quad(lambda t:2/np.pi*np.sin(t)**2*mth(t)/4,0,np.pi)[0]; print(f'   best possible leading constant with one weight function per plaquette: {av:.4f}')
for d in (3,4):
    P=2*(d-1); al=a/6; R=.5+1/(2*d-1); nb=3*P; q2=(P*P+nb)*al**2+al/2*nb*(P-1)**2/4 if (P-1)/2<1 else (P*P+nb)*al**2+al/2*nb*(P-2); f=lambda b:R-P*cs*b-q2*b*b
    b0=(-P*cs+np.sqrt((P*cs)**2+4*q2*R))/(2*q2); print(f'   d={d}: ranges in b=4/g^2: Ricci only {.5/P:.4f}, with S {R/P:.4f}, with S and weights {b0:.4f}; quadratic coefficient {q2:.4f}')
print('--- 3. double well, V = -lam sum (tr U_p)^2, g^2 = 1, one plaquette: (W) against the gap')
g=load(1); th=(np.arange(4000)+.5)*np.pi/4000; hh=np.pi/4000
from scipy.linalg import eigh_tridiagonal
for lam in (0,1,2,3):
    V=-lam*4*np.cos(th)**2; dg=.5*(2/hh**2-1)+V; dg[0]+=.5/hh**2; dg[-1]+=.5/hh**2; w,v=eigh_tridiagonal(dg,np.full(3999,-.5/hh**2),select='i',select_range=(0,1)); G1=2*(w[1]-w[0]); f=v[:,1]/v[:,0]; ww=np.abs(np.gradient(f,hh)); W_=-2*np.log(np.abs(v[:,0])); u=np.log(ww); D=lambda y:np.gradient(y,hh)
    q=slice(400,3600); val=(D(D(W_))-D(D(u))+D(W_)*D(u)-D(u)**2)[q]; print(f'   lam={lam}: gap of L {G1:.5f}; (W) with w = |d(psi_1/psi_0)|: {val.min():.5f}..{val.max():.5f}'); 
    if lam==3: say('3 the double well shows its small gap',abs(val.max()-G1)<2e-2 and G1<.2); wrong=(D(D(W_))+D(D(u))-D(W_)*D(u)+D(u)**2)[q]; say('PLANTED wrong sign of the weight term is rejected',wrong.min()<-1 ,f'{wrong.min():.2f}'); say('PLANTED constant weight is rejected',D(D(W_))[q].min()<-1,f'{D(D(W_))[q].min():.2f}')
print('--- 4. U(1), one plaquette: best mu is 0 at every coupling')
for x in (0.,.5,2.,8.):
    N=1200; t=np.arange(N)*2*np.pi/N; e=2*np.pi/N; H=np.diag(np.full(N,2/e**2)-2*x*np.cos(t)); H-=np.diag(np.ones(N-1),1)/e**2+np.diag(np.ones(N-1),-1)/e**2; H[0,-1]=H[-1,0]=-1/e**2
    w,v=np.linalg.eigh(H); F=-2*np.log(np.abs(v[:,0])); d2=(np.roll(F,-1)-2*F+np.roll(F,1))/e**2; mu=np.linalg.eigvalsh(H-w[0]*np.eye(N)+np.diag(d2))[0]; print(f'   x={x}: gap {w[1]-w[0]:.4f}, best mu {mu:.1e}'); say(f'4 U(1) x={x}',abs(mu)<5e-3 and w[1]-w[0]>.2)
print('RESULT','OK' if not bad else 'FAILED '+str(bad))
