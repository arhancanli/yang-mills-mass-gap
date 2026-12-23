# Ring of 4 vectors on S^3 (= SU(2) rotors), weight exp(beta sum s_i.s_{i+1}). P(2)=2 log Z(2)-log Z(4).
# Moments of Gram monomials (6 variables), Schwinger-Dyson equations, positivity (invariant and vector blocks, reflections in sites and in bonds).
# mode t: one SDP for the whole interval [0,beta]: y_{m,j}=int_0^1 t^j <x^m>_{t beta} dt.
import numpy as np, itertools, sys, time, scipy.sparse as sp, clarabel
from collections import defaultdict
from scipy.special import iv
prs=[(0,1),(1,2),(2,3),(0,3),(0,2),(1,3)]; ix={}
for i,(a,b) in enumerate(prs): ix[a,b]=ix[b,a]=i
perms=[]
for r in range(4):
    for s in (1,-1): perms.append([ix[(s*a+r)%4,(s*b+r)%4] for a,b in prs])
def canon(m): return min(tuple(m[p[i]] for i in range(6)) for p in perms)
def mons(vs,d):
    out=[]
    for e in itertools.product(range(d+1),repeat=len(vs)):
        if sum(e)<=d:
            m=[0]*6
            for v,k in zip(vs,e): m[v]+=k
            out.append(tuple(m))
    return sorted(set(out),key=lambda m:(sum(m),m))
add=lambda *ms: tuple(map(sum,zip(*ms)))
def e(i,j):
    m=[0]*6
    if i!=j: m[ix[i,j]]=1
    return tuple(m)
def solve(beta,D,Dt,which,verbose=False):
    t0=time.time(); var={}
    def V(m,j):
        k=(canon(m),j)
        if k not in var: var[k]=len(var)
        return var[k]
    eqs=[];desc=[];Z0=(0,)*6; J=max(Dt,1)
    for j in range(Dt+1): eqs.append(({V(Z0,j):1.0},1.0/(j+1)));desc.append(('n',j))
    seen=set()
    for m in mons(range(6),D-2):
        for j in (1,2,3):
            for tj in range(0,max(Dt,1)):
                r=defaultdict(float)
                g=lambda k: [(e(j,k),1.0),(add(e(0,j),e(0,k)),-1.0)]
                for k in (1,2,3):
                    v=ix[0,k]
                    if m[v]:
                        mm=list(m);mm[v]-=1
                        for q,c in g(k): r[V(add(mm,q),tj)]+=c*m[v]
                    if k!=2:
                        for q,c in g(k): r[V(add(m,q),tj+1 if Dt else 0)]+=beta*c
                r[V(add(m,e(0,j)),tj)]-=3
                r={a:b for a,b in r.items() if abs(b)>1e-14}
                key=tuple(sorted(r.items()))
                if r and key not in seen: seen.add(key);eqs.append((r,0.0));desc.append(('sd',m,j,tj))
    # positive blocks: lists of rows (functions), entry -> dict var:coef
    blocks=[];lab=[]
    def block(rows,inner): blocks.append([[inner(p,q) for q in rows[:i+1]] for i,p in enumerate(rows)]);lab.append(rows)
    tl=[(lambda a,b:[(a+b,1.0)],Dt//2)] if Dt else [(lambda a,b:[(0,1.0)],0)]
    if Dt>=2: tl.append((lambda a,b:[(a+b+1,1.0),(a+b+2,-1.0)],Dt//2-1))
    def refl(m,mp):
        o=[0]*6
        for i,(a,b) in enumerate(prs): o[ix[mp[a],mp[b]]]+=m[i]
        return tuple(o)
    for tf,td in tl:
        T=range(td+1)
        block([(m,a) for m in mons(range(6),D//2) for a in T],lambda p,q:{(add(p[0],q[0]),t):c for t,c in tf(p[1],q[1])})
        block([(m,s,a) for m in mons(range(6),(D-1)//2) for s in range(4) for a in T],lambda p,q:{(add(p[0],q[0],e(p[1],q[1])),t):c for t,c in tf(p[2],q[2])})
        for mp,vs,ss in (([0,3,2,1],[ix[0,1],ix[1,2],ix[0,2]],(0,1,2)),([1,0,3,2],[ix[0,3]],(0,3))):
            block([(m,a) for m in mons(vs,D//2) for a in T],lambda p,q:{(add(p[0],refl(q[0],mp)),t):c for t,c in tf(p[1],q[1])})
            block([(m,s,a) for m in mons(vs,(D-1)//2) for s in ss for a in T],lambda p,q:{(add(p[0],refl(q[0],mp),e(p[1],mp[q[1]])),t):c for t,c in tf(p[2],q[2])})
    r_,c_,v_,b=[],[],[],[]
    for n,(r,rhs) in enumerate(eqs):
        for a,x in r.items(): r_.append(n);c_.append(a);v_.append(x)
        b.append(rhs)
    n=len(eqs); cones=[clarabel.ZeroConeT(n)]
    for B in blocks:
        N=len(B)
        for j in range(N):
            for i in range(j+1):       # upper triangle, column by column
                for (m,t),x in B[j][i].items():
                    r_.append(n);c_.append(V(m,t));v_.append(-x*(1 if i==j else 2**.5))
                b.append(0.0);n+=1
        cones.append(clarabel.PSDTriangleConeT(N))
    nv=len(var); A=sp.csc_matrix((v_,(r_,c_)),shape=(n,nv)); q=np.zeros(nv); q[V(e(0,1),0)]=which
    s=clarabel.DefaultSettings();s.verbose=verbose;s.time_limit=400.;s.max_threads=3
    sol=clarabel.DefaultSolver(sp.csc_matrix((nv,nv)),q,A,np.array(b),cones,s).solve()
    z=np.array(sol.z); bb=np.array(b)
    # a posteriori bound from z alone: project z on the cones, residual times |moment|<=1
    zz=z.copy();k=len(eqs)
    for B in blocks:
        N=len(B);M=np.zeros((N,N));p=0
        for j in range(N):
            for i in range(j+1): M[i,j]=M[j,i]=z[k+p]/(1 if i==j else 2**.5);p+=1
        w,U=np.linalg.eigh(M);M=(U*np.maximum(w,0))@U.T;p=0
        for j in range(N):
            for i in range(j+1): zz[k+p]=M[i,j]*(1 if i==j else 2**.5);p+=1
        k+=p
    global LAST; LAST=dict(desc=desc,z=[float(x) for x in zz],lab=lab,beta=beta,D=D,Dt=Dt)
    res=q+A.T@zz; bound=-bb@zz-np.abs(res).sum()      # min q.y >= bound since |y|<=1
    return bound,str(sol.status),nv,len(eqs),[len(B) for B in blocks],time.time()-t0,sol.obj_val
def logZ(n,b): return np.log(sum((l+1)**2*(2*iv(l+1,b)/b)**n for l in range(40)))
def E4(b): h=1e-4;return (logZ(4,b+h)-logZ(4,b-h))/(8*h)
if __name__=='__main__':
    for a in sys.argv[1:]:
        beta,D,Dt=a.split(':');beta=float(beta);D=int(D);Dt=int(Dt)
        lo=solve(beta,D,Dt,1.0)
        if Dt==0:
            hi=solve(beta,D,Dt,-1.0); print('beta=%g D=%d : <s.s> in [%.8f, %.8f] exact %.8f'%(beta,D,lo[0],-hi[0],E4(beta)),lo[1:6],flush=True)
        else:
            P=2*logZ(2,beta)-logZ(4,beta); U=2*logZ(2,beta)-4*beta*lo[0]
            print('beta=%g D=%d Dt=%d ONE SDP for [0,beta]: P <= %.8f exact %.8f excess %.2e'%(beta,D,Dt,U,P,U-P),lo[1:6],flush=True)
