# Semidefinite program behind Lemma B of STAGE2.md (needs cvxpy with Clarabel).
import numpy as np, itertools, json, sys, time, cvxpy as cp
d=4;n=8
E=[(i,j) for i in range(n) for j in range(i+1,n) if i//2!=j//2]
L=[(i,j) for i in range(n) for j in range(n) if i//2!=j//2];lid={l:8+k for k,l in enumerate(L)};N=56
P3=[(i,j,k) for i in range(n) for j in range(n) for k in range(j+1,n) if i//2 not in(j//2,k//2) and j//2!=k//2]
grp=[]
for p in itertools.permutations(range(d)):
    for f in itertools.product((0,1),repeat=d):
        g=[2*p[i//2]+((i%2)^f[i//2]) for i in range(n)];grp.append(g+[lid[g[i],g[j]] for (i,j) in L])
grp=np.array(grp)
# orbitals
orb=-np.ones((N,N),int);no=0
for a in range(N):
    for b in range(a,N):
        if orb[a,b]<0:
            orb[grp[:,a],grp[:,b]]=no;orb[grp[:,b],grp[:,a]]=no;no+=1
def loc4(i,j):return [i,j,lid[i,j],lid[j,i]]          # y,y',Y,Y'
def loc3(i,j,k):return [lid[i,j],lid[i,k]]
D4=np.array([1,-1,1,-1.]);A4=np.outer(D4,D4)
# v.B = 2 v.[(y-y')x(Y+Y') + y x y' + Y x Y'] = sum K_ab v.(z_a x z_b), K antisymmetric
K4=np.zeros((4,4))
for a,b,c in ((0,2,1),(0,3,1),(1,2,-1),(1,3,-1),(0,1,1),(2,3,1)):K4[a,b]+=c;K4[b,a]-=c
A3=np.array([[1,-1],[-1,1.]]);K3=np.array([[0,1.],[-1,0]])
Q0=np.zeros((N,N))
for (i,j) in E:
    ix=loc4(i,j);Q0[np.ix_(ix,ix)]+=A4
for t in P3:
    ix=loc3(*t);Q0[np.ix_(ix,ix)]+=.5*A3
# horizontal basis (integer): y_i - y_7 ; Y_ij - Y_i,last
H=[]
for i in range(7):
    r=np.zeros(N);r[i]=1;r[7]=-1;H.append(r)
for i in range(n):
    js=[j for j in range(n) if j//2!=i//2]
    for j in js[:-1]:
        r=np.zeros(N);r[lid[i,j]]=1;r[lid[i,js[-1]]]=-1;H.append(r)
H=np.array(H)
PY=np.diag(np.r_[np.zeros(8),np.ones(48)])
def solve(h,sig=None,verbose=False,bound=200):
    # loss_p(s) <= s M + T_p for 0<=s<=sig (sig None: all s<=2, exact arc)
    m=cp.Variable(no);basis=[(orb==o).astype(float) for o in range(no)]
    M=sum(m[o]*basis[o] for o in range(no));k=cp.Variable();ST=0;cons=[];var=[]
    for K,A,insts,w in ((K4,A4,[loc4(*e) for e in E],1.),(K3,A3,[loc3(*t) for t in P3],.5)):
        q=len(K);T=cp.Variable((q,q),symmetric=True);G=cp.Variable((q,q),symmetric=True);Y=cp.Variable((q,q),symmetric=True);var.append((T,G,Y))
        sg=0 if sig is None else sig
        if sig is None: cons.append(Y==0)
        else: cons.append(Y>>0)
        for r,ix in enumerate(insts):
            S=np.zeros((N,q));S[ix,range(q)]=1;ST=ST+w*(S@T@S.T)
            if r==0:
                X=(K+G)
                # t=tan(theta/2), s=2t^2/(1+t^2): (1+t^2)(sM'+T)-2t(2K) = T + t^2(2M'+T) -4tK ; range s<=sig <=> t^2<=sig/(2-sig)=:u ; subtract (u-t^2)Y
                u=0 if sig is None else sig/(2-sig)
                R=cp.bmat([[T-u*Y,X@S.T],[S@X.T,2*(M-S@A@S.T)+S@(T+Y)@S.T]]);cons.append((R+R.T)/2>>0)
    QQ,_=np.linalg.qr(H.T);Z=QQ.T@(Q0-h*M-ST-k*PY-0.01*(np.eye(N)-PY))@QQ;cons+=[(Z+Z.T)/2>>0,cp.abs(m)<=bound]
    pr=cp.Problem(cp.Maximize(k),cons);pr.solve(solver='CLARABEL',verbose=verbose)
    return 2*k.value,dict(h=h,sig=sig,k=k.value,m=m.value,T=[v[0].value for v in var],G=[v[1].value for v in var],Y=[v[2].value for v in var],st=pr.status)
if __name__=='__main__':
    # Proposes the matrices of Lemma B (floating point, about 40 s per value); coupling_certificate.py proves them.
    rd=lambda a:(np.round(np.asarray(a)*2**24).astype(int)).tolist();P4=np.eye(4)[[1,0,3,2]];P2=np.eye(2)[[1,0]];out={};d=2e-4
    for h in (0.22,0.5,0.1):
        c,s=solve(h);print('h=%.2f 2 kappa=%.4f'%(h,c),s['st'],flush=True);T4,T3=s['T'];G4,G3=s['G'];f=lambda a:rd((a+a.T)/2)
        out[str(h)]=dict(m=rd(s['m']),T4=f((T4+P4@T4@P4)/2+d*np.eye(4)),G4=f((G4-P4@G4@P4)/2),T3=f((T3+P2@T3@P2)/2+d*np.eye(2)),G3=f((G3-P2@G3@P2)/2))
    if '--write' in sys.argv: json.dump(dict(unit='2^-24',sol=out),open('lmi_solution.json','w'))
