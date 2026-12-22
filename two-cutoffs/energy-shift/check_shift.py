"""Checks for SHIFT.md. Floating point, one program, not a proof.
T1 two-dimensional Ising strips: Theorem 1, Lemma 2, two phases against one phase, planted wrong exponent.
T2 quantum Ising chain: Theorem 3 (square roots of the levels), near and away from a first-order point, planted variants.
T3 four-dimensional free field: high-derivative and mass perturbations, planted exponents.
T4 rotors: exponential moments from a Poincare inequality, planted power.
T5 frozen two-phase model in four dimensions: exponent 3/2, planted additive bound."""
import numpy as np, itertools, sys, time
import scipy.sparse as sp, scipy.sparse.linalg as sla
from scipy.optimize import brentq
t0=time.time(); ok=True
def rep(name,cond,msg):
    global ok; ok&=bool(cond); print(('PASS ' if cond else 'FAIL ')+name+': '+msg,flush=True)

# ---------- T1
def strip(J,h,w):
    s=1-2*((np.arange(2**w)[:,None]>>np.arange(w))&1).astype(float)
    m=s.sum(1); inrow=J*(s*np.roll(s,1,1)).sum(1) if w>2 else J*2*s[:,0]*s[:,1]
    A=np.exp(J*(s@s.T)+.5*(inrow[:,None]+inrow[None,:])+.5*h*(m[:,None]+m[None,:]))
    e,U=np.linalg.eigh(A); return e,(U*U*m[:,None]).sum(0)
def box(J,h,T,w,cache={}):
    k=(J,h,w)
    if k not in cache: cache[k]=strip(J,h,w)
    e,mi=cache[k]; l0=e.max(); x=(e/l0)**T
    Z=x.sum(); t=lambda n:((e/l0)**n).sum()-1
    return T*np.log(l0)+np.log(Z), (x*mi).sum()/Z/w, t      # log Z, mean spin, excitation sum
def four(J,dl,M):
    r={}
    for h in (0.,dl):
        a=box(J,h,M,M); b=box(J,h,2*M,2*M); r[h]=(4*a[0]-b[0],a,b)
    DN,DK=r[0.][0],r[dl][0]                 # depth N: field 0; depth K: field dl; -W=-dl*sum(spin)
    LM=r[0.][1][0]-r[dl][1][0]; oM,o2=r[dl][1][1],r[dl][2][1]
    E=LM+dl*M*M*oM
    F=4*dl*M*M*(o2-oM)
    tt=[box(J,dl,M,M)[2],box(J,dl,2*M,2*M)[2]]
    lem=2*(tt[0](M-1)+tt[0](2*M-1))+2*(tt[1](M-1)+tt[1](2*M-1))
    return DN,DK,E,F,abs(o2-oM),lem
viol=0;n=0;lv=0
for J in (.2,.3,.44,.6,.8):
    for M in (2,3,4,5):
        for dl in (.003,.01,.03,.1,.3):
            DN,DK,E,F,df,lem=four(J,dl,M); n+=1
            viol+= DN>DK+F+4*E+1e-9 or E<-1e-10; lv+= df>lem+1e-10
rep('T1a',viol==0,f'Theorem 1 on {n} cases, violations {viol}')
rep('T1b',lv==0,f'Lemma 2 (finite-size change of a bounded density), violations {lv}')
rows=[]
for J,tag in ((.2,'one phase'),(.8,'two phases')):
    q=[]
    for M in (3,4,5):
        dl=1.5/M**2; DN,DK,E,F,df,lem=four(J,dl,M); q.append((M,DN,DK,E,E/(dl*dl*M*M)))
    rows.append(q); print('  ',tag,'M,D_N,D_K,E,E/(dl^2 M^2):',[tuple(round(float(v),4) for v in r) for r in q])
v=np.tanh(.2); chi=sum(c*v**k for k,c in enumerate((1,4,12,36,100,276,740,1972,5172,13492,34876)))   # high-temperature series, plane, zero field
top=[max(x[4] for x in r) for r in rows]
rep('T1c planted',top[0]<=chi/2*1.01 and top[1]>2*chi/2,f'E <= (chi/2) dl^2 M^2, chi/2={chi/2:.3f} from the series: largest value {top[0]:.3f} in one phase (holds), {top[1]:.3f} with two phases and growing like M^2 (must fail)')

# ---------- T2
def chain(L,g):
    I=sp.identity(2,format='csr');X=sp.csr_matrix([[0,1.],[1,0]]);Zz=sp.csr_matrix([[1.,0],[0,-1]])
    def op(d):
        M=sp.identity(1,format='csr')
        for i in range(L): M=sp.kron(M,d.get(i,I),format='csr')
        return M
    H=sum(-op({i:Zz,(i+1)%L:Zz})-g*op({i:X}) for i in range(L)); V1=sum(op({i:Zz}) for i in range(L))
    V2=sum(op({i:X,(i+1)%L:X}) for i in range(L)); return H.toarray(),V1.toarray(),V2.toarray()
worst=0;pl=0;pl2=0;cnt=0;info=[]
for L in (6,8):
    for g in (.4,.8,1.,1.5,3.):
        H,V1,V2=chain(L,g)
        for nm,V in (('z',V1),('xx',V2)):
            dl=.02; ell=.2; c=0; base=np.linspace(0,dl,41); mus=np.r_[np.geomspace(1e-5,ell,40)]
            gs=lambda l:np.linalg.eigh(H-l*V)
            Eo=lambda l:np.linalg.eigvalsh(H-l*V)[0]
            for l in (base if L==6 else base[::10]):
                e,U=gs(l); s0=U[:,0]@V@U[:,0]
                # second-order limit mu->0, exact, plus finite mu of both signs
                w=(U.T@(V@U[:,0]))[1:]; dd=e[1:]-e[0]; c=max(c,(w*w/np.maximum(dd,1e-13)).sum()/L)
                for mu in (mus[::4] if L==6 else mus[::13]):
                    for sg in (1,-1): c=max(c,(e[0]-sg*mu*s0-Eo(l+sg*mu))/(mu*mu*L)) if mu>1e-4 else c
            e0=np.linalg.eigvalsh(H);e1=np.linalg.eigvalsh(H-dl*V); d0=np.sqrt(np.maximum(e0-e0[0],0))[1:];d1=np.sqrt(np.maximum(e1-e1[0],0))[1:]
            be=dl*np.sqrt(c*L); lhs=np.maximum(np.exp(-dl/ell)*d1-d0,np.exp(-dl/ell)*d0-d1); worst=max(worst,(lhs/be).max()); cnt+=len(d0)
            shift=np.abs(d0**2-d1**2); pl=max(pl,(shift[0]/(dl*d0[0]**2))); pl2=max(pl2,((shift-dl*dl*c*L)/be**2).max())
            if L==8: info.append((g,nm,round(float(c),3),round(float(d1[0]**2),4),round(float(d0[0]**2),4)))
rep('T2a',worst<=1+1e-9,f'Theorem 3 on {cnt} levels, largest (shift of root)/(dl sqrt(c Vol)) = {worst:.3f}')
rep('T2b planted',pl>1e3 and pl2>1,f'"shift of the gap <= C dl Delta(0)" would need C={pl:.1e}; "shift <= 2 c dl^2 Vol" (no root of Delta) is exceeded by the factor {pl2:.1f}')
print('   L=8: (g, V, c, gap at dl, gap at 0)',[i for i in info if i[1]=='z'])

# ---------- T3
def modes(M):
    k=2*np.pi*np.arange(M)/M; p=np.round(2-2*np.cos(k),12); u,c=np.unique(p,return_counts=True)
    a=(u[:,None]+u[None,:]).ravel(); ca=(c[:,None]*c[None,:]).ravel()
    ua,inv=np.unique(np.round(a,10),return_inverse=True); cc=np.bincount(inv,ca)
    return (ua[:,None]+ua[None,:]).ravel(),(cc[:,None]*cc[None,:]).ravel()
md={M:modes(M) for M in (4,6,8,12,16,24,32,64,128)}
def quart(M):                       # p=sum p_mu and q=sum p_mu^2 (breaks rotations, does not vanish on shell)
    p=2-2*np.cos(2*np.pi*np.arange(M//2+1)/M); c=np.full(M//2+1,2.); c[0]=c[-1]=1
    P=[p.reshape([-1 if i==j else 1 for i in range(4)]) for j in range(4)]; C=[c.reshape(x.shape) for x in P]
    return sum(P),sum(x*x for x in P),C[0]*C[1]*C[2]*C[3]
def DQ(dl,M,on):
    v=[]
    for R in (M,2*M):
        p,q,c=quart(R); g=p>1e-9; v.append(-.5*(c[g]*np.log1p(dl*(q if on else p*p)[g]/p[g])).sum())
    return 16*v[0]-v[1]
Ms=(6,8,12,16,24); a=[DQ(1/M**2.,M,True) for M in Ms]; z=[DQ(1/M**2.,M,False) for M in Ms]
sl=np.diff(np.log(np.abs(a)))/np.diff(np.log(Ms))
rep('T3a',abs(sl[-1]+4)<.2,f'massless field, a^2=1/M^2, term sum_mu (d_mu^2 phi)^2: change of D ~ M^p, local p = {np.round(sl,2)} (a^2/M^2 predicts -4)')
rep('T3a planted',sl[-1]<0,f'the volume law M^4 a^2 (p=+2) is excluded: no volume factor for free fields. The term (Lap phi)^2 vanishes on shell: change only {abs(z[-1]):.0e} at M=24')
# mass term dl phi^2/2 on a massless field: D at depth K with zero mode kept; length in dl
def Dm(m2,M):
    v=[]
    for R in (M,2*M):
        p,c=md[R]; v.append(-.5*(c*np.log(p+m2)).sum())
    return 16*v[0]-v[1]
Mb=(8,16,32,64); lc=[brentq(lambda l:Dm(np.exp(l),M)-.05,np.log(1e-4),np.log(60.)) for M in Mb]
sl=np.diff(lc)/np.log(2); s=sl[-1]
rep('T3b',abs(s+2)<.05,f'massless field plus dl phi^2/2: D_K=0.05 at dl ~ M^s, local s = {np.round(sl,3)}, so X=dl^(-1/2) (value 2), while D_N at dl=1e-9 is {Dm(1e-9,8):.1f}')
rep('T3b planted',abs(s+4)>1,'X=dl^(-1/4) (value 3/2) is excluded here')

# ---------- T4
def rot(N,n,beta,h):
    th=2*np.pi*np.arange(n)/n; G=np.meshgrid(*[th]*N,indexing='ij')
    S=sum(beta*np.cos(G[i]-G[(i+1)%N]) for i in range(N if N>2 else 1))+sum(h*np.cos(g) for g in G)
    w=np.exp(S-S.max()).ravel(); w/=w.sum(); idx=np.arange(n**N).reshape([n]*N); d=th[1]
    W=0; Lp=sp.csr_matrix((n**N,n**N))
    for ax in range(N):
        j=np.roll(idx,-1,ax).ravel(); i=idx.ravel(); q=np.sqrt(w[i]*w[j])/d**2   # Dirichlet form sum q (f_i-f_j)^2
        Lp=Lp+sp.coo_matrix((np.r_[q,q,-q,-q],(np.r_[i,j,i,j],np.r_[i,j,j,i])),shape=(n**N,)*2).tocsr()
    D=sp.diags(1/np.sqrt(w)); A=(D@Lp@D).tocsr()
    # lowest non-zero eigenvalue, by dense or shift-invert
    e=np.linalg.eigvalsh(A.toarray())[1] if n**N<2600 else np.sort(sla.eigsh(A,k=3,sigma=-1e-3,which='LM')[0])[1]
    O=sum(np.cos(g) for g in G).ravel(); return w,O,e
mx=0;cn=0;pw=0
for N,n in ((1,200),(2,48),(3,16)):
    for beta in (.5,2.):
        for h in (0.,.5):
            w,O,rho=rot(N,n,beta,h); O=O-w@O; b2=N
            for dl in np.sqrt(rho/b2)*np.array([.03,.1,.3,1.]):
                Ea=np.log(w@np.exp(dl*O)); mx=max(mx,Ea/(2*dl*dl*b2/(3*rho))); cn+=1
            r=[np.log(w@np.exp(d*O))/d**3 for d in (1e-3,1e-2)]; pw=max(pw,r[0]/r[1])
rep('T4',mx<=1,f'E <= (2/3) dl^2 b^2/rho on {cn} cases, largest ratio {mx:.3f}')
rep('T4 planted',pw>5,f'E <= C dl^3: ratio grows by {pw:.1f} when dl falls by 10')

# ---------- T5
f=lambda dl,M:16*np.log1p(np.exp(-2*dl*M**4))-np.log1p(np.exp(-32*dl*M**4))
d=np.array([1e-4,1e-6,1e-8,1e-10]); Mc=np.array([brentq(lambda M:f(q,M)-2**-14,1e-3*q**-.25,20*q**-.25) for q in d])
s=-np.polyfit(np.log(d),np.log(Mc),1)[0]
rep('T5',abs(s-.25)<1e-6 and abs(f(0,1)-15*np.log(2))<1e-12,f'frozen model: D_K reaches 2^-14 at M=dl^-{s:.4f} (value 1+2*{s:.4f}={1+2*s:.3f}); D_N=15 log 2 at field 0')
q=[(f(0,1)-f(x,m)-2*f(x,m))/(m**4*x*x) for x,m in zip(d,Mc)]
rep('T5 planted',q[-1]/q[0]>1e4,f'"D_N <= 3 D_K + C M^4 dl^2" needs C growing from {q[0]:.1e} to {q[-1]:.1e}')
print('RESULT',('OK' if ok else 'NOT OK'),f'time {time.time()-t0:.0f}s')
