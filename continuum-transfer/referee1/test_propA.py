"""Referee test of Proposition A, written from scratch (check_inequalities.py not opened).
Exact partition functions of models with positive transfer operators in EVERY direction:
 M1  4D free massive scalar, any sides (Gaussian integral, momentum product);  c = number of copies
 M2  direct sum of two such scalars with different mass and bulk energy (two phases: sign of kappa varies)
 M3  4D scalar gauged by a flat Z2 connection (projected sum over twisted sectors): gapped, topological order
 M4  3D Ising, sides 1..4, exact transfer matrices (slices up to 4x4);  M5  3D Z2 lattice gauge theory via its
     sector traces, checked against brute force on 2x2x2 and 2x2x3.   3D versions of the constants are derived
     by the same proof: C0 -> 2.6*(4+2*9+81)=267.8, 27*64 -> 9*16=144.
"""
import numpy as np, itertools, math, time
from functools import lru_cache
t0=time.time()
rat={}            # largest observed value/bound ratios
viol=[]           # violations of the claimed statements
plant={'exchange 2->1':0.,'telescoping 4->3':0.,'(2.1) 3Q->1.5Q':0.,'(i) C0->0.1':0.,'(iii) 1728->1.2':0.}
idn={'exchange':0.,'telescoping':0.,'axis symmetry':0.}
def rec(k,val,bound,tol=1e-9):
    r=val/bound if bound>0 else (0 if val<=tol else np.inf)
    rat[k]=max(rat.get(k,-9),r)
    if val>bound*(1+1e-7)+tol: viol.append((k,val,bound))

# ---------- model layer: each model gives lz(n;w) = log Tr T_w^n and top(w) = log lambda_1(w)
class Scalar:
    def __init__(s,m2,c=1,f=0.,tw=None): s.m2,s.c,s.f,s.tw=m2,c,f,tw; s.cache={}
    def modes(s,w,tw=None):
        key=(tuple(w),tw)
        if key not in s.cache:
            tw_=tw or (0,)*len(w)
            g=np.zeros((1,))
            for a,e in zip(w,tw_):
                k=2*np.pi*(np.arange(a)+0.5*e)/a; g=np.add.outer(g,4*np.sin(k/2)**2).ravel()
            s.cache[key]=2*np.arcsinh(np.sqrt((s.m2+g))/2)
        return s.cache[key]
    def top(s,w): return -s.c*0.5*math.fsum(s.modes(w))-s.f*np.prod(w)
    def S(s,n,w):
        om=s.modes(w); return math.expm1(-s.c*math.fsum(np.log1p(-np.exp(-n*om))))
    def lz(s,n,w): return n*s.top(w)+math.log1p(s.S(n,w))
class Mix:      # direct sum: T = T1 (+) T2, positive in each direction
    def __init__(s,A,B): s.A,s.B=A,B
    def top(s,w): return max(s.A.top(w),s.B.top(w))
    def S(s,n,w):
        t=s.top(w); 
        parts=[]
        for M in (s.A,s.B): parts.append((math.exp(n*(M.top(w)-t)),M.S(n,w)))
        big=max(p[0] for p in parts); i=[p[0] for p in parts].index(big)
        return parts[i][1]+parts[1-i][0]*(1+parts[1-i][1])
    def lz(s,n,w): return n*s.top(w)+math.log1p(s.S(n,w))
class Gauged:   # sectors: spatial twists eps, projected on even fields (1+P)/2
    def __init__(s,m2): s.b=Scalar(m2)
    def top(s,w): return s.b.top(w)
    def S(s,n,w):
        t=s.top(w); tot=0.
        for eps in itertools.product((0,1),repeat=len(w)):
            om=s.b.modes(w,eps); e0=-0.5*math.fsum(om); x=np.exp(-n*om)
            plus=math.expm1(-math.fsum(np.log1p(-x))); minus=math.expm1(-math.fsum(np.log1p(x)))
            sec=math.exp(n*(e0-t))*(1+0.5*(plus+minus))
            tot+= sec-1 if not any(eps) else sec
        return tot
    def lz(s,n,w): return n*s.top(w)+math.log1p(s.S(n,w))

# independent check of the trace formula: Gaussian determinant over the full 4D torus
def lz_det(m2,sides):
    g=np.zeros(1)
    for a in sides: g=np.add.outer(g,4*np.sin(np.pi*np.arange(a)/a)**2).ravel()
    return -0.5*math.fsum(np.log(m2+g))
for sd in [(3,4,5,6),(2,7,4,9),(8,8,8,8)]:
    M=Scalar(0.7)
    for ax in range(4):
        w=sd[:ax]+sd[ax+1:]; idn['axis symmetry']=max(idn['axis symmetry'],abs(M.lz(sd[ax],w)-lz_det(0.7,sd)))

def check(M,L,sides,dim,label,full=True):
    """sides: allowed list of transverse sides for (iii)."""
    k=dim-1
    @lru_cache(None)
    def lz(n,w): return M.lz(n,w)
    def Z(n,w): return lz(n,tuple(sorted(w)))
    def p(n,w): return 2*Z(n,w)-Z(2*n,w)
    def D(n): return 2**dim*Z(n,(n,)*k)-Z(2*n,(2*n,)*k)
    DL=D(L)
    co=[2**(k-j) for j in range(k+1)]             # 8,4,2,1 in 4D
    terms=[p(L,(2*L,)*j+(L,)*(k-j)) for j in range(k+1)]
    scale=max(1,abs(Z(2*L,(2*L,)*k)))
    idn['telescoping']=max(idn['telescoping'],abs(DL-sum(c*t for c,t in zip(co,terms)))/scale)
    bad=co[:]; bad[1]=co[1]-1
    plant['telescoping 4->3']=max(plant['telescoping 4->3'],abs(DL-sum(c*t for c,t in zip(bad,terms)))/scale)
    for t in terms: rec('p>=0 (reversed)',-t,0.0)
    # exchange identity, unequal sides
    for w1 in itertools.combinations_with_replacement((L,2*L),k-1):
        for n,v in ((L,L),(L,2*L)) if full else ((L,L),):
            lhs=p(n,(2*v,)+w1); r=(2*p(n,(v,)+w1),-2*p(v,(n,)+w1),p(v,(2*n,)+w1))
            idn['exchange']=max(idn['exchange'],abs(lhs-sum(r))/scale)
            plant['exchange 2->1']=max(plant['exchange 2->1'],abs(lhs-r[0]-r[1]/2-r[2])/scale)
    # (a),(b),(c)
    for w in itertools.combinations_with_replacement((L,2*L),k):
        S=M.S(L,w); S2=M.S(2*L,w); P=p(L,w)
        rec('(a) S<=e^p-1',S,math.expm1(P)); rec('(b) p<=2S',P,2*S); rec('(c) S(2n)<=S(n)^2',S2,S*S)
    # (2.1) and (i)
    lim=3**k*4 if k==3 else 3**k*4
    e=p(L,(2*L,)*k)
    if e<=1/lim:
        for j in range(k):
            Q=p(L,(4*L,)*j+(2*L,)*(k-j)); P=p(L,(4*L,)*(j+1)+(2*L,)*(k-j-1))
            rec('(2.1) p(4r)<=3Q',P,3*Q); plant['(2.1) 3Q->1.5Q']=max(plant['(2.1) 3Q->1.5Q'],P/(1.5*Q))
        C=2.6*sum(co[j]*9**j for j in range(k+1)); D2=D(2*L)
        rec('(i) D(2r)<=C0 e^2',D2,C*e*e); 
        if e>1e-3: plant['(i) C0->0.1']=max(plant['(i) C0->0.1'],D2/(.1*e*e)); rat['max D(2r)/e^2']=max(rat.get('max D(2r)/e^2',0),D2/e**2)
    # (iii)
    K=3**k*4**k
    if DL<=1/(4*K):
        n=0
        for w in itertools.combinations_with_replacement(sides,k):
            P=p(L,w); n+=1
            rec('(iii) p<=K D',P,K*DL); plant['(iii) 1728->1.2']=max(plant['(iii) 1728->1.2'],P/(1.2*DL))
            rec('(iii) S<=1.157 K D',M.S(L,w),2000/1728*K*DL)
            rat['max p(L;w)/D(L)']=max(rat.get('max p(L;w)/D(L)',0),P/DL)
        cnt[label]=cnt.get(label,0)+n
import sys
PART=sys.argv[1]
cnt={}
for L in ((2,3,4,5) if PART=='4d' else ()):
    sides=range(L,4*L+1)
    for x in (5.,6,7,8,9.5,11,13,13.6,14.3,15,16,17.5):              # target m*L
        om=x/L; m2=4*math.sinh(om/2)**2
        check(Scalar(m2),L,sides,4,'M1 4D scalar')
    for x in (7.,9,11,15,17):
        m2=4*math.sinh(x/L/2)**2; check(Scalar(m2,c=8),L,sides,4,'M1 4D scalar, 8 copies')
        A=Scalar(m2)
        for x2,gap in ((0.8*x,12.),(1.3*x,9.5),(0.6*x,16.),(0.9*x,14.),(1.2*x,11.),(1.,13.),(1.,20.)):     # gap = energy*L of 2nd phase on the L^3 slice
            B=Scalar(4*math.sinh(x2/L/2)**2); w=(L,)*3
            B.f=(gap/L+B.top(w)-A.top(w))/L**3
            for sg in (B,): check(Mix(A,sg),L,sides,4,'M2 4D two phases')
print('4D done %.1fs'%(time.time()-t0))
top_order=[]
for n in ((4,6,8) if PART=='4d' else ()):
    M=Gauged(4*math.sinh(0.75)**2)
    Z=lambda a,w:M.lz(a,w); top_order.append((n,M.S(n,(n,)*3),16*Z(n,(n,)*3)-Z(2*n,(2*n,)*3)))

# ---------- M4/M5: 3D Ising and 3D Z2 gauge, sides 1..4
def orbit_reps(a,b):
    N=a*b; idx=np.arange(N).reshape(a,b); perms=[]
    for i in range(a):
        for j in range(b): perms.append(np.roll(np.roll(idx,i,0),j,1).ravel())
    st=np.arange(2**N); can=st.copy()
    for q in perms:
        im=np.zeros_like(st)
        for i,pq in enumerate(q): im|=((st>>pq)&1)<<i
        can=np.minimum(can,im)
    r,c=np.unique(can,return_counts=True); return r,c
def ising_tr(a,b,beta,tw,nmax):
    """returns Tr T^n and Tr P T^n for n=1..nmax; T = V^(1/2) W V^(1/2), spatial twists tw (only untwisted uses reps)"""
    N=a*b; st=np.arange(2**N); s=1-2*((st[:,None]>>np.arange(N))&1); s=s.reshape(-1,a,b).astype(float)
    sa=np.roll(s,-1,1); sb=np.roll(s,-1,2)
    if tw[0]: sa[:,-1,:]*=-1
    if tw[1]: sb[:,:,-1]*=-1
    V=np.exp(0.5*beta*((s*sa).sum((1,2))+(s*sb).sum((1,2)))-beta*N)
    K1=np.array([[1.,math.exp(-2*beta)],[math.exp(-2*beta),1.]])
    def kron(q):
        M=np.ones((1,1))
        for _ in range(q): M=np.kron(M,K1)
        return M
    q1=N//2; KA,KB=kron(q1),kron(N-q1)
    def W(X):
        c=X.shape[1]; Y=(KA@X.reshape(2**q1,-1)).reshape(2**q1,2**(N-q1),c)
        return np.matmul(KB,Y).reshape(2**N,c)
    # a twisted slice is translation covariant up to a gauge change of spins, which is diagonal +-1 flips: V(gauge) invariant,
    # so the diagonal of T^n is constant on orbits of (translation+flip); to stay safe use all states if N<=9, else random-free
    reps,mult=(orbit_reps(a,b) if not any(tw) else twisted_reps(a,b,tw))
    out=np.zeros((2,nmax+1)); full=2**N-1; h=(nmax+1)//2
    B=max(1,2**22//2**N)
    for c0 in range(0,len(reps),B):
        r=reps[c0:c0+B]; m=mult[c0:c0+B]; X=np.zeros((2**N,len(r))); X[r,np.arange(len(r))]=1
        pw=[X]
        for q in range(h): Y=pw[-1]*V[:,None]; pw.append(W(Y)*V[:,None])
        for n in range(1,nmax+1):
            i=n//2; j=n-i; out[0,n]+=(m*(pw[i]*pw[j]).sum(0)).sum(); out[1,n]+=(m*(pw[i][::-1]*pw[j]).sum(0)).sum()
    return out
def twisted_reps(a,b,tw):
    N=a*b; st=np.arange(2**N); can=st.copy(); idx=np.arange(N).reshape(a,b)
    for i in range(a):
        for j in range(b):
            q=np.roll(np.roll(idx,i,0),j,1); fl=np.zeros((a,b),int)
            if tw[0]: fl[:i,:]^=1
            if tw[1]: fl[:,:j]^=1
            q=q.ravel(); f=fl.ravel(); im=np.zeros_like(st)
            for t,pq in enumerate(q): im|=(((st>>pq)&1)^f[t])<<t
            can=np.minimum(can,im)
    return np.unique(can,return_counts=True)
class Lat3:
    def __init__(s,beta,gauge): s.beta,s.g=beta,gauge; s.T={}
    def tr(s,w):
        w=tuple(w)
        if w not in s.T:
            a,b=w
            if not s.g: s.T[w]=ising_tr(a,b,s.beta,(0,0),4)[0]
            else: s.T[w]=sum(m*0.5*ising_tr(a,b,s.beta,tw,4).sum(0) for tw,m in (([(0,0),1],[(0,1),2],[(1,1),1]) if a==b else ([(0,0),1],[(0,1),1],[(1,0),1],[(1,1),1])))
        return s.T[w]
    def lz(s,n,w): return math.log(s.tr(w)[n])+n*0
    def top(s,w):
        if ('t',w) not in s.T: s.T[('t',w)]=power(s,w)
        return s.T[('t',w)]
    def S(s,n,w): return s.tr(w)[n]*math.exp(-n*s.top(w))-1
def power(s,w):
    a,b=w; N=a*b; st=np.arange(2**N); x=1-2*((st[:,None]>>np.arange(N))&1); x=x.reshape(-1,a,b).astype(float)
    V=np.exp(0.5*s.beta*((x*np.roll(x,-1,1)).sum((1,2))+(x*np.roll(x,-1,2)).sum((1,2)))-s.beta*N); c=math.exp(-2*s.beta)
    v=np.ones(2**N); l=0
    for it in range(3000):
        y=(v*V).reshape([2]*N)
        for i in range(N): y=y+c*np.flip(y,i)
        y=y.ravel()*V; ln=np.linalg.norm(y); y/=ln
        if abs(ln-l)<1e-15*ln and it>20: break
        l=ln; v=y
    return math.log(ln)
# brute force checks (weights e^{beta(ss'-1)})
def brute_ising(sd,beta):
    N=int(np.prod(sd)); st=np.arange(2**N); x=(1-2*((st[:,None]>>np.arange(N))&1)).reshape((-1,)+sd); E=0
    for ax in (1,2,3): E=E+(x*np.roll(x,-1,ax)).sum((1,2,3))
    return math.log(np.exp(beta*(E-3*N)).sum())
def brute_gauge(sd,bg):
    """sum over links/2^links, tree-free: fix nothing but restrict to 2x2x2 (24 links) in blocks"""
    N=int(np.prod(sd)); idx=np.arange(N).reshape(sd); lk=lambda mu,i:mu*N+i
    pl=[]
    for x in itertools.product(*map(range,sd)):
        for mu,nu in ((0,1),(0,2),(1,2)):
            y=list(x); y[mu]=(y[mu]+1)%sd[mu]; z=list(x); z[nu]=(z[nu]+1)%sd[nu]
            pl.append([lk(mu,idx[x]),lk(nu,idx[tuple(y)]),lk(mu,idx[tuple(z)]),lk(nu,idx[x])])
    # maximal tree gauge
    par=list(range(N)); fixed=set()
    def f(i):
        while par[i]!=i: i=par[i]
        return i
    for x in itertools.product(*map(range,sd)):
        for mu in range(3):
            y=list(x); y[mu]=(y[mu]+1)%sd[mu]; a,b=f(idx[x]),f(idx[tuple(y)])
            if a!=b: par[a]=b; fixed.add(lk(mu,idx[x]))
    free=[l for l in range(3*N) if l not in fixed]; F=len(free); pos={l:i for i,l in enumerate(free)}
    hist=np.zeros(len(pl)+1); masks=[]
    for q in pl:
        m=0
        for l in q:
            if l in pos: m^=1<<pos[l]
        masks.append(m)
    chunk=2**20
    for c0 in range(0,2**F,chunk):
        st=np.arange(c0,min(c0+chunk,2**F)); bad=np.zeros(len(st),np.int16)
        for m in masks: bad+=(np.bitwise_count(st&m)&1).astype(np.int16)
        hist+=np.bincount(bad,minlength=len(pl)+1)
    return math.log((hist*np.exp(-2*bg*np.arange(len(pl)+1))).sum()/2.**F)
br=[0.]
for sd in (((2,2,2),(2,2,3)) if PART!='4d' else ()): br.append(abs(Lat3(0.17,False).lz(sd[2],sd[:2])-brute_ising(sd,0.17)))
# gauge/Ising relation: Z_gauge(Haar) = cst^V * sector trace;  cst fixed on 2x2x2, tested on 2x2x3 at two couplings
for bg in ((0.3,0.6) if PART!='4d' else ()):
    bs=-0.5*math.log(math.tanh(bg)); G=Lat3(bs,True)
    # plaquette weight e^{bg(U-1)} = e^{-bg}cosh bg (1+U tanh bg); surface with A plaquettes has weight tanh^A = e^{-2 bs A}
    c=3*(math.log(math.cosh(bg))-bg)
    for sd in ((2,2,2),(2,2,3)):
        br.append(abs(brute_gauge(sd,bg)-(sd[0]*sd[1]*sd[2]*c+G.lz(sd[2],sd[:2]))))
print('brute-force agreement (max |dlogZ|): %.2e'%max(br),' %.1fs'%(time.time()-t0))
sym=0
for M,lab in [(Lat3(b,False),'M4 3D Ising') for b in ((0.00005,) if PART=='3di' else ())]+[(Lat3(b,True),'M5 3D Z2 gauge') for b in ((5.0,) if PART=='3dg' else ())]:
    for sd in ((2,3,4),(1,3,4),(2,2,4),(1,2,3)):
        v=[M.lz(q[0],q[1:]) for q in itertools.permutations(sd)]; sym=max(sym,max(v)-min(v))
    check(M,1,range(1,5),3,lab)
idn['axis symmetry']=max(idn['axis symmetry'],sym)
dec=Lat3(0.05,True); d3=[8*dec.lz(n,(n,n))-dec.lz(2*n,(2*n,2*n)) for n in ((1,) if PART!='4d' else ())]
print('3D done %.1fs'%(time.time()-t0))
print('box shapes tested in (iii):',cnt)
print('identities, max residual:',{k:float('%.1e'%v) for k,v in idn.items()})
print('largest value/claimed bound:'); [print('   %-22s %.4g'%(k,v)) for k,v in rat.items()]
print('violations of the claimed statements:',len(viol),viol[:4])
print('PLANTED wrong constants (identity residual, or value/bound; caught if >1e-6 resp. >1):')
for k,v in plant.items(): print('   %-20s %.3g  %s'%(k,v,'CAUGHT' if v>(1 if '->1.' in k or '(i)' in k else 1e-6) else 'missed'))
print('topological order, 4D gauged scalar (gapped, unique infinite-volume vacuum): (n,S,D)=',[(a,round(b,4),round(c,3)) for a,b,c in top_order],' limit S=7, D=15 log 8=%.3f'%(15*math.log(8)))
print('deconfined 3D Z2 gauge: D(1),D(2)=',[round(x,3) for x in d3],' limit 7 log 4=%.3f'%(7*math.log(4)))
print('RESULT done %.1fs'%(time.time()-t0))
