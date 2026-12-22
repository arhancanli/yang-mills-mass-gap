#!/usr/bin/env python3
"""Sanity checks for TWO_CUTOFFS.md (floating point, not proofs).
T1 rate of the free metric in the depth (Lemma 1)   T2 two-end recursion (Lemma 3)
T3 exact covering identities with read collars (section 6)   T4 exponents (section 8)"""
import numpy as np, itertools, math, random
rng=np.random.default_rng(5); random.seed(5)
# ---------- T1: H^N_m(p) of (17.1)-(17.2), constant J, L=3, kappa=1
def H(p,k,J=4,kap=1.0,cut=7):
    def B(h,u):
        s=np.sin(u/2); return np.where(abs(s)<1e-14,1.0,np.sin(h*u/2)/np.where(abs(s)<1e-14,1.0,h*s))
    def alias(M):
        c=min((M-1)//2,cut); r=np.arange(-c,c+1)
        l=np.stack(np.meshgrid(r,r,r,r,indexing='ij'),-1).reshape(-1,4)
        q=(p+2*np.pi*l)/M; b=B(M,q); f=np.prod(b,1)**(J+1)
        return q,np.array([(f*b[:,i])**2 for i in range(4)])   # |f_i|^2/M^2
    M=3**k; q,w=alias(M); D=(4*np.sin(q/2)**2).sum(1)
    G=np.array([(w[i]*M**2/D).sum() for i in range(4)])/M**4
    for r in range(k):
        Mr=3**r
        if Mr==1: G+=1/kap
        else:
            _,w=alias(Mr); G+=w.sum(1)*Mr**2/Mr**4/kap
    s=M**2*(4*np.sin(p/M/2)**2).sum(); Gt=s*G
    h=((4*np.sin(p/2)**2)/Gt).sum()/s
    return np.array([1/(Gt[i]*Gt[j]*h) for i in range(4) for j in range(i+1,4)])
print("T1  sup over 12 momenta of |H^K-H^inf|, K-m = 1..6, and successive ratios (rate 2 means 9)")
ps=[rng.uniform(-np.pi,np.pi,4) for _ in range(12)]
ref=[H(p,10) for p in ps]
e=[max(abs(H(p,k)-r).max() for p,r in zip(ps,ref)) for k in range(1,7)]
print("   ",["%.2e"%x for x in e],["%.2f"%(e[i]/e[i+1]) for i in range(5)])
# ---------- T2: two-end recursion, adversarial signs/sizes inside the allowed constants
worst=0
for t in range(4000):
    m1=random.randint(2,25); L=[None]+[random.choice([27,81,243,729]) for _ in range(m1)]
    sg=random.choice([1,2]); eta=random.uniform(.02,.2); D=sg-2*eta
    a=[1.0]
    for m in range(1,m1+1): a.append(a[-1]/L[m])
    q=[None]+[l**-(sg-eta) for l in L[1:]]; r=[None]+[max(200*l**2,2000.) for l in L[1:]]; ak=[None]+[random.choice([.02,.05])]*m1
    d=np.zeros(m1+1); X=np.zeros(m1+1); X[m1]=.5
    for it in range(200):                       # fixed point of the majorant system (d_0=0, X_{m1}=1/2)
        X2=X.copy(); d2=d.copy()
        for m in range(m1,0,-1): X2[m-1]=q[m]*X2[m]+d[m]/(4*r[m])
        for m in range(1,m1+1): d2[m]=d2[m-1]+4*ak[m]/3*X2[m]+ak[m]/r[m]*d[m]
        if abs(X2-X).max()+abs(d2-d).max()<1e-16: break
        X,d=X2,d2
    worst=max(worst,max((X[m]+d[m])/(a[m1]/a[m])**D for m in range(m1+1)))
print("T2  largest (X_m+d_m)/(a_{m1}/a_m)^D over 4000 systems: %.3f (claimed <= 1; both sigma = 1 and 2)"%worst)
# ---------- T3: identities (6.2),(6.3) on a ring; labels READ one site beyond their support
def fams(labels,flags):
    """all families: pairwise disjoint supports, inventories partition flags"""
    out=[]
    def rec(rem,used,cur):
        if not rem: out.append(tuple(cur)); return
        x=min(rem)
        for lab in labels:
            X,Dl,_=lab
            if x in Dl and Dl<=rem and not (X&used): rec(rem-Dl,used|X,cur+[lab])
    rec(frozenset(flags),frozenset(),[]); return out
def T3(COLLAR):
    random.seed(11)
    bad=0; cnt=0; mx=0
    for trial in range(300):
        n=12; V=[2 if random.random()<.3 else random.choice([0,1]) for _ in range(n)]
        nb=lambda S,k:frozenset((x+j)%n for x in S for j in range(-k,k+1))
        fl=[x for x in range(n) if V[x]==2]
        if not fl or len(fl)>5: continue
        # regions: components of the 1-neighbourhood of the flags
        mark=nb(fl,1); comps=[]; left=set(mark)
        while left:
            c={left.pop()}
            while True:
                g={y for y in left if any((y-x)%n in(1,n-1) for x in c)}
                if not g: break
                c|=g; left-=g
            comps.append(frozenset(c))
        if len(comps)<2: continue
        fill=[random.choice([0,1]) for _ in range(n)]
        def edit(I):
            W=list(V)
            for i,c in enumerate(comps):
                if i not in I:
                    for x in c: W[x]=fill[x]
            return W
        labels=[];seed=random.randrange(10**9)
        for _ in range(14):
            s=random.randrange(n); X=frozenset((s+j)%n for j in range(random.choice([1,2,3,4])))
            Dl=frozenset(x for x in X if V[x]==2)
            if Dl: labels.append((X,Dl,len(labels)))
        for x in fl: labels.append((frozenset([x]),frozenset([x]),len(labels)))
        reads=lambda l:nb(l[0],1)
        def k(l,W,which):
            key=tuple(W[x] for x in sorted(reads(l)))
            if frozenset(x for x in l[0] if W[x]==2)!=l[1]: return 0.0
            return random.Random(hash((seed,l[2],key,which))).uniform(-1,1)
        allI=frozenset(range(len(comps)))
        def macro(fam,I):
            g=[[set([l]),{i for i in I if comps[i]&(reads(l) if COLLAR else l[0])}] for l in fam]
            ch=True
            while ch:
                ch=False
                for a1,b1 in itertools.combinations(range(len(g)),2):
                    if g[a1][1]&g[b1][1]:
                        g[a1][0]|=g[b1][0]; g[a1][1]|=g[b1][1]; del g[b1]; ch=True; break
            return [(frozenset(x),frozenset(y)) for x,y in g]
        def hits(U,A,collar=1):   # macrolabel U hits the selected family A: supports meet, or a read set meets a consumed region
            for (ls,rs) in A:
                for l in U[0]:
                    if any(l[0]&m[0] for m in ls) or any(comps[i]&(reads(l) if COLLAR else l[0]) for i in rs): return True
            return False
        def Xi(I,A,wh):  # restricted sum: every macrolabel avoids A, evaluated at edit(I)
            W=edit(I); F=[x for x in range(n) if W[x]==2]; s=0
            for fam in fams(labels,F):
                Us=macro(fam,I)
                if any(hits(U,A) for U in Us): continue
                s+=math.prod(k(l,W,wh) for l in fam)
            return s
        def select(I,A,need):  # compatible families of macrolabels inside full families, all hitting A if need
            W=edit(I); F=[x for x in range(n) if W[x]==2]; S=set()
            for fam in fams(labels,F):
                Us=macro(fam,I); Us=[U for U in Us if (not need or hits(U,A))]
                for r in range(len(Us)+1):
                    for c in itertools.combinations(Us,r): S.add(frozenset(c))
            return S,W
        # (6.3): full difference
        lhs=Xi(allI,(),1)-Xi(allI,(),0); S,W=select(allI,(),False); rhs=0
        for A in S:
            if not A: continue
            p=math.prod(math.prod(k(l,W,1) for l in U[0])-math.prod(k(l,W,0) for l in U[0]) for U in A)
            B=frozenset().union(*[U[1] for U in A]); rhs+=p*Xi(allI-B,tuple(A),0)
        mx=max(mx,abs(lhs-rhs)); cnt+=1
        # (6.2): restricted sum after consuming one macrolabel
        for A0 in [A for A in S if len(A)==1][:2]:
            A0=tuple(A0); I=allI-A0[0][1]; lhs=Xi(I,A0,0); S2,W2=select(I,A0,True); rhs=0
            for A in S2:
                p=math.prod(-math.prod(k(l,W2,0) for l in U[0]) for U in A)
                B=frozenset().union(*[U[1] for U in A]) if A else frozenset()
                rhs+=p*Xi(I-B,tuple(A),0)
            mx=max(mx,abs(lhs-rhs)); cnt+=1
    return cnt,mx
c1,m1_=T3(True); c2,m2_=T3(False)
print("T3  identities checked: %d, largest defect %.1e; planted (read collar ignored): %d, largest defect %.1e"%(c1,m1_,c2,m2_))
b1=11*2*4/(24*math.pi**2); C0=1/b1     # SU(2), C_A = 2N^2 = 8 in the text's metric
print("T4  SU(2): b=%.4f  C_0=%.4f  (1+D/4)C_0 for D=1: %.3f, D=2: %.3f ; angle for T1: %.1f, %.1f deg"%(b1,C0,1.25*C0,1.5*C0,90/1.25,90/1.5))
