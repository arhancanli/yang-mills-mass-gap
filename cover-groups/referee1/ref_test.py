"""Independent referee test of COVER.md section 5 (written without opening check_cover.py). 22 Dec 2026.
TRUE lines must report 0 violations; PLANTED lines are wrong statements and must be caught."""
import itertools, math, random, time, sys
from fractions import Fraction as Fr
import numpy as np, mpmath as mp
t0=time.time(); random.seed(20261222); rng=np.random.default_rng(5); bad=0
def rep(name, ok, extra=""):
    global bad
    if not ok: bad+=1
    print(("ok   " if ok else "FAIL ")+name+("  "+extra if extra else ""), flush=True)
# ---------- constants by a generating function: K(q)=[t^(q+1)] prod_c (1-t^c)^(-q)
def K(q):
    n=q+1; a=[1]+[0]*n
    for c in range(1,n+1):
        for _ in range(q):
            for i in range(c,n+1): a[i]+=a[i-c]
    return a[n]
def Bq(q): return max(q+K(q)-1,8*q)
def log10A(q): return math.log10(3)+Bq(q)*math.log10(9)+(q+1)*math.log10(2*q*(q+1))
rep("constants K(1,2,3,8), B(2), B(8), A(2), A(8)",[K(1),K(2),K(3),K(8)]==[2,10,51,164560] and Bq(2)==16 and Bq(8)==164567
    and abs(log10A(2)-19)<.1 and abs(log10A(8)-157057)<1,f"K={[K(i) for i in (1,2,3,8)]} log10A(2)={log10A(2):.2f} log10A(8)={log10A(8):.1f}")
def esym(x,k):
    e=[1]+[0]*k
    for v in x:
        for j in range(k,0,-1): e[j]=e[j]+v*e[j-1]
    return e[k]
def e_from_p(p,k):       # Newton identities; p[1..k]
    e=[mp.mpf(1)]
    for n in range(1,k+1): e.append(sum((-1)**(i-1)*e[n-i]*p[i] for i in range(1,n+1))/n)
    return e[k]
# ---------- 1. (L1)-(L4), converse: exact rationals, with extreme families
viol=dict(L1=0,L2=0,L3=0,L4=0,conv=0,perm=0); pl=dict(L2_b_below_q=0,L3_no_threshold=0,L4_K_minus_1=0); worst4=0.
def spec(q):
    kind=random.randrange(5); n=random.randint(q+1,q+9)
    if kind==0: x=[Fr(random.randint(0,60),60) for _ in range(n)]
    elif kind==1: x=[1-Fr(random.randint(0,9),10**random.randint(2,9)) for _ in range(q)]+[Fr(random.randint(0,99),10**random.randint(2,6)) for _ in range(n-q)]
    elif kind==2: u=Fr(1,random.randint(1,300)); x=[Fr(1)]+[u]*(n-1)
    elif kind==3: x=[Fr(1)]*n
    else: x=[Fr(random.randint(0,8),10**random.randint(0,7)) for _ in range(n)]
    x=sorted(x,reverse=True); return x if x[0]>0 else [Fr(1)]+x[1:]
for _ in range(6000):
    q=random.randint(1,4); x=spec(q); x1=x[0]; x=[v/x1 for v in x]; e=esym(x,q+1); s=sum(x); R=e; r=e/s**(q+1)
    if esym([v*v for v in x],q+1)>e*e: viol['L1']+=1
    tail=x[q:]; S=sum(tail)
    for b in (q,q+1,2*q+3):
        if sum(v**b for v in tail)>R: viol['L2']+=1
    if tail[0]**q>R: viol['L2']+=1
    if q>1 and sum(v**(q-1) for v in tail)>R: pl['L2_b_below_q']+=1
    if r>R or (r<Fr(1,2**q*math.factorial(q+1)) and R>(2*q)**(q+1)*r): viol['L3']+=1
    if R>S*(q+S)**q/math.factorial(q): viol['conv']+=1
    p=[None]+[sum(v**k for v in x) for k in range(1,q+2)]
    # (5.1) as a sum over permutations
    if q<=3:
        tot=Fr(0)
        for pi in itertools.permutations(range(q+1)):
            seen=set(); term=Fr(1)
            for i in range(q+1):
                if i not in seen:
                    j=i;l=0
                    while j not in seen: seen.add(j); j=pi[j]; l+=1
                    term*=p[l]*(-1)**(l-1)
            tot+=term
        if tot/math.factorial(q+1)!=e: viol['perm']+=1
for _ in range(60):  # planted: (L3) without its threshold, many equal levels
    q=random.randint(1,3); n=random.randint(30,60); x=[Fr(1)]*n; R=esym(x,q+1); r=R/Fr(n)**(q+1)
    if R>(2*q)**(q+1)*r: pl['L3_no_threshold']+=1
for _ in range(3000):
    k=random.randint(1,6); eps=10.**-random.randint(0,6)
    z=[mp.mpf(1)-eps*random.random() if random.random()<.6 else mp.mpf(random.random()) for _ in range(k)]
    if random.random()<.3: z[-1]=z[0]
    with mp.workdps(60):
        # extremal data: choose the C_k by requiring Phi=+-1 at the K sample points (worst alternating signs)
        b0=random.randint(1,9); C=[mp.mpf(random.uniform(-1,1)) for _ in range(k)]
        if len(set(z))==k and random.random()<.7:
            A=mp.matrix(k,k); y=mp.matrix(k,1)
            for i in range(k):
                y[i]=(-1)**i
                for j in range(k): A[i,j]=mp.mpf(z[j])**(b0+i)
            try: C=list(mp.lu_solve(A,y))
            except ZeroDivisionError: continue
        Ph=lambda b: sum(c*mp.mpf(v)**b for c,v in zip(C,z))
        M=max(abs(Ph(b0+i)) for i in range(k))
        if M==0: continue
        for m in (k,k+1,k+3,2*k+5):
            rr=abs(Ph(b0+m))/M/mp.mpf(3)**m; worst4=max(worst4,float(rr))
            if rr>1+mp.mpf(10)**-20: viol['L4']+=1
        if k>1:
            M1=max(abs(Ph(b0+i)) for i in range(k-1))
            if M1<mp.mpf(10)**-25 or abs(Ph(b0+k-1))>mp.mpf(3)**(k-1)*M1: pl['L4_K_minus_1']+=1
# explicit plant: vanishes at K-1 points, not at the next
rep("(L1)-(L4), converse, (5.1) exact",sum(viol.values())==0,f"{viol} worst |Phi|/(3^m M)={worst4:.3f}")
z=[Fr(1),Fr(1,2),Fr(1,4)]; C=[Fr(1),Fr(-6),Fr(8)]   # Phi(1)=0, Phi(2)=0
Phi=lambda b:sum(c*v**b for c,v in zip(C,z)); pl['L4_K_minus_1']+= (Phi(1)==0 and Phi(2)==0 and Phi(3)!=0)
rep("PLANTED: (L2) with b<q; (L3) without threshold; (L4) with K-1 points: all caught",all(v>0 for v in pl.values()),str(pl))
# ---------- 2. Step Lemma, inequality by inequality, on Z with explicit levels in every direction
# area-law models Z(n1,..)=sum_j exp(-E_j n1 n2 ..): transfer operators positive in every direction, near-degenerate E allowed
def partitions(n,m=None):
    m=m or n
    if n==0: yield (); return
    for c in range(min(n,m),0,-1):
        for r in partitions(n-c,c): yield (c,)+r
def coef(part,n):         # sum over permutations of that type of sgn, divided by n!
    d=1
    for c in set(part): d*=c**part.count(c)*math.factorial(part.count(c))
    return mp.mpf((-1)**(n-len(part)))/d
mp.mp.dps=80; cnt=0; v2=dict(i=0,ii=0,iii=0,iv=0,step=0,sharpL4=0); tight=0.
for trial in range(400):
    q=random.choice([1,2,2,3]); B=Bq(q); n=q+1; kk=K(q)
    E=[mp.mpf(0)]+[mp.mpf(random.random())*mp.mpf(10)**-random.randint(1,9) for _ in range(q-1)]+[mp.mpf(random.uniform(.05,3)) for _ in range(random.randint(1,6))]
    E.sort(); off=mp.mpf(random.uniform(-1,1)); E=[x+off for x in E]
    f=lambda c,b:sum(mp.exp(-x*c*b) for x in E); g=lambda c,b:sum(mp.exp(-x*c*b) for x in E[:q]); y1=lambda c:mp.exp(-E[0]*c)
    parts=list(partitions(n)); cf=[coef(p,n) for p in parts]
    poly=lambda h,b:sum(a*mp.fprod(h(c,b) for c in p) for a,p in zip(cf,parts))
    Y=max(mp.fprod(y1(c) for c in p) for p in parts)
    Rf=lambda b:esym([mp.exp(-(x-E[0])*b) for x in E],n)
    rho=max(Rf(b) for b in range(1,B+1))
    if rho>1: continue
    cnt+=1; c0=mp.mpf(q+1)**(q+1); tol=1+mp.mpf(10)**-30; ab=mp.mpf(10)**-60
    last=max(abs(poly(g,b))/Y**b for b in range(B-kk+1,B+1))
    for b in sorted(set(list(range(q,q+4))+[B-kk+1,B,B+1,B+2,(3*B)//2,2*B])):
        Eb,Fb,Yb=poly(f,b),poly(g,b),Y**b
        if abs(Eb-Fb)>c0*rho*Yb*tol+ab*Yb: v2['i']+=1
        if Yb>f(1,b)**n*tol or f(1,b)**n>c0*Yb*tol: v2['ii']+=1
        if b<=B and (Eb>rho*f(1,b)**n*tol+ab*Yb or abs(Fb)>2*c0*rho*Yb*tol+ab*Yb): v2['iii']+=1
        if b>B:
            if abs(Fb)>2*mp.mpf(9)**B*c0*rho*Yb*tol+ab*Yb: v2['iv']+=1
            if abs(Fb)/Yb>mp.mpf(3)**(b-(B-kk+1))*last*tol+ab: v2['sharpL4']+=1
            if Eb/f(1,b)**n>3*mp.mpf(9)**B*c0*rho*tol+ab: v2['step']+=1
rep("Step Lemma (i)-(iv) + conclusion on area-law models with near-degenerate levels",sum(v2.values())==0 and cnt>20,f"models={cnt} {v2}")
# PLANTED: positivity/exponential form in ONE direction only. x(b)=(1,1,t(b)), t tiny for b<=B, 1/2 afterwards
q=2;B=16; rho=mp.mpf(10)**-40; r_after=mp.mpf(1)/2/(mp.mpf(5)/2)**3; bound=3*mp.mpf(9)**B*27*rho
rep("PLANTED: Step Lemma for a Z that is a trace in one direction only: caught",r_after>bound,f"r={float(r_after):.3f} > bound {float(bound):.1e}")
# PLANTED (theta=pi like, q too small): area law with two degenerate lowest levels (2D U(1), E=(k-1/2)^2 g/2)
g0=mp.mpf(1)/20; Eu=[g0*(mp.mpf(k)-mp.mpf(1)/2)**2/2 for k in range(-12,14)]
def Rarea(q,L,w): m=min(Eu); return esym([mp.exp(-(e-m)*L*L*w) for e in Eu],q+1)
D2=lambda L:4*mp.log(sum(mp.exp(-e*L*L) for e in Eu))-mp.log(sum(mp.exp(-e*4*L*L) for e in Eu))
Ls=(8,16,32,64,128); m1=[max(Rarea(1,L,w) for w in range(1,17)) for L in Ls]; m2=[max(Rarea(2,L,w) for w in range(1,17)) for L in Ls]
A2=mp.mpf(10)**mp.mpf(log10A(2))
rep("2D U(1) at theta=pi: one-level test fails at every size (D -> 3 log 2), (T_2) with the TRUE constant passes",min(m1)>.9 and A2**6*m2[-1]<1 and abs(D2(128)-3*mp.log(2))<1e-6,
    f"R_1={[mp.nstr(x,3) for x in m1]} R_2={[mp.nstr(x,3) for x in m2]} D={mp.nstr(D2(128),6)}")
print(f"     [{time.time()-t0:.1f}s]")
# ---------- 3. 2D Ising (Kaufman), q=2, one transverse side
def gam(K0,n):
    c=mp.cosh(2*K0)*mp.coth(2*K0); o=[mp.acosh(c-mp.cos(mp.pi*(2*r+1)/n)) for r in range(n)]
    e=[2*K0+mp.log(mp.tanh(K0))]+[mp.acosh(c-mp.cos(mp.pi*2*r/n)) for r in range(1,n)]; return o,e
cache={}
def Znorm(K0,m,n):        # Tr T^m / lambda_1^m for n columns
    key=(mp.nstr(K0,8),n,mp.mp.dps)
    if key not in cache:
        o,e=gam(K0,n); co={};
        cache[key]=(o,e,sum(o),sum(e))
    o,e,so,se=cache[key]
    # prod 2cosh(m g/2)=exp(m sum/2) prod(1+e^{-mg}); symmetric in k -> use all
    po=mp.mpf(1);mo=mp.mpf(1);pe=mp.mpf(1);me=mp.mpf(1)
    h=n//2
    def prods(gs,odd):
        P=mp.mpf(1);M=mp.mpf(1)
        if odd:
            rs=[(r,2) for r in range(h)]+([(h,1)] if n%2 else [])
        else:
            rs=[(0,1)]+[(r,2) for r in range(1,(n+1)//2)]+([(h,1)] if n%2==0 else [])
        for r,mu in rs:
            u=mp.exp(-m*gs[r]); P*=(1+u)**mu; M*=(1-u)**mu
        return P,M
    po,mo=prods(o,1); pe,me=prods(e,0)
    return (po+mo+mp.exp(mp.mpf(m)*(se-so)/2)*(pe+me))/2, so
def logZ(K0,m,n): z,so=Znorm(K0,m,n); return mp.log(z)+mp.mpf(m)*so/2+mp.mpf(m*n)/2*mp.log(2*mp.sinh(2*K0))
def brute(K0,m,n):
    tot=mp.mpf(0)
    for s in itertools.product((1,-1),repeat=m*n):
        h=0
        for i in range(m):
            for j in range(n): h+=s[i*n+j]*(s[((i+1)%m)*n+j]+s[i*n+(j+1)%n])
        tot+=mp.exp(K0*h)
    return mp.log(tot)
mp.mp.dps=50; k0=mp.mpf('0.37'); d1=0
for (m,n) in ((3,4),(4,3),(3,3)): d1=max(d1,abs(logZ(k0,m,n)-brute(k0,m,n)),abs(logZ(mp.mpf('0.6'),m,n)-brute(mp.mpf('0.6'),m,n)))
d2=max(abs(logZ(x,6,11)-logZ(x,11,6)) for x in (k0,mp.mpf('0.6')))
rep("Ising formula = brute force; same Z read in two time directions",d1<1e-40 and d2<1e-40,f"{mp.nstr(d1,2)} {mp.nstr(d2,2)}")
def RIs(K0,q,L,w): p=[None]+[Znorm(K0,c*L,w*L)[0] for c in range(1,q+2)]; return e_from_p(p,q+1)
def tab(K0,q,Ls,ws,dps):
    mp.mp.dps=dps; return [max(RIs(K0,q,L,w) for w in ws) for L in Ls]
ws=(1,2,3,5,8,12,16); kc=mp.log(1+mp.sqrt(2))/2
ordd=tab(mp.mpf('0.55'),2,(4,8,16),ws,60); q1=tab(mp.mpf('0.55'),1,(4,8,16),ws,60); crit=tab(kc,2,(4,8,16),ws,60)
rep("Ising ordered, q=2: max R_2 falls faster than squaring times const",ordd[1]<ordd[0] and ordd[2]<ordd[1]**2*50,f"{[mp.nstr(x,3) for x in ordd]}")
rep("PLANTED: q=1 (too small) in the ordered phase decays: caught",q1[2]>.5,f"R_1={[mp.nstr(x,3) for x in q1]}")
rep("PLANTED: doubling for the gapless (critical) model: caught",crit[2]>.5*crit[1] and crit[2]>.01,f"R_2={[mp.nstr(x,3) for x in crit]}")
# Step Lemma with b in (16,32], and constant 1 planted
mp.mp.dps=50; L=8; kn=[RIs(mp.mpf('0.55'),2,L,b) for b in range(1,17)]; nw=[RIs(mp.mpf('0.55'),2,L,b) for b in (17,20,24,28,32)]
rep("Ising step 16->32 within A*rho",max(nw)<=A2*max(kn),f"rho={mp.nstr(max(kn),3)} new={mp.nstr(max(nw),3)}")
rep("PLANTED: step lemma with constant 1: caught",max(nw)>max(kn))
# Theorem 3 with the TRUE A: need eta<A^-6 ~ 1e-114
mp.mp.dps=340; K1=mp.mpf(1); L=96
w3=(1,2,4,7,11,16); eta=max(RIs(K1,2,L,w) for w in w3); cond=A2**6*eta
r2=[RIs(K1,2,2*L,w) for w in (1,3,8)]
ok=cond<1 and max(r2)<=A2**-6*cond**2
lam3=[]
for n in (L,16*L):   # third eigenvalue: two lowest NS quasi-particles, or lowest even two in R sector
    o,e,so,se=cache[(mp.nstr(K1,8),n,mp.mp.dps)]; lam3.append(max(mp.exp(-(o[0]+o[-1])),mp.exp((se-so)/2-e[0]-e[1]) if e[0]>0 else 0))
rep("Theorem 3, Ising K=1, L=96, true A=10^19: hypothesis holds, conclusion holds at 2L, and lambda_3/lambda_1 bound",ok and max(lam3)<=cond**(mp.mpf(1)/(2*L)),
    f"log10 eta={mp.nstr(mp.log10(eta),6)} log10(A^6 eta)={mp.nstr(mp.log10(cond),5)} log10 R(2L)={mp.nstr(mp.log10(max(r2)),6)} lam3={mp.nstr(max(lam3),4)}<={mp.nstr(cond**(mp.mpf(1)/(2*L)),4)}")
print(f"     [{time.time()-t0:.1f}s]")
# ---------- 4. Four dimensions, three transverse sides: free lattice scalars, two bulk phases with almost equal free energies
def om(M2,L,w,tw=(0,0,0)):    # one-particle energies and weights
    ax=[]
    for wi,t in zip(w,tw):
        n=wi*L; k=2*np.pi*(np.arange(n)+t/2)/n; ax.append(2-2*np.cos(k))
    s=(M2+ax[0][:,None,None]+ax[1][None,:,None]+ax[2][None,None,:]).ravel(); return np.arccosh(1+s/2)
def half(M2,L,w):
    ax=[];wt=[]
    for wi in w:
        n=wi*L; j=np.arange(n//2+1); m=np.where((j==0)|(2*j==n),1.,2.); ax.append(2-2*np.cos(2*np.pi*j/n)); wt.append(m)
    s=(M2+ax[0][:,None,None]+ax[1][None,:,None]+ax[2][None,None,:]).ravel()
    W=(wt[0][:,None,None]*wt[1][None,:,None]*wt[2][None,None,:]).ravel(); return np.arccosh(1+s/2),W
def s_c(o,W,L,c): return math.expm1(-float(np.dot(W,np.log1p(-np.exp(-c*L*o)))))
f4=lambda M2,a,w,L:(lambda oW:-a*L*float(np.dot(oW[0],oW[1]))/2-float(np.dot(oW[1],np.log1p(-np.exp(-a*L*oW[0])))))(half(M2,L,w))
sy=abs(f4(.7,3,(1,2,5),2)-f4(.7,5,(1,2,3),2))+abs(f4(.7,1,(2,2,3),4)-f4(.7,2,(1,2,3),4))
rep("4D scalar: Z symmetric under exchange of time and space sides",sy<1e-9,f"{sy:.1e}")
Ma,Mb=60.,70.
bulk=lambda M2:-half(M2,1,(40,40,40))[0]@half(M2,1,(40,40,40))[1]/2/64000
fa,fb=bulk(Ma),bulk(Mb); split=3e-6     # phase b gets a constant per site: its bulk density is lower by split
def R4(q,L,w):
    oa,W=half(Ma,L,w); ob,_=half(Mb,L,w); V=L**3*w[0]*w[1]*w[2]
    ea=0.5*float(oa@W); eb=0.5*float(ob@W)+V*(fb-fa+split); m=min(ea,eb); ga,gb=math.exp(-(ea-m)*L),math.exp(-(eb-m)*L)
    def es(o):
        s1,s2,s3=(s_c(o,W,L,c) for c in (1,2,3)); return 1+s1, s1+(s1*s1-s2)/2, max(0.,(3*(s1*s1-s2)+s1**3-3*s1*s2+2*s3)/6)
    A1,A2_,A3=es(oa);B1,B2,B3=es(ob)
    if q==2: return ga**3*A3+ga*ga*gb*A2_*B1+ga*gb*gb*A1*B2+gb**3*B3, gb/ga
    return ga*ga*A2_+ga*gb*A1*B1+gb*gb*B2, gb/ga
allw=[(a,b,c) for a in range(1,17) for b in range(a,17) for c in range(b,17)]
mx={};
for L in (3,): mx[L]=max(R4(2,L,w)[0] for w in allw)
bs=(1,2,4,8,12,16,20,24,28,32)
big=[(a,b,c) for a in bs for b in bs for c in (17,20,24,28,32) if a<=b<=c]
newmax=max(R4(2,3,w)[0] for w in big)
rep("4D two-phase scalar, q=2: three enlarged sides 16->32 within A^3 rho",newmax<=float(A2)**3*mx[3],f"L=3, all 816 shapes: rho={mx[3]:.3g} new={newmax:.3g}")
rep("PLANTED: same with constant 1: caught",newmax>mx[3])
seq=[(L,)+R4(2,L,(4,4,4)) for L in (1,2,4,6)]; s1=[R4(1,L,(4,4,4))[0] for L in (1,2,4)]
rep("4D two-phase scalar: R_2 falls under doubling while the second level is still close",seq[1][1]<seq[0][1]/3 and seq[2][1]<seq[1][1]**1.5,"(L,R_2,x_2/x_1)="+str([(a,float(f'{b:.2g}'),float(f'{c:.3g}')) for a,b,c in seq]))
rep("PLANTED: q=1 there: caught",s1[2]>.3,f"R_1={[float(f'{x:.2g}') for x in s1]}")
print(f"     [{time.time()-t0:.1f}s]")
# ---------- 5. 4D scalar gauged by a flat Z_2 connection: eight levels
mp.mp.dps=60
def P8(M2,L,w,cs):
    lv=[]
    for tw in itertools.product((0,1),repeat=3):
        o=om(M2,L,w,tw); lv.append((0.5*math.fsum(o),o))
    m=min(e for e,_ in lv); out=[None]
    for c in cs:
        t=mp.mpf(0)
        for e,o in lv:
            u=np.exp(-c*L*o); t+=mp.exp(-mp.mpf(c*L)*mp.mpf(e-m))*(mp.exp(-mp.mpf(math.fsum(np.log1p(-u))))+mp.exp(-mp.mpf(math.fsum(np.log1p(u)))))/2
        out.append(t)
    return out,m
def lZ8(M2,a,w,L): p,m=P8(M2,L,w,(a,)); return float(mp.log(p[1]))-a*L*m
res=[]
for L in (2,4,8):
    r8=r7=0
    for w in ((1,1,1),(1,1,2),(1,2,2),(2,2,2)):
        p,_=P8(1.0,L,w,range(1,10)); r8=max(r8,e_from_p(p,9)); r7=max(r7,e_from_p(p,8))
    D=16*lZ8(1.0,1,(1,1,1),L)-lZ8(1.0,2,(2,2,2),L); res.append((L,D,float(r7),float(r8)))
sy=abs(lZ8(1.,3,(1,2,2),2)-lZ8(1.,2,(1,2,3),2))
rep("4D flat-Z_2 scalar: symmetric Z; D -> 15 log 8 (old test fails), R_8 -> 0 (new test can pass)",sy<1e-9 and abs(res[-1][1]-15*math.log(8))<1e-2 and res[-1][3]<1e-3*res[0][3],
    "(L,D,R_7,R_8)="+str([(a,round(b,4),float(f'{c:.3g}'),float(f'{d:.3g}')) for a,b,c,d in res]))
rep("PLANTED: q=7 for eight levels: caught",res[-1][2]>.5)
# ---------- 6. Theorem 4: trace formula, factor q, number of levels of a light particle
W=8; K0=.6; st=np.array(list(itertools.product((1,-1),repeat=W))); hs=(st*np.roll(st,-1,1)).sum(1)
T=np.exp(K0*(hs[:,None]+hs[None,:])/2+K0*(st@st.T)); T/=np.linalg.eigvalsh(T)[-1]
idx={tuple(s):i for i,s in enumerate(st)}; perm=np.array([idx[tuple(np.roll(s,1))] for s in st]); U=np.zeros_like(T); U[perm,np.arange(len(st))]=1
com=np.abs(T@U-U@T).max(); ph=np.exp(2j*np.pi*np.arange(W)/W)
vecs=[];lam=[];mom=[]
for k in range(W):
    Pk=sum(ph[k]**(-j)*np.linalg.matrix_power(U,j) for j in range(W))/W; ev,V=np.linalg.eigh((Pk+Pk.conj().T)/2); V=V[:,ev>.5]
    l,X=np.linalg.eigh(V.conj().T@T@V); vecs.append(V@X); lam+=list(l); mom+=[k]*len(l)
V=np.hstack(vecs); lam=np.array(lam); mom=np.array(mom); o=np.argsort(-lam); V=V[:,o];lam=np.clip(lam[o],0,None);mom=mom[o]
q=2; M=64; wd=2; worst=0; rk=0; okc=True
for tr in range(20):
    f=np.exp(1j*rng.uniform(0,6,2)); a=np.diag(st[:,0]*(1+f[0]*st[:,3])+.4*st[:,1]).astype(complex); b=np.diag(st[:,2]+f[1]).astype(complex)
    Aop=a@T@b@T; CA=np.linalg.norm(Aop,2); mt=V.conj().T@Aop@V; Zp=(lam**M).sum()
    for m1 in (2,5,9):
        for x in (0,1,3):
            m2_=M-m1-2*wd; Ux=np.linalg.matrix_power(U,x)
            full=np.trace(Aop.conj().T@np.linalg.matrix_power(T,m1)@Ux@Aop@Ux.T@np.linalg.matrix_power(T,m2_))/Zp
            app=sum(lam[i]**m2_*lam[j]**m1*abs(mt[j,i])**2*np.exp(2j*np.pi*x*(mom[j]-mom[i])/W) for i in range(q) for j in range(q))/Zp
            app2=sum(lam[i]**m2_*lam[j]**m1*abs(mt[j,i])**2*np.exp(-2j*np.pi*x*(mom[j]-mom[i])/W) for i in range(q) for j in range(q))/Zp
            err=min(abs(full-app),abs(full-app2)); bd=CA**2*(q*lam[q]**m1+(lam[q:]**(M/4)).sum()); worst=max(worst,err/bd)
rep("trace formula of Step 1 on the Ising strip, error <= C_A^2 (q e^{-mt}+delta)",com<1e-10 and worst<=1+1e-9,f"worst ratio={worst:.3f}, lam_2={lam[1]:.6f}, lam_3={lam[2]:.4f}")
# the displayed constant without q: levels 1, y, z; A maps levels 1,2 to 3
M=400;m1=4;y=.1**(1/M);z3=.9; m2_=M//4+1; lhs=(1+y**m2_)*z3**m1/(1+y**M+z3**M)
rep("displayed error bound C_A^2(e^{-mt}+delta) without the factor q is false in general (cosmetic)",lhs>z3**m1+z3**(M/4),f"{lhs:.4f} > {z3**m1+z3**(M/4):.4f}")
cnts=[]
for Rr in (4,8,16,32): cnts.append(int((om(.09,1,(Rr,Rr,Rr))<1.0).sum()))
rep("PLANTED: 'at most q low levels' for a free particle of mass 0.3 below m=1: caught",cnts[-1]>500 and all(a<b for a,b in zip(cnts,cnts[1:])),f"levels below m at R=4,8,16,32: {cnts}")
# ---------- 7. repairs and side claims of REPORT.md
mp.mp.dps=60
# 7a Step Lemma for q=1 with the short range B'=4 (allowed by the proof: B' >= q+K-1=2 and >= q+1=2)
v7=0; n7=0; tr7=0.
for trial in range(400):
    E=[mp.mpf(0)]+[mp.mpf(random.uniform(.0005,3)) for _ in range(random.randint(1,8))]; V=random.choice((1,2,3,7))
    Rr=lambda b:esym([mp.exp(-x*b*V) for x in E],2)
    rho=max(Rr(b) for b in range(1,5))
    if rho>1: continue
    n7+=1; nw=max(Rr(b)/sum(mp.exp(-x*b*V) for x in E)**2 for b in range(5,9)); tr7=max(tr7,float(nw/rho))
    if nw>3*mp.mpf(9)**4*4*rho: v7+=1
for K0 in (mp.mpf('0.2'),mp.mpf('0.3'),mp.mpf('0.35')):
    for L in (3,6):
        rho=max(RIs(K0,1,L,b) for b in range(1,5)); nw=max(RIs(K0,1,L,b) for b in range(5,9)); n7+=1; tr7=max(tr7,float(nw/rho)); v7+=nw>3*mp.mpf(9)**4*16*rho
rep("7a Step Lemma q=1 with range 4 -> 8",v7==0,f"cases={n7} worst new/old={tr7:.2f}")
# 7b (T_q) at n gives D(qn) <= 30 log(q+rho) ; flat Z_2 gauge theory (Z=8 for all boxes): D=15 log 8, R_8=0
w7=[]
for q in (1,2,3):
    for trial in range(60):
        E=sorted([mp.mpf(0)]+[mp.mpf(random.random())*mp.mpf(10)**-random.randint(1,6) for _ in range(q-1)]+[mp.mpf(random.uniform(.5,3)) for _ in range(4)])
        rho=max(esym([mp.exp(-x*w) for x in E],q+1) for w in (1,2,4,8,q**3,2*q**3,4*q**3,8*q**3))
        Zz=lambda V:sum(mp.exp(-x*V) for x in E)
        if rho<=1: w7.append(float((16*mp.log(Zz(q**4))-mp.log(Zz(16*q**4)))/(30*mp.log(q+rho)+mp.mpf(10)**-30)))
rep("7b (T_q) => D(qn) <= 30 log(q+rho) in 4D area-law models",max(w7)<=1,f"worst ratio={max(w7):.3f}")
rep("7c flat Z_2 theory, Z=8 on every box: D=15 log 8, R_8=0, so new test holds and old one never",esym([1]*8,9)==0 and abs(16*math.log(8)-math.log(8)-15*math.log(8))<1e-12)
print(("ALL AS EXPECTED" if bad==0 else f"{bad} UNEXPECTED")+f"  [{time.time()-t0:.1f}s]")
