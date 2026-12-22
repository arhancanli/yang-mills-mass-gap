# Independent referee check of ../TARGET.md (written from the statements, not from the author's scripts). Floating point unless "exact".
import numpy as np, math, time, itertools
from fractions import Fraction as Fr
from scipy.sparse.linalg import LinearOperator, eigsh
T0=time.time(); fails=0
def ok(c,msg):
    global fails
    if not c: fails+=1
    print(("ok   " if c else "FAIL ")+msg)
print("== A. constants, exact rationals")
g=lambda t:(1+t)**2/(1+t*t)
u=Fr(6,100); m=lambda u:(2-4*u-u*u)-(2+4*u)**2*(4*u+6*u*u+4*u**3+u**4)
ok(m(u)>0 and all(m(Fr(k,1000))>=m(Fr(k+1,1000)) for k in range(0,60)),"step (2) margin/u^2 at 0.06 = %.4f, decreasing"%m(u))
ok(g(2*u+4*u*u)>=(1+u)**4 and 2*u+4*u*u<1,"t<=2u(1+2u) at u=0.06")
s=Fr(1,90); a=[s]
for _ in range(3): a.append(2*a[-1]*(1+2*a[-1]))
ok(max(a[:3])<=u and (a[3]/s)**2<=90,"three sides: %s, factor^2=%.3f<=90"%(["%.5f"%x for x in a],(a[3]/s)**2))
P=1/46; eP=sum(Fr(1,46)**k/math.factorial(k) for k in range(12))+Fr(1,10**20)
ok(g(Fr(11,1000))>eP and Fr(11,1000)<s,"P<=1/46 forces t<0.011<1/90")
t=0.0109899006566
def Dk(k,t=t):
    s=(90*t)**(2**(k-1))/90; a=[s]
    for _ in range(3): a.append(2*a[-1]*(1+2*a[-1]))
    return sum(c*2*y*y for c,y in zip((8,4,2,1),a))
print("   D(2^k L) bounds k=8,9,10:",["%.3g"%Dk(k) for k in (8,9,10)],"2^-13=%.3g"%2**-13,"; gap from (90s)^(1/L): %.4f/L, from D(2^9L): %.5f/L"%(-math.log(90*t),math.log(1/(2431*Dk(9)))/512))
ok(Dk(9)<2**-13<Dk(8),"first k that reaches 2^-13 is 9")
# --------------------------------------------------------------------------------------------
print("== B. 2D Ising, direct diagonalisation (n<=8) and free-fermion flow")
def spec2(n,K):
    c=np.arange(2**n); sp=1-2*((c[:,None]>>np.arange(n))&1)
    V=np.exp(.5*K*(sp*np.roll(sp,1,1)).sum(1)); w=np.linalg.eigvalsh(V[:,None]*np.exp(K*(sp@sp.T))*V[None,:]); w=np.abs(w[::-1]); return w
def tt(x,a): return ((x[1:]/x[0])**a).sum()
def lz(x,a): return a*math.log(x[0])+math.log1p(tt(x,a))
r4=[];r3=0;badcross=0;n2=0;bad2=0;end=0;badend=0
for K in list(np.linspace(.01,.8,40))+[.44068679]:
    S={n:spec2(n,K) for n in (1,2,4,8)}
    for a,b in ((1,2),(1,4),(2,4),(2,8),(4,8)): badcross+=abs(lz(S[b],a)-lz(S[a],b))>1e-9*max(1,abs(lz(S[b],a)))
    for L in (1,2):
        lhs=2*lz(S[4*L],L)-lz(S[4*L],2*L); u=tt(S[2*L],L); r4.append(lhs/(4*math.log1p(u)))
        t=tt(S[4*L],L)
        if u<=.06: n2+=1; bad2+= t>2*u*(1+2*u)*(1+1e-12); bad2+= tt(S[4*L],2*L)>(2*u*(1+2*u))**2*(1+1e-12)
ok(badcross==0,"crossing Z(a;b)=Z(b;a)"); ok(max(r4)<=1,"p(1;4)<=4h(1;2): %d cases, largest ratio %.5f"%(len(r4),max(r4)))
ok(bad2==0 and n2>5,"step (2) and time doubling: %d cases with u<=0.06"%n2)
def flow2(L,K):   # P(L;2L), log-space, n=2L
    def z(a,n):
        Ks=.5*math.asinh(1/math.sinh(2*K)); C=math.cosh(2*K)*math.cosh(2*Ks); e=lambda q: math.acosh(max(1.,C-math.cos(q)))
        N=np.array([e((2*j+1)*math.pi/n) for j in range(n)]); R=np.array([e(2*math.pi*j/n) for j in range(1,n)]); m=2*(Ks-K)
        A=np.log1p(np.exp(-a*N)).sum(); B=np.log1p(-np.exp(-a*N)).sum(); R=np.append(R,m); d=(N.sum()-R.sum())/2   # signed mode m
        with np.errstate(divide='ignore',invalid='ignore'):
            q=1-np.exp(-a*R); odd=.5*(np.prod(1+np.exp(-a*R))-np.prod(q))*math.exp(-a*d)
        return .5*(math.expm1(A)+math.expm1(B))+odd
    t1,t2=z(L,2*L),z(2*L,2*L); return 2*math.log1p(t1)-math.log1p(t2),t1
Kc=.5*math.log(1+math.sqrt(2))
ok(abs(flow2(2,.3)[1]-tt(spec2(4,.3),2))<1e-9 and abs(flow2(2,.5)[1]-tt(spec2(4,.5),2))<1e-9,"free-fermion formula = direct spectrum")
fl={f:[flow2(2**k,f*Kc)[0] for k in range(1,9)] for f in (.9,.97,1.,1.03)}
for f,v in fl.items(): print("   2D Ising %.2f Kc P:"%f," ".join("%.4g"%x for x in v))
def rule(P,thr):  # "P<=thr at one size implies P -> 0": report violation
    k=[i for i,x in enumerate(P) if x<=thr]; return bool(k) and P[-1]>1e-3
ok(not any(rule(v,.2306) for v in fl.values()),"2D rule with 0.2306 holds"); ok(rule(fl[1.],.8),"planted 2D threshold 0.8 is caught by the critical point")
# --------------------------------------------------------------------------------------------
print("== C. 3D Ising, L=1, transverse up to 4x4")
def spec3(nx,ny,K):
    N=nx*ny; c=np.arange(2**N,dtype=np.int64); sp=[(1-2*((c>>j)&1)).astype(np.int8) for j in range(N)]
    E=np.zeros(2**N)
    for x in range(nx):
        for y in range(ny): E+=sp[x*ny+y]*sp[((x+1)%nx)*ny+y]; E+=sp[x*ny+y]*sp[x*ny+(y+1)%ny]
    H=np.exp(.5*K*E); M=np.array([[math.exp(K),math.exp(-K)],[math.exp(-K),math.exp(K)]])
    def ap(v,M):
        v=v.reshape((2,)*N)
        for j in range(N): v=np.moveaxis(np.tensordot(M,v,axes=(1,j)),0,j)
        return v.ravel()
    if N<=8: x=np.sort(np.linalg.eigvalsh(np.array([H*ap(H*e,M) for e in np.eye(2**N)])))[::-1]; return x[0],x.sum(),(x**2).sum(),x
    l=eigsh(LinearOperator((2**N,)*2,matvec=lambda v:H*ap(H*v.ravel(),M),dtype=float),k=1,which='LA',tol=1e-12,return_eigenvectors=False)[0]
    return l,(H*H).sum()*math.exp(N*K),(H*H*ap(H*H,M*M)).sum(),None
r=[];bad=0;cnt=0;cr=0
for K in (.001,.002,.003,.004,.005,.006,.02,.04,.05,.06,.08,.1,.15,.2,.2217,.25,.3):
    X={s:spec3(*s,K) for s in ((2,2),(2,4),(4,4),(1,4),(1,2))}
    t=lambda s,a:(X[s][a]/X[s][0]**a)-1
    cr+=abs(X[(4,4)][1]/(X[(1,4)][3]**4).sum()-1)>1e-8; cr+=abs(X[(2,4)][2]/(X[(2,2)][3]**4).sum()-1)>1e-8
    p=lambda s:2*math.log(X[s][1])-math.log(X[s][2])
    r+= [p((2,4))/(4*math.log1p(t((2,2),1))), p((4,4))/(4*math.log1p(t((2,4),1)))]
    s0=t((2,2),1)
    if s0<=1/40:
        cnt+=1; b1=2*s0*(1+2*s0); b2=2*b1*(1+2*b1); bad+=t((2,4),1)>b1; bad+=t((4,4),1)>b2; bad+=t((4,4),2)>b2**2; print("   K=%.2f s=%.5f t(1;4,4)=%.5f<=%.5f t(2;4,4)=%.3g<=%.3g"%(K,s0,t((4,4),1),b2,t((4,4),2),b2*b2))
ok(cr==0,"3D crossing"); ok(max(r)<=1,"3D p(1;4,w')<=4h(1;2,w'): %d cases, largest %.5f, smallest %.3f"%(len(r),max(r),min(r))); ok(bad==0 and cnt>1,"3D two-side chain, %d cases"%cnt)
# --------------------------------------------------------------------------------------------
print("== D. free fields in 4D")
def mom(n,ap): return 2*np.pi*(np.arange(n)+(.5 if ap else 0))/n
class Boson:   # lattice scalar, periodic; t from exact mode energies
    def __init__(s,m2): s.m2=m2
    def om(s,w):
        k=[4*np.sin(mom(n,0)/2)**2 for n in w]; return np.arccosh(1+(s.m2+k[0][:,None,None]+k[1][None,:,None]+k[2][None,None,:])/2).ravel()
    def h(s,a,w): return -np.log1p(-np.exp(-a*s.om(w))).sum()
    def full(s,sd):
        k=[4*np.sin(mom(n,0)/2)**2 for n in sd]; return -.5*np.log(s.m2+k[0][:,None,None,None]+k[1][None,:,None,None]+k[2][None,None,:,None]+k[3][None,None,None,:]).sum()
    def e(s,w): return -.5*s.om(w).sum()
class Fermion: # one Wilson-Majorana (= one Weyl), antiperiodic in all directions, T>=0, no sign in the trace
    def __init__(s,m): s.m=m
    def ab(s,w):
        k=np.meshgrid(*[mom(n,1) for n in w],indexing='ij'); M=s.m+sum(1-np.cos(x) for x in k); S=sum(np.sin(x)**2 for x in k); return ((M+1)**2+1+S).ravel(),(M+1).ravel()
    def om(s,w): A,B=s.ab(w); return np.arccosh(A/(2*B))
    def h(s,a,w): return 2*np.log1p(np.exp(-a*s.om(w))).sum()
    def full(s,sd):
        k=np.meshgrid(*[mom(n,1) for n in sd],indexing='ij'); return np.log((s.m+sum(1-np.cos(x) for x in k))**2+sum(np.sin(x)**2 for x in k)).sum()
    def e(s,w): A,B=s.ab(w); return (np.log(B)+s.om(w)).sum()
class Phase:   # N extra phases of free-energy excess d: Z = 1+N exp(-d V)
    def __init__(s,N,d): s.N,s.d=N,d
    def h(s,a,w): return math.log1p(s.N*math.exp(-s.d*a*w[0]*w[1]*w[2]))
class Prod:
    def __init__(s,*f): s.f=f
    def h(s,a,w): return sum(x.h(a,w) for x in s.f)
c=0
for th in (Boson(.3),Fermion(0.),Fermion(.2)):
    for sd in ((2,4,4,2),(2,4,6,8),(4,2,2,2)):
        for p in range(4):
            w=[sd[i] for i in range(4) if i!=p]; c+=abs(th.full(sd)-(sd[p]*th.e(w)+th.h(sd[p],w)))>1e-8*(1+abs(th.full(sd)))
ok(c==0,"determinant = trace over positive levels, time in each of 4 directions (scalar, Majorana)")
def P4(th,L): W=(2*L,)*3; return 2*th.h(L,W)-th.h(2*L,W)
th4=[]
for m2 in (1e-4,.01,.1,.5,1,2,4,9): th4+=[("scalar m2=%g"%m2,Boson(m2))]
for m in (0,.02,.1,.2,.5,1,2): th4+=[("Majorana m=%g"%m,Fermion(m))]
for N,d in ((1,.01),(1,.1),(50,.05),(1e6,.2)): th4+=[("phases N=%g d=%g"%(N,d),Phase(N,d)),("Majorana m=.5 x phases N=%g d=%g"%(N,d),Prod(Fermion(.5),Phase(N,d)))]
r=[];bad2=badT=nT=badD=0;near=[]
for name,th in th4:
    for L in (1,2,4):
        for wp in ((2,2),(2,4),(4,4)):
            wp=tuple(L*x for x in wp); W2,W4=(2*L,)+wp,(4*L,)+wp; h2=th.h(L,W2); lhs=2*th.h(L,W4)-th.h(2*L,W4); (r.append(lhs/(4*h2)) if h2>1e-9 else 0)
            u=math.expm1(h2); 
            if u<=.06: bad2+=math.expm1(th.h(L,W4))>2*u*(1+2*u)*(1+1e-9)
        P=P4(th,L); s=math.expm1(th.h(L,(2*L,)*3))
        if P<=1/46:
            nT+=1; badT+= s>1/90
            for k in range(4 if L<4 else 3): badT+= math.expm1(th.h(2**k*L,(2**(k+1)*L,)*3))>(90*s)**(2**k)/90*(1+1e-9)
            near.append((P,s,name,L))
            for k in (1,2):
                n=2**k*L; D=8*(2*th.h(n,(n,n,n))-th.h(2*n,(n,n,n)))+4*(2*th.h(n,(2*n,n,n))-th.h(2*n,(2*n,n,n)))+2*(2*th.h(n,(2*n,2*n,n))-th.h(2*n,(2*n,2*n,n)))+P4(th,n); badD+= D>Dk(k,s)*(1+1e-9)
ok(max(r)<=1+1e-9,"4D p(1;4,w')<=4h(1;2,w'): %d cases, largest %.6f"%(len(r),max(r))); ok(bad2==0,"4D step (2)")
ok(badT==0 and badD==0 and nT>5,"Theorem 2 end to end (t and D at later sizes): %d theory-size pairs with P<=1/46; closest P=%.4f (%s, L=%d)"%(nT,max(near)[0],max(near)[2],max(near)[3]))
fm=[P4(Fermion(0.),L) for L in (1,2,4,8,16)]; print("   massless lattice Majorana (T>=0, isotropic) P:"," ".join("%.4f"%x for x in fm))
ok(min(fm)>1/46 and not rule(fm,1/46),"massless field does not pass 1/46"); ok(rule(fm,3.),"PLANTED threshold 3 (> 2.657) is caught: massless field would pass")
fm.append(P4(Fermion(0.),32)); print("   L=32: %.4f (continuum 2.6569)"%fm[-1]); ok(abs(fm[-1]-2.6569)<.08,"lattice massless Majorana tends to the Weyl value")
for nm,cls,hi0 in (("Majorana",Fermion,1e4),("scalar",Boson,1e4)):   # mass tuned to P(L)=1/46: worst admissible case, then doubled
    for L in (2,4,8):
        lo,hi=1e-3,hi0
        for _ in range(60):
            mid=math.sqrt(lo*hi); lo,hi=(mid,hi) if P4(cls(mid),L)>1/46 else (lo,mid)
        th=cls(hi); s0=math.expm1(th.h(L,(2*L,)*3)); s1=math.expm1(th.h(2*L,(4*L,)*3)); ok(P4(th,L)<=1/46 and s1<=90*s0*s0 and s1>0,"%s tuned to P(%d)=1/46: s=%.5f, t at the doubled shape %.3g <= 90 s^2=%.3g; P there %.3g"%(nm,L,s0,s1,90*s0*s0,P4(th,2*L)))
ee=[M*Fermion(0.).om((M,)*3).min() for M in (2,4,8,16,32,64)]; print("   massless lattice Majorana, E_2*M for M=2..64:"," ".join("%.4f"%x for x in ee),"-> pi sqrt3=%.4f"%(math.pi*3**.5)); ok(all(x<y for x,y in zip(ee,ee[1:])),"E_2*M strictly increasing in a massless theory (settles the strict form of 3.2(e))")
eta=lambda t:math.exp(-math.pi*t/12)*np.prod([1-math.exp(-2*math.pi*n*t) for n in range(1,60)]); th3=lambda t:sum(math.exp(-math.pi*t*n*n) for n in range(-30,31)); z2=lambda t:math.log(th3(t)/eta(t))
print("   2D Majorana: P=%.4f D/log2=%.6f"%(2*z2(2)-z2(1),3*z2(1)/math.log(2)))
def tau(x):
    lo,hi=0.,1.; G=(1+x)**4
    if G>=2: return 9.
    for _ in range(80): mid=(lo+hi)/2; lo,hi=(mid,hi) if g(mid)<G else (lo,mid)
    return hi
for d in (2,3,4):
    lo,hi=1e-4,.3
    for _ in range(80):
        mid=(lo+hi)/2; x=mid
        for _ in range(d-1): x=tau(x)
        lo,hi=(mid,hi) if x*x<mid else (lo,mid)
    print("   d=%d recursion fixed point s=%.5f P=%.4f"%(d,lo,2*math.log1p(lo)-math.log1p(lo*lo)))
# planted wrong combinatorial constant
v=sum(x>3/4 for x in r); ok(v>0,"planted constant 3 in p<=4h is violated in %d 4D cases"%v)
# --------------------------------------------------------------------------------------------
print("== E. continuum Weyl and photons")
from numpy.polynomial.legendre import leggauss
X,Wt=leggauss(80)
def casimir(w,ap):    # sum_{n!=0} (+-)^n /|n.w|^4 by theta splitting at t0
    w=np.array(w,float); t0=math.pi/np.prod(w)**(2/3)
    n=np.arange(-14,15)
    def th(t,dual):
        pr=1.
        for x in w:
            pr*= (np.where(n%2,-1.,1.) if ap else 1.*np.ones(29))@np.exp(-t*(n*x)**2) if not dual else math.sqrt(math.pi/t)/x*np.exp(-(math.pi*(n+(.5 if ap else 0))/x)**2/t).sum()
        return pr
    y=np.log(t0)+(X+1)*2.6; I=2.6*sum(q*math.exp(2*z)*(th(math.exp(z),0)-1) for q,z in zip(Wt,y))      # t0..t0 e^5.2
    y=np.log(t0)-(X+1)*4;   J=4*sum(q*math.exp(2*z)*(th(math.exp(z),1)-(0 if ap else math.pi**1.5*math.exp(-1.5*z)/w.prod())) for q,z in zip(Wt,y))
    # int_0^t0 t(theta-1)dt = J + (zero mode, periodic) int t^{-1/2} pi^1.5/V - t0^2/2 ; tail below t0 e^-8 negligible
    return I+J+(0 if ap else math.pi**1.5/w.prod()*2*math.sqrt(t0))-t0**2/2
R=np.arange(-12,13); G=np.array(np.meshgrid(R,R,R,indexing='ij')).reshape(3,-1).T; G0=G[(G!=0).any(1)]
def weyl(a,w):
    w=np.array(w,float); V=w.prod(); k=np.sqrt(((2*np.pi*(G+.5)/w)**2).sum(1)); return -a*V/math.pi**2*casimir(w,True)+2*np.log1p(np.exp(-a*k)).sum()
def phot(a,w,g2):
    w=np.array(w,float); V=w.prod(); k=np.sqrt(((2*np.pi*G0/w)**2).sum(1)); r=a*V/math.pi**2*casimir(w,False)-2*np.log1p(-np.exp(-a*k)).sum(); n=np.arange(-80,81)
    for x in w:
        for c in (g2/2,2*math.pi**2/g2): r+=math.log(np.exp(-a*c*n*n*x*x/V).sum())
    return r
ok(abs(weyl(1,(2,2,2))-weyl(2,(1,2,2)))<1e-8 and abs(weyl(1,(1,1.5,2))-weyl(1.5,(2,1,1)))<1e-8,"Weyl crossing"); ok(abs(weyl(1,(1,1,1))-2/3*math.log(2))<1e-9,"Weyl cube (2/3)log 2 [also exact: 16(1-2^-s)(1-2^(1-s))zeta(s)zeta(s-1) at s=0]")
ok(abs(phot(1,(2,2,2),3.)-phot(2,(1,2,2),3.))<1e-8 and abs(phot(1,(1,1.5,2),1.7)-phot(1.5,(2,1,1),1.7))<1e-7,"photon crossing incl. flux sums")
PW=2*weyl(1,(2,2,2))-weyl(1,(1,1,1)); print("   Weyl P=%.4f D/log2=%.6f ; P*46=%.1f"%(PW,15*weyl(1,(1,1,1))/math.log(2),PW*46))
g=np.geomspace(.3,60,60); pv=[2*phot(1,(2,2,2),x)-phot(1,(1,1,1),x) for x in g]; print("   photon P at g2=0.5, 2pi, 12: %s ; minimum over g2 %.4f at g2=%.2f"%(["%.4f"%(2*phot(1,(2,2,2),x)-phot(1,(1,1,1),x)) for x in (.5,2*math.pi,12)],min(pv),g[int(np.argmin(pv))]))
# levels on the cube, g2=2pi, in units 1/M: E=pi*N + photons
from collections import Counter
cut=13.0; lev=Counter({0:1})
for n in itertools.product(range(-3,4),repeat=3):
    if any(n):
        e=2*math.pi*math.sqrt(sum(x*x for x in n))
        if e<=cut:
            for _ in range(2):
                new=Counter()
                for k,v in lev.items():
                    j=0
                    while k*1e-9+j*e<=cut: new[round((k*1e-9+j*e)*1e9)]+=v; j+=1
                lev=new
fx=Counter(sum(x*x for x in n) for n in itertools.product(range(-2,3),repeat=6)); tot=Counter()
for k,v in lev.items():
    for N,c in fx.items():
        if k*1e-9+math.pi*N<=cut: tot[round(k*1e-9+math.pi*N,5)]+=v*c
cum=0;out=[]
for e in sorted(tot): out.append("E=%.3f for q=%d..%d"%(e,max(cum,1),cum+tot[e]-1)); cum+=tot[e]
print("   photons, g2=2pi:","; ".join(out[1:6]),"; q=1000:",next(o for o in out if int(o.split('..')[1])>=1000))
# --------------------------------------------------------------------------------------------
print("== F. extrapolation lemma and Theorem 3")
import mpmath as mp; mp.mp.dps=50; rng=np.random.default_rng(5); w=0;planted=0
for it in range(250):
    K=int(rng.integers(2,7)); S=sorted(rng.choice(20,K,replace=False).tolist()); m=int(rng.integers(20,45)); z=sorted(set(1-rng.random(K)*10.**(-rng.integers(0,4))))
    M=mp.matrix(K,K); b=mp.matrix(K,1)
    for i in range(K):
        b[i]=mp.mpf(z[i])**m
        for j in range(K): M[i,j]=mp.mpf(z[i])**S[j]
    x=mp.lu_solve(M,b); l=[abs(mp.mpf(1)*mp.fprod(mp.mpf(m-t)/(S[j]-t) for t in S if t!=S[j])) for j in range(K)]
    w=max(w,max(float(abs(x[j])/l[j]) for j in range(K))); planted+=any(abs(x[j])>l[j]*mp.mpf(.9) for j in range(K))
ok(w<=1+1e-12,"lemma 2.3: 250 cases incl. nearly equal bases, largest ratio %.6f (0.9 x bound violated in %d)"%(w,planted))
N=[80,82,86,92,100,108,114,118,120]; L=Fr(0)
for s_ in N:
    l=Fr(240,s_)
    for t_ in N:
        if t_!=s_: l*=Fr(240-t_,abs(s_-t_))
    L+=l
A=1728*(2*L+1); print("   q=2, c=40: Lambda=%.4g log10 A=%.3f E*M=6*3*ln A=%.1f ; old %.1f"%(L,math.log10(A),18*math.log(A),6*16*math.log(3*9**16*1728)))
def lam(q,beta,K):
    j=np.arange(K-1); s=(beta+q)/2+(beta-q)/2*np.cos(np.pi*j/(K-2)); o=[]
    for i in range(K-1): d=np.delete(s,i); o.append(math.log(2*beta/s[i])+np.log((2*beta-d)/np.abs(s[i]-d)).sum())
    o=np.array(o); return o.max()+math.log(np.exp(o-o.max()).sum())
for q in (2,3,8,30,100,1000):
    K=300; a1=lam(q,q+1,K)/K; a2=lam(q,2*q,K)/K; print("   q=%4d ln Lambda/K: B=(q+1)c (as stated) %.2f [ln(4q+6)=%.2f];  B=2qc %.2f ; E*M/(qK): %.1f vs %.1f"%(q,a1,math.log(4*q+6),a2,6*(q+1)/q*a1,12*a2))
print("== G. other statements")
def rank2(M):
    M=[int("".join(map(str,r)),2) for r in M]; r=0
    while M:
        p=M.pop()
        if p: r+=1; hb=p.bit_length()-1; M=[x^p if x>>hb&1 else x for x in M]
    return r
def flat(sd):
    V=int(np.prod(sd)); ix=lambda x:int(np.ravel_multi_index([a%b for a,b in zip(x,sd)],sd)); rows=[]
    for x in itertools.product(*map(range,sd)):
        for i in range(4):
            for j in range(i):
                r=[0]*(4*V)
                for (y,k) in ((x,i),(x,j),(tuple(x[t]+(t==i) for t in range(4)),j),(tuple(x[t]+(t==j) for t in range(4)),i)): r[4*ix(y)+k]^=1
                rows.append(r)
    return 4*V-rank2(rows),V
ok(all(f==V+3 for f,V in map(flat,((2,2,2,2),(2,2,2,4),(2,3,2,4)))),"flat Z_2 fields: 2^(V+3) on three boxes, so Z/c^V=8 with one c")
ps=[8.]*9; e=[1.]
for k in range(1,10): e.append(sum((-1)**(i-1)*e[k-i]*ps[i-1] for i in range(1,k+1))/k)
ok(e[9]==0 and e[8]==1,"eight equal levels: e_9=0, e_8=1")
def gap(n,K):
    Ks=.5*math.asinh(1/math.sinh(2*K)); C=math.cosh(2*K)*math.cosh(2*Ks); f=lambda q: math.acosh(max(1.,C-math.cos(q)))
    return .5*(sum(f((2*j+1)*math.pi/n) for j in range(n))-sum(f(2*math.pi*j/n) for j in range(1,n))-2*(Ks-K))+2*(Ks-K)
print("   critical 2D Ising lattice, E_2*n for n=2,4,..,256:"," ".join("%.6f"%(n*gap(n,Kc)) for n in (2,4,8,16,32,64,128,256)),"pi/4=%.6f"%(math.pi/4))
print("FAILURES:",fails," time %.0f s"%(time.time()-T0))
