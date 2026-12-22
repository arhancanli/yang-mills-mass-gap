"""Independent check for the referee report on TRANSFER.md. Written from scratch;
the author's check_transfer.py was not opened. One process, about a minute."""
import math, itertools, time
from fractions import Fraction as Q
import numpy as np, mpmath as mp
t0=time.time(); bad=0
def say(ok,name,val=''):
    global bad
    bad+= (not ok); print(('OK  ' if ok else 'FAIL'),name,val,flush=True)

# ---------- 1. constants, exact rational arithmetic ----------
def step(u): return 2*u*(1+2*u)
def expQ(x,n=30):
    s=Q(0);t=Q(1)
    for k in range(n): s+=t; t=t*x/(k+1)
    return s, s+2*t                      # lower, upper for 0<=x<=1
s0=Q(1,90); s1=step(s0); s2=step(s1); s3=step(s2)
say(s2<Q(6,100) and (s3/s0)**2<=90,'three steps, square of factor',(float(s1),float(s2),float(s3),float((s3/s0)**2)))
u=Q(6,100); L=2-4*u-u*u; Rr=(2+4*u)**2*(4*u+6*u**2+4*u**3+u**4)
say(L>=Rr and 2*u+4*u*u<=1,'polynomial at u=0.06',(float(L),float(Rr)))
say(expQ(Q(64,100))[1]-1<=Q(9,10),'exp(0.64)-1 <= 0.9',float(expQ(Q(64,100))[1]-1))
def sigma(P,trial):                      # is sigma<=trial forced?
    c=expQ(P)[1]-1; return 2*trial/(1+trial**2)>=c
for P,tr,m in ((Q(1,46),Q(10990,10**6),Q(109,10**4)),(Q(1,2**13),Q(6104,10**8),Q(52,10))):
    ok=sigma(P,tr) and tr<=Q(1,90); x=90*tr
    lo=-math.log(float(x)); say(ok and lo>=float(m),'P=%.3g: 90 sigma, log(1/(90 sigma))'%float(P),(float(x),round(lo,5)))
def parts(n,mx=None):
    mx=mx or n
    if n==0: yield (); return
    for k in range(min(n,mx),0,-1):
        for r in parts(n-k,k): yield (k,)+r
def K(q):
    S=0
    for nu in parts(q+1):
        pr=1
        for c in set(nu): pr*=math.comb(q-1+nu.count(c),nu.count(c))
        S+=pr
    return S
tab=[]
for q in (1,2,3):
    k=K(q);B=q+k-1; tab.append((q,k,B,round(math.log10(3)+B*math.log10(9)+(q+1)*math.log10(2*q*(q+1)),1)))
say(tab==[(1,2,2,3.6),(2,10,11,14.2),(3,51,53,56.6)],'q,K,B,log10 A',tab)

# ---------- 2. exactly solvable positive symmetric torus systems ----------
def modes(w):
    g=np.meshgrid(*[2-2*np.cos(2*np.pi*np.arange(n)/n) for n in w],indexing='ij'); return sum(g).ravel()
def h_mass(n,w,mu):                      # h(n;w) of the massive lattice scalar: -sum log(1-e^{-n om})
    om=np.arccosh(1+(modes(w)+mu*mu)/2); return -np.log1p(-np.exp(-n*om)).sum()
def logZ_mass(n,w,mu):
    om=np.arccosh(1+(modes(w)+mu*mu)/2); return -(n*om/2).sum()-np.log1p(-np.exp(-n*om)).sum()
th=lambda c: 1+2*np.exp(-c*np.arange(1,4000)**2.).sum()
def spec_gold(n,w,f2):                   # 4D compact scalar, spectral form: phonons x rotor x spatial windings
    lam=modes(w); om=np.arccosh(1+lam/2); om=np.sort(om)[1:]; V=np.prod(w)
    e0=-om.sum()/2
    return e0, -np.log1p(-np.exp(-n*om)).sum()+math.log(th(n/(2*f2*V)))+sum(math.log(th(2*np.pi**2*f2*n*V/l**2)) for l in w)
def sym_gold(ns,f2):                     # the same Z written symmetrically in the four sides
    lam=np.sort(modes(ns))[1:]; V=np.prod(ns)
    return .5*math.log(2*math.pi*f2*V)-.5*np.log(lam).sum()+sum(math.log(th(2*np.pi**2*f2*V/l**2)) for l in ns)
err=0
for ns in ((2,3,4,5),(3,3,2,6),(4,2,2,5)):
    for f2 in (.03,.3,2.):
        for p in itertools.permutations(ns):
            e,h=spec_gold(p[0],p[1:],f2); err=max(err,abs(p[0]*e+h-sym_gold(ns,f2)))
say(err<1e-10,'gapless system: trace of a positive operator in every direction, symmetric; error','%.1e'%err)
def P_gold(n,f2):
    w=(2*n,)*3; return 2*spec_gold(n,w,f2)[1]-spec_gold(2*n,w,f2)[1]
f2s=np.exp(np.linspace(math.log(1e-4),math.log(1e2),121))
mn=min((P_gold(n,f/n**2),n,f/n**2) for n in (2,3,4,6,8) for f in f2s)
say(mn[0]>1/46,'PLANTED continuous spectrum down to 0: smallest P(n), n, f^2 (never <= 1/46)',tuple(round(float(x),4) for x in mn))
print('     so ANY valid threshold for the box (2n)^3 x n lies below',round(float(mn[0]),4))
# physical gap goes to zero as the period grows
print('     its gap on M^3 (M=8,16,32), f^2=.1:',[round(float(min(np.sort(np.arccosh(1+modes((M,)*3)/2))[1],1/(2*.1*M**3),2*np.pi**2*.1*M)),5) for M in (8,16,32)])

# massive scalar: certification never exceeds the true gap; (3.2),(3.3); Lemma 3.2 with unequal real shapes
r32=0;r33=0;cert=0;npass=0;rl=0
def t(n,w,mu): return math.expm1(h_mass(n,w,mu))
for n in (2,3,4):
    for mu in np.arange(.6,4.01,.1):
        w=(2*n,)*3; P=2*h_mass(n,w,mu)-h_mass(2*n,w,mu); s=t(n,w,mu); gap=math.acosh(1+mu*mu/2)
        if P<=1/46:
            npass+=1; cert=max(cert,.0109/n/gap, (5.2/n/gap if P<=2**-13 else 0))
            r32=max(r32,t(2*n,(4*n,)*3,mu)*90/(90*s)**2)
            for M in range(2*n,8*n,max(1,n//2)):
                k=0
                while M>=4*2**k*n: k+=1
                x=(90*s)**(2**k)
                if x<=.9: r33=max(r33,t(2**k*n,(M,)*3,mu)/x)
for L0 in (2,3,4):
    for mu in (.02,.1,.4,1.,2.):
        for v in range(2*L0,6*L0+1):
            for wp in ((2,3),(4,4),(2,7)):
                p=2*h_mass(L0,(v,)+wp,mu)-h_mass(2*L0,(v,)+wp,mu); rl=max(rl,p/(v/L0*h_mass(L0,(2*L0,)+wp,mu)))
for f2 in (.01,.05,.2,1.):
    for L0 in (2,3):
        for v in range(2*L0,6*L0+1):
            hh=lambda n,w: spec_gold(n,w,f2)[1]
            p=2*hh(L0,(v,2,5))-hh(2*L0,(v,2,5)); rl=max(rl,p/(v/L0*hh(L0,(2*L0,2,5))))
say(r32<=1 and r33<=1 and cert<=1,'massive scalar: cases passing the test, ratios (3.2),(3.3), certified/true gap',(npass,round(r32,4),round(r33,4),round(cert,3)))
say(rl<=1+1e-12,'Lemma 3.2 on massive and gapless systems, largest ratio',round(rl,5))

# PLANTED WRONG STATEMENT: test at one period only. mass mu(R) -> 0
n=4; mus={R:3.0*(8/R)**1.0 for R in (8,64,1024,16384)}
Ps={R:2*h_mass(n,(8,)*3,m)-h_mass(8,(8,)*3,m) for R,m in mus.items()}
g=math.acosh(1+mus[16384]**2/2)
say(Ps[8]<=1/46 and g<.0109/n and all(Ps[R]>1/46 for R in (64,1024)),'PLANTED: "one period R suffices" is false (P at R=8,64,16384; gap at 16384, claimed 0.0109/4)',(round(float(Ps[8]),6),round(float(Ps[64]),2),round(float(Ps[16384]),2),round(g,5)))

# 2D SU(2), exact characters: Z(n1,n2)=sum_j c_j^{n1 n2}, c_j=e^{-b} 2 I_{2j+1}(b)/b
mp.mp.dps=40
def c2(b):
    v=[2*mp.besseli(k,b)/b for k in range(1,40)]; return [x/v[0] for x in v[1:]]
# independent check of c_j by Weyl integration
b=mp.mpf(3); I=lambda k: mp.quad(lambda a: 2/mp.pi*mp.sin(a)**2*mp.exp(b*mp.cos(a))*mp.sin(k*a)/mp.sin(a),[0,mp.pi])/k
e1=max(abs(I(k)-2*mp.besseli(k,b)/b) for k in (1,2,3))
r2=0;cc=0;np2=0
for b in (1,2,5,20,80,320):
    c=c2(mp.mpf(b)); T=lambda n,l: sum(x**(n*l) for x in c); H=lambda n,l: mp.log1p(T(n,l))
    for L0 in range(2,13):
        for v in range(2*L0,4*L0+1):
            r2=max(r2,(2*H(L0,v)-H(2*L0,v))/(mp.mpf(v)/L0*H(L0,2*L0)))
        P=2*H(L0,2*L0)-H(2*L0,2*L0)
        if P<=mp.mpf(1)/46:
            np2+=1; s=T(L0,2*L0)
            for M in range(2*L0,4*L0):
                cc=max(cc,T(L0,M)/(90*s), c[0]**(M)/(90*s)**(mp.mpf(1)/L0))
say(e1<1e-25 and r2<=1 and cc<=1,'2D SU(2): character check, Lemma 3.2 ratio, cases passing P<=1/46, (3.3) ratio',(mp.nstr(e1,2),mp.nstr(r2,5),np2,mp.nstr(cc,4)))

# ---------- 3. (L4), high precision, real m ----------
rng=np.random.default_rng(5); mp.mp.dps=60; worst=0; half=0
def lam(z,s,m):
    A=mp.matrix(len(s),len(s))
    for i in range(len(s)):
        for j in range(len(s)): A[i,j]=z[i]**s[j]
    return mp.lu_solve(A,mp.matrix([x**m for x in z]))
for trial in range(120):
    k=int(rng.integers(1,8)); s=sorted(mp.mpf(float(x)) for x in rng.uniform(.2,9,k)); m=s[-1]+mp.mpf(float(rng.uniform(.05,8)))
    if k>1 and min(s[i+1]-s[i] for i in range(k-1))<.05: continue
    sc=float(rng.choice([1,.1,.01])); mu=np.sort(rng.uniform(0,3,k))*sc
    if k>1 and np.diff(mu).min()<1e-3*sc: continue
    l=lam([mp.exp(-mp.mpf(float(x))) for x in mu],s,m)
    for j in range(k):
        lj=mp.fprod((m-s[i])/(s[j]-s[i]) for i in range(k) if i!=j); r=abs(l[j]/lj); worst=max(worst,r); half=max(half,2*r)
say(worst<=1 and half>1,'(L4): max |lambda_j|/|l_j(m)|; half the constant would fail',(mp.nstr(worst,6),mp.nstr(half,4)))
# PLANTED: one node too few. Phi vanishes at K-1 nodes but not at m.
z=[mp.mpf(x) for x in ('.9','.6','.3')]; A=mp.matrix(2,2); 
for i,sn in enumerate((2,3)):
    for j in range(2): A[i,j]=z[j]**sn
C=mp.lu_solve(A,mp.matrix([-z[2]**2,-z[2]**3])); Phi=lambda s: C[0]*z[0]**s+C[1]*z[1]**s+z[2]**s
say(abs(Phi(2))+abs(Phi(3))<1e-50 and abs(Phi(5))>1e-3,'PLANTED: K-1 nodes do not control Phi(m)',mp.nstr(abs(Phi(5)),4))

# ---------- 4. q=2 system: two phases plus massive modes; Step Lemma quantities at real ratio ----------
def logZ2(n,w,p):                        # direct sum over two phases with bulk energies f and masses mu
    V=n*np.prod(w); return [mp.mpf(float(f))*int(V)+mp.mpf(float(logZ_mass(n,w,mu))) for f,mu in p]
mp.mp.dps=30
def spec2(w,p,cut=1e-26,L=1):            # x=lambda^L sorted, by enumeration of low excitations
    out=[]
    for f,mu in p:
        om=np.sort(np.arccosh(1+(modes(w)+mu*mu)/2)); e=f*np.prod(w)-om.sum()/2
        lv=[0.]
        for o in om:
            new=lv
            while True:
                new=[a+o for a in new if (a+o)*L<14]
                if not new: break
                lv=lv+new
        out+= [ (e-a)*L for a in lv]
    out=np.sort(out)[::-1]; return out
def Rq(x,q):
    x=np.exp(x-x[0]); e=np.zeros(q+2); e[0]=1
    for y in x:
        for k in range(q+1,0,-1): e[k]+=e[k-1]*y
    return e[q+1]
ph=[(0.,5.),(0.,5.)]; L0=2
rho=max(Rq(spec2((c*L0,2,2),ph,L=L0),2) for c in range(1,5)); big=max(Rq(spec2((v,2,2),ph,L=L0),2) for v in range(9,15))
one=Rq(spec2((4,4,4),ph,L=4),1); x4=spec2((9,2,2),ph,L=L0)
say(big<=3*9**11*12**3*rho and one>.5 and Rq(2*x4,2)<=Rq(x4,2)**2,'q=2, two equal phases: R_2 on nodes, R_2 at odd sides (real ratios), R_1 stays large',('%.2e'%rho,'%.2e'%big,round(float(one),3)))

# ---------- 5. Lemma A, Lemma B, bound (6.2) ----------
rng=np.random.default_rng(11); wa=wb=wc=0; k2=0
for tr in range(4000):
    d=int(rng.integers(2,9)); q=int(rng.integers(1,min(d,4))); M=int(rng.integers(9,60)); w=int(rng.integers(1,3))
    r=np.concatenate(([1.],np.sort(rng.uniform(0,1,d-1))[::-1])); 
    if q>1: r[1:q]=1-rng.exponential(.02,q-1).clip(0,.9); r[:q]=np.sort(r[:q])[::-1]; r[q:]*=r[q-1]
    X=rng.normal(size=(d,d))+1j*rng.normal(size=(d,d)); X*=10**rng.uniform(-3,3,size=(d,d))
    X=X*(r[None,:]**w)*1.0; Zp=(r**M).sum(); kap=Zp-1
    tr1=lambda Y,W: (r**(M-W)*np.diag(Y)).sum()/Zp
    om=tr1(X,w); omGG=(r**(M-2*w)*(abs(X)**2).sum(0)).sum()/Zp; var=omGG-abs(om)**2
    wa=max(wa,abs(om-X[0,0])**2/(kap*var+1e-300)) if kap*var>1e-250 else wa
    k2=max(k2,abs(om-X[0,0])**2/(kap**2*var+1e-300)) if kap**2*var>1e-250 else k2
    Y=rng.normal(size=(d,d)); a=X[:,0].copy(); bb=Y[:,0].copy(); a[0]=0; bb[0]=0; s1=int(rng.integers(0,3)); s=s1+int(rng.integers(0,5)); rr=r[1]
    lhs=abs((a.conj()*r**s*bb).sum()); rhs=rr**(s-s1)*math.sqrt((abs(a)**2*r**s1).sum()*(abs(bb)**2*r**s1).sum())
    if rhs>1e-200: wb=max(wb,lhs/rhs)
    # (6.2): a_N=1, R=M
    sig=int(rng.integers(1,3)); W=2*w+sig
    if M>=2*W+1:
        with np.errstate(divide='ignore'): eps=-np.log(r)
        I=[i for i in range(q) if eps[i]<=M**-.5]; mq=eps[q] if q<d else 50.
        kq=(r[q:]**M).sum(); T=(r[None,:]**(M-2*w-sig))*(r[:,None]**sig)*abs(X)**2/Zp   # T[j,i]
        full=T.sum(); main=T[:q][:,I].sum(); Yop=X.conj().T@(r[:,None]**sig*X); oQ=(r**(M-2*W)*(abs(Yop)**2).sum(0)).sum()/Zp
        b=math.sqrt(kq+q*math.exp(-M**.5))*math.sqrt(oQ)+math.exp(sig/M**.5-mq*sig)*omGG
        wc=max(wc,(full-main)/b)
x=np.array([1.,.7]);M=9; Zp=1+.7**M; G=np.array([2.,-1.]); om=(x**M*G).sum()/Zp; v=(x**M*G*G).sum()/Zp-om**2
say(wa<=1+1e-9 and wb<=1+1e-9 and wc<=1+1e-9,'Lemma A, Lemma B, error bound in (6.2): largest ratios',tuple(round(float(z),4) for z in (wa,wb,wc)))
say(abs((om-2)**2/(.7**M*v)-1)<1e-9 and k2>1,'Lemma A is an equality for a two-level example; PLANTED kappa^2 is violated',round(float(k2),2))
print('RESULT','OK' if not bad else 'FAIL %d'%bad,'time %.0f s'%(time.time()-t0))
