"""Program B for CERTIFICATE2.md, independent of A: rational numbers with explicit remainders; free energy in spin space (helical_b); even sets counted from the cubes with numpy;
site maximum by another enumeration (star_max_b). usage: cert2_b.py params.json BIN [key=value ...]"""
import sys,json,os,subprocess,math
from fractions import Fraction as F
from math import isqrt,factorial
import numpy as np
P=json.load(open(sys.argv[1])); BIN=sys.argv[2]; plant=0
for s in sys.argv[3:]:
    k,v=s.split("=")
    if k=="plant": plant=int(v)
    else: P[k]=v
# rational intervals: (lo,hi)
def rnd(x,up,bits=160):
    n=x.numerator<<bits; q=n//x.denominator; return F(q+(1 if up and q*x.denominator!=n else 0),1<<bits)
def ex(x):          # bounds for exp(x), x rational
    k=0; y=F(x)
    while abs(y)>F(1,2): y/=2; k+=1
    s=sum(y**i/factorial(i) for i in range(30)); e=abs(y)**30/factorial(30)*2
    lo,hi=rnd(s-e,0),rnd(s+e,1)
    for _ in range(k): lo,hi=rnd(lo*lo,0),rnd(hi*hi,1)
    return lo,hi
def ln(x):          # bounds for log(x), x>0 rational, |x| near 1 handled by 2^k scaling
    x=F(x); k=0
    if x<F(2,3): a=ln(1/x); return -a[1],-a[0]
    while x>F(3,2): x/=2; k+=1
    def at(y):
        z=(y-1)/(y+1); s=2*sum(z**(2*i+1)/(2*i+1) for i in range(60)); e=abs(z)**121; return s-e,s+e
    a=at(x); b2=at(F(4,3)); b3=at(F(3,2)); l2=(b2[0]+b3[0],b2[1]+b3[1])
    return rnd(a[0]+k*l2[0],0),rnd(a[1]+k*l2[1],1)
def c0(t):
    s=sum((t/2)**(2*k)/(factorial(k)*factorial(k+1)) for k in range(25)); return rnd(s,0),rnd(s+(t/2)**50/factorial(25),1)
def sq_up(x): b=200; return F(isqrt((x.numerator<<(2*b))//x.denominator)+1,1<<b)
# Lemma 2 in rational arithmetic. E|s|^n for the law (2/pi) sqrt(1-s^2) ds: E|s| = 4/(3 pi), E|s|^(n+2) = E|s|^n (n+1)/(n+4)
PI=(F(314159265358979323846,10**20),F(314159265358979323847,10**20))
def odd(coef):       # bounds for sum_k coef(k) E|s|^(2k+1), coef >= 0
    e=F(4,3); t=F(0)
    for k in range(16): t+=coef(k)*e; e*=F(2*k+2,2*k+5)
    return t/PI[1],t/PI[0]
def dat(m,c,n2,top):
    r=sq_up(n2-m[0]**2); return rnd(m[1],1),r,max(rnd(max(abs(c[0]),abs(c[1]))/3,1),r/5),rnd(max(top-m[0],m[1]),1)
def up(x): return rnd(x,1)
def dn(x): return rnd(x,0)
def fint(b):
    """bounds for int |f_i| and int |f_i| 4 s^2 at coupling b, from the moments J_n = int_0^a s^(2n) sqrt(1-s^2) ds, a = the zero of f_i up to 2^-60"""
    c=c0(b); f=lambda s:(sum((b*s)**(2*n)/factorial(2*n) for n in range(14)))
    lo,hi=F(0),F(1)
    for _ in range(60):
        m=(lo+hi)/2
        if f(m)<c[0]: lo=m
        else: hi=m
    a=lo; r=1-a*a; q1=sq_up(r); q0=q1-F(1,2**198)                                 # q0 <= sqrt(1-a^2) <= q1
    t=a; asn=F(0)
    for n in range(100): asn+=up(t/(2*n+1)); t=up(t*a*a*F(2*n+1,2*n+2))
    asn=(dn(asn-F(1,2**140)),up(asn+F(1,2**140)))
    J=[((a*q0+asn[0])/2,(a*q1+asn[1])/2)]
    for n in range(1,17): J.append((dn((-a**(2*n-1)*r*q1+(2*n-1)*J[-1][0])/(2*n+2)),up((-a**(2*n-1)*r*q0+(2*n-1)*J[-1][1])/(2*n+2))))
    C=[b**(2*n)/factorial(2*n) for n in range(15)]; tail=F(1,10**25)
    def part(k):    # - int_0^a f_i s^(2k) sqrt(1-s^2) ds
        return J[k][0]-(sum(C[n]*J[n+k][1] for n in range(15))+tail)/c[0], J[k][1]-sum(C[n]*J[n+k][0] for n in range(15))/c[1]
    p0,p1=part(0),part(1); d=F(1,2**50)                                             # d covers the error in the zero
    m=(8*p0[0]/PI[1]-d,8*p0[1]/PI[0]+d)
    ev=[F(1,4)]                                                                    # E s^(2n+2)
    for n in range(1,16): ev.append(ev[-1]*F(2*n+1,2*n+4))
    tot=(4*sum(C[n]*ev[n] for n in range(15))/c[1]-1,4*(sum(C[n]*ev[n] for n in range(15))+tail)/c[0]-1)   # int f_i 4 s^2
    w=(tot[0]+32*p1[0]/PI[1]-d,tot[1]+32*p1[1]/PI[0]+d)
    return (dn(m[0]),up(m[1])),(dn(w[0]-m[1]),up(w[1]-m[0]))
def ser(n,z):      # bounds for the Bessel function I_n(z), 0 < z <= 1
    s=sum((z/2)**(2*k+n)/(factorial(k)*factorial(k+n)) for k in range(20)); return dn(s),up(s+F(1,10**30))
def data(ba,bz):   # data valid for every b in [ba,bz]
    ca,cz=c0(ba),c0(bz)
    mh=(odd(lambda k:ba**(2*k+1)/factorial(2*k+1))[0]/ca[1],(odd(lambda k:bz**(2*k+1)/factorial(2*k+1))[1]+F(1,10**30))/cz[0])
    sh=(odd(lambda k:4*ba**(2*k+1)/factorial(2*k+1)*F(2*k+2,2*k+5))[0]/ca[1],(odd(lambda k:4*bz**(2*k+1)/factorial(2*k+1)*F(2*k+2,2*k+5))[1]+F(1,10**30))/cz[0])     # E g_h 4 s^2
    c1h=(sh[0]-mh[1],sh[1]-mh[0])
    (mz,cz1)=fint(bz); (ma,_)=fint(ba) if ba!=bz else (mz,cz1)
    dif=(ex(bz)[1]+ex(-bz)[1])/2/ca[0]-(ex(ba)[0]+ex(-ba)[0])/2/cz[1] if ba!=bz else F(0)
    mi=(ma[0],mz[1]); c1i=(cz1[0]-dif,cz1[1]+dif)
    nh=(c0(2*bz)[1]-1)/2/cz[0]**2; ni=(c0(2*bz)[1]+1)/(2*cz[0]**2)-1; e1,e2=ex(bz),ex(-bz)
    DH=dat(mh,c1h,nh,(e1[1]-e2[0])/2/cz[0]); DI=dat(mi,c1i,ni,max((e1[1]+e2[1])/2/cz[0]-1,1-1/cz[1]))
    b2,b1=ser(3,bz),ser(1,bz); u2=up(b2[1]/b1[0]); r=sq_up(ni)
    DM=(F(1),r,max(u2,r/5),rnd(max((e1[1]+e2[1])/2/ca[0]-1,1-1/cz[1]),1))
    return DH,DI,DM
R=[]
def ck(n,ok,val=""): R.append(bool(ok)); print(("ok   " if ok else "FAIL ")+n,val,flush=True)
b,t,t1,psi1,Pb,pi,pid,wH,rho,rp,nu=[F(str(P[k])) for k in ("b","t","t1","psi1","P","pi","pi_d","wH","rho","rplus","nu")]; T=int(P["T"]); G=P["g"][3]
f8=lambda z:"%.8g"%float(z)
cache=os.path.join(BIN,"psi_b.json"); C=json.load(open(cache)) if os.path.exists(cache) else {}
key="%s %s plant%d"%(P["g"],P["t1"],plant)
if key not in C:
    o=subprocess.run([BIN+"/helical_b"]+[str(x) for x in P["g"]]+["143",str(plant),repr(float(t1))],capture_output=True,text=True).stdout; C[key]=o.split()[-1]; json.dump(C,open(cache,"w"))
ck("E1",F(C[key])<psi1,C[key])
def evensets():
    """number of boundaries of sets of cubes, by size: all cubes with base >= 0 sharing a plaquette with a cube of base 0; and the same without these four"""
    un=lambda i:tuple(int(j==i) for j in range(4)); add=lambda x,y:tuple(p+q for p,q in zip(x,y))
    def bd(x,dirs):
        r=set()
        for i in dirs:
            o=tuple(sorted(j for j in dirs if j!=i)); r|={(x,o),(add(x,un(i)),o)}
        return r
    tri=[(0,1,2),(0,1,3),(0,2,3),(1,2,3)]; o=(0,0,0,0); roots=[bd(o,d) for d in tri]; near=set().union(*roots)
    rest=[]
    for m in range(81):
        x=tuple(m//3**i%3-1 for i in range(4))
        if x!=o and x[::-1]>o[::-1]:
            rest+=[bd(x,d) for d in tri if bd(x,d)&near]
    allp=sorted(set().union(*roots,*rest)); ix={p:i for i,p in enumerate(allp)}; m=len(rest)
    vec=lambda s:(sum(1<<ix[p] for p in s if ix[p]<64),sum(1<<(ix[p]-64) for p in s if ix[p]>=64))
    lo=np.zeros(1,np.uint64); hi=np.zeros(1,np.uint64)
    for s in rest: p,q=vec(s); lo=np.concatenate([lo,lo^np.uint64(p)]); hi=np.concatenate([hi,hi^np.uint64(q)])
    def count(p,q): return np.bincount((np.bitwise_count(lo^np.uint64(p))+np.bitwise_count(hi^np.uint64(q))).astype(np.int64),minlength=129)
    B=count(0,0); A=np.zeros(129,np.int64)
    for z in range(16):
        s=set()
        for i in range(4):
            if z>>i&1: s^=roots[i]
        A+=count(*vec(s))
    return [int(z) for z in A],[int(z) for z in B],m,len(allp)
if "poly" not in C: C["poly"]=evensets(); json.dump(C,open(cache,"w"))
A,B,m_,np_=C["poly"]
# relations: A is counted over subsets of cubes; A(0)/B(0) is the number of subsets giving the same boundary
ev=lambda c:sum(z*t**i for i,z in enumerate(c)); RR=(ev(A)/A[0])/(ev(B)/B[0])
D=psi1+(2*G+1)*ln(F(2))[1]/(6*T)-(1-F(4,T))**4*ln(RR)[0]/6
q_=t1/t; Y=Pb*q_**5; k=(1-Y)*(5-20*Y); rhs=Pb*(ex(k*ln(q_)[0])[0]-1)/k
ck("E2",Y<F(1,4) and D<rhs,"%s < %s (%d cubes, %d plaquettes)"%(f8(D),f8(rhs),m_+4,np_))
h=3*Pb; l0,l1=(-ln(1-pi)[1],-ln(1-pi)[0]); be=1-(1-pi)**5; x1,x2,x3=[be**j+h*(1-be**j) for j in (1,2,3)]
d0,d1=-ln(1-pid)[1],-ln(1-pid)[0]
kB=max(x3/2,x2/4)*l1; kH=wH*l1; kX=max(l1/2-kH,l1/4,(l1-kH)/3,kH); kD=max(d1/2-kH,d1/4,(d1-kH)/3,kH)
def covered(open_costs,total): return sum(open_costs)>=total      # every kind of plaquette pays at least its cost
kinds=[([kH,kH,kB,kB],l0*x1),([kH,kB,kB],l0*x2),([kB]*4,l0*x2),([kB,kB],l0*x3),([kX,kX,kH,kH],l0),([kX]*3+[kH],l0),([kX]*4,l0),([kD,kD,kH,kH],d0),([kD]*3+[kH],d0),([kD]*4,d0)]
ck("E3",pid<=pi and kH<=min(kX,kD) and all(covered(*k_) for k_ in kinds),"H %s D %s X %s beta %s"%tuple(map(f8,(kH,kD,kX,kB))))
S=h+15*pi**2*x3; Sn=S-12*t**6*(1-25*Pb-48*pi*x3); ck("E4",rp-1>rho**10*Sn,"%s < %s"%(f8(rho**10*Sn),f8(rp-1)))
en=ex(nu/4)[1]; r1=up(rho*en); Zc=sum((n+1)**2*((b/2)**n/factorial(n+1))**6 for n in range(1,12))+F(1,10**30)
pw=r1**10; top=F(0)
for m in range(10,600): top=max(top,(2*m-1)*pw); pw=up(pw*r1)
q=132*Zc*rp**12*en**6+Sn*top; ck("E5",r1*1201<1199 and q<1,"q = "+f8(q))
Dd=64*F(T)**4*rp*2*S/(1-q)*ex(-nu*(F(T,2)-1))[1]; ck("E6",Dd<F(P["Dmax"]) and nu*T/2>4,f8(Dd))
def closed(nmax):
    """closed connected sets of at most nmax plaquettes containing one given plaquette, by breadth-first completion of the smallest link of valence one"""
    U=np.eye(4,dtype=int); key=lambda x:tuple(int(z) for z in x)
    def border(p): x,i,j=p; x=np.array(x); return ((key(x),i),(key(x+U[i]),j),(key(x+U[j]),i),(key(x),j))
    def star_(l):
        x,i=l; x=np.array(x); return [(key(x-s*U[j]),min(i,j),max(i,j)) for j in range(4) if j!=i for s in (0,1)]
    B_={}; S_={}; level={frozenset([((0,0,0,0),2,3)])}; good=set()
    for size in range(1,nmax+1):
        nxt=set()
        for g in level:
            val={}
            for p in g:
                if p not in B_: B_[p]=border(p)
                for l in B_[p]: val[l]=val.get(l,0)+1
            odd=sorted(l for l,c in val.items() if c==1)
            if not odd: good.add(g)
            if size<nmax and len(odd)<=4*(nmax-size):
                for l in (odd[-1:] or list(val)):
                    if l not in S_: S_[l]=star_(l)
                    for p in S_[l]:
                        if p not in g: nxt.add(g|{p})
        level=nxt
    return [len(g) for g in good]
if P.get("skip_small")!="1": z=closed(9); ck("E7",z==[6,6,6,6],z)
bq=b; a=bq-F(1,3000); Dt=data(a,bq); le=lambda X,Y:all(x<=y for u,v in zip(X,Y) for x,y in zip(u,v)); z=a; step=F(1,1500); n=1; b0=F(1,5); fine=True
while z>b0 and fine:
    y=max(b0,z-step)
    if le(data(y,z),Dt): z=y; n+=1; step*=2
    else: step/=2; fine=step>F(1,10**6)
cb,cb2=c0(b0),c0(2*b0); sh=(ex(b0)[1]-ex(-b0)[0])/2; ch=(ex(b0)[1]+ex(-b0)[1])/2-1; rh=sq_up((cb2[1]-1)/2); ri=sq_up((cb2[1]+1)/(2*cb[0]**2)-1)
ck("E8a",fine and le([(sh,rh,rh/3,sh),(ch,ri,ri/3,ch),(F(1),ri,ri/3,ch)],Dt) and ex(bq)[1]<2,"%d intervals"%n)
TRI=[(0,1,3),(0,2,4),(1,2,5),(3,4,5)]; CYC=[(0,3,5,2),(0,4,5,1),(1,3,4,2)]
def site(ty):      # edges of K4: 01 02 03 12 13 23 = 0..5; labels 0 none, 1 h, 2 i, 3 merged
    D=[None if c==0 else Dt[c-1] for c in ty]; on=[e for e in range(6) if D[e]]
    def rest(a):
        r=F(1)
        for e in on:
            if e not in a: r*=D[e][0]
        return r
    s=rest(())
    for a in TRI:
        if all(D[e] for e in a): s+=rest(a)*min(D[a[i]][2]*D[a[i-1]][1]*D[a[i-2]][1] for i in range(3))
    for a in CYC:
        if all(D[e] for e in a):
            v=[]
            for i in range(4):
                for j in range(i):
                    w=F(1)
                    for y in range(4): w*=D[a[y]][1 if y in (i,j) else 2]
                    v.append(w)
            s+=rest(a)*min(v)
    for m in range(6):
        a=[e for e in range(6) if e!=m]
        if all(D[e] for e in a):
            hub=5-m; w=D[hub][3]
            for tr in TRI:
                if hub in tr: x,y=[e for e in tr if e!=hub]; w*=min(D[x][1]*D[y][2],D[x][2]*D[y][1])
            s+=rest(a)*w
    if len(on)==6:
        w=F(1)
        for e in on: w*=D[e][1]
        s+=w
    return s
PAIR=[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]
def perms(l): return [[]] if not l else [[x]+r for x in l for r in perms([y for y in l if y!=x])]
IM=[[PAIR.index((min(g[a],g[c]),max(g[a],g[c]))) for a,c in PAIR] for g in perms([0,1,2,3])]
fu=lambda z:math.nextafter(float(z),math.inf); fd=lambda z:math.nextafter(float(z),-math.inf)
memo={}; tab=[]
for n in range(4096):
    ty=[n//4**k%4 for k in range(6)]; rep=max(tuple(ty[e] for e in g) for g in IM)
    if rep not in memo: memo[rep]=fu(ln(up(site(rep)))[1])
    tab.append(memo[rep])
if P.get("skip_site")!="1":
    inp=[fd(ln(t)[0]),fd(ln(pi)[0]),fd(ln(pid)[0]),fu(kH),fu(kD),fu(kX),fu(kB),fu(Pb),fu(ln(rp)[1]),fd((1-F(1,T))**4)]+tab
    o=subprocess.run([BIN+"/star_max_b"],input=" ".join(map(repr,inp)),capture_output=True,text=True).stdout.split()
    lim=ln(rho)[0]-38*ln((ex(b)[1]+ex(-b)[1])/2)[1]/T
    ck("E8b",F(o[1])+F(1,10**9)<lim,"max %s < %.9f (%s types)"%(o[1],float(lim),o[3]))
print("RESULT","PASS" if all(R) else "REJECT","b =",P["b"],"T =",T)
