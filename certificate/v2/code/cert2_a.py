"""Program A for CERTIFICATE2.md: checks (E1)-(E9) in ball arithmetic (python-flint, 200 bits). usage: cert2_a.py params.json BIN [key=value ...]
BIN = folder with the compiled helpers (helical_a, even_sets_a, star_max_a); eigenvalue bounds are cached in BIN/psi_a.json."""
import sys,json,subprocess,os,itertools,math
from fractions import Fraction as F
from flint import arb,acb,fmpq,ctx
ctx.prec=200
P=json.load(open(sys.argv[1])); BIN=sys.argv[2]; plant=0
for s in sys.argv[3:]:
    k,v=s.split("="); 
    if k=="plant": plant=int(v)
    else: P[k]=v
def A_(s): f=F(str(s)); return arb(fmpq(f.numerator,f.denominator))
b,t,t1,psi1,Pb,pi,pid,wH,rho,rp,nu=[A_(P[k]) for k in ("b","t","t1","psi1","P","pi","pi_d","wH","rho","rplus","nu")]; T=int(P["T"]); L=arb(T); G=P["g"][3]
R=[]
def ck(n,ok,val=""): R.append(bool(ok)); print(("ok   " if ok else "FAIL ")+n,val,flush=True)
s_=lambda x:x.str(8,radius=False)
fup=lambda x:math.nextafter(float(x.upper()),math.inf); fdn=lambda x:math.nextafter(float(x.lower()),-math.inf)
# E1
cache=os.path.join(BIN,"psi_a.json"); C=json.load(open(cache)) if os.path.exists(cache) else {}
key="%s %s plant%d"%(P["g"],P["t1"],plant)
if key not in C:
    o=subprocess.run([BIN+"/helical_a"]+[str(x) for x in P["g"]]+["154",str(plant),repr(float(F(P["t1"])))],capture_output=True,text=True).stdout; C[key]=o.split()[-1]; json.dump(C,open(cache,"w"))
ck("E1 free energy of the helical torus at t1 <= psi1",A_(C[key])<psi1,C[key])
# E2
pol={}
for l in subprocess.run([BIN+"/even_sets_a"],capture_output=True,text=True).stdout.splitlines():
    h,r=l.split(" :"); pol[h[0]]=[tuple(map(int,x.split(":"))) for x in r.split()]
ev=lambda k:sum((c*t**e for e,c in pol[k]),arb(0)); RR=ev("A")/ev("B")
D=psi1+(2*G+1)*arb(2).log()/(6*L)-(1-4/L)**4*RR.log()/6
q_=t1/t; Y=Pb*q_**5; k=(1-Y)*(5-20*Y)
ck("E2 P <= Pbar",Y<arb(1)/4 and D<Pb*(q_**k-1)/k,"difference %s < %s, log R = %s"%(s_(D),s_(Pb*(q_**k-1)/k),s_(RR.log())))
# E3
h=3*Pb; ell=-(1-pi).log(); be=1-(1-pi)**5; x=[None]+[be**j+h*(1-be**j) for j in (1,2,3)]
mx=lambda *a:max(a,key=lambda z:float(z.mid()))
ed=-(1-pid).log(); bb=arb((ell*mx(x[3]/2,x[2]/4)).upper()); aH=arb((wH*ell).upper())
aX=arb(mx(ell/2-aH,ell/4,(ell-aH)/3,aH).upper()); aD=arb(mx(ed/2-aH,ed/4,(ed-aH)/3,aH).upper()); g=lambda u,v:bool(u>=v.lower())
ck("E3 local costs",bool(pid<=pi) and aX>=aH and aD>=aH and g(2*(aH+bb),ell*x[1]) and g(aH+2*bb,ell*x[2]) and g(4*bb,ell*x[2]) and g(2*bb,ell*x[3]) and g(2*aX+2*aH,ell) and g(3*aX+aH,ell) and g(4*aX,ell)
   and g(2*aD+2*aH,ed) and g(3*aD+aH,ed) and g(4*aD,ed),"alpha_H %s alpha_D %s alpha_X %s beta %s"%(s_(aH),s_(aD),s_(aX),s_(bb)))
# E4-E7
S=h+15*pi**2*x[3]; Sn=S-12*t**6*(1-25*Pb-48*pi*x[3])
ck("E4 rplus - 1 >= rho^10 S_n",rp-1>rho**10*Sn,"S %s S_n %s, %s < %s"%(s_(S),s_(Sn),s_(rho**10*Sn),s_(rp-1)))
Zc=sum(((n+1)**2*((b/2)**n/math.factorial(n+1))**6 for n in range(1,30)),arb(0))+arb(10)**-30
r1=rho*(nu/4).exp(); top=mx(*[(2*m-1)*r1**m for m in range(10,600)]); dec=bool(r1*1201<1199)
q=132*Zc*rp**12*(3*nu/2).exp()+Sn*arb(top.upper()); ck("E5 contraction q < 1",dec and q<1 and r1<1,"cubes %s, q = %s"%(s_(132*Zc*rp**12*(3*nu/2).exp()),s_(q)))
Dd=64*L**4*rp*2*S/(1-q)*(-nu*(L/2-1)).exp(); ck("E6 |D(T;b)| <= bound",Dd<A_(P["Dmax"]) and nu*L/2>4,Dd.str(5,radius=False)+" < "+P["Dmax"])
# E7: closed sets with at most nine plaquettes
def small(nmax):
    pl=[(i,j) for i in range(4) for j in range(i+1,4)]
    e=lambda x,i:tuple(x[a]+(a==i) for a in range(4))
    lk=lambda p:[(p[0],p[1]),(e(p[0],p[1]),p[2]),(e(p[0],p[2]),p[1]),(p[0],p[2])]
    def at(l):
        x,i=l; r=[]
        for j in range(4):
            if j!=i:
                for y in (x,tuple(x[a]-(a==j) for a in range(4))): r.append((y,min(i,j),max(i,j)))
        return r
    seen=set(); found=set(); st=[frozenset([((0,0,0,0),0,1)])]
    while st:
        g=st.pop()
        if g in seen: continue
        seen.add(g); c={}
        for p in g:
            for l in lk(p): c[l]=c.get(l,0)+1
        d=[l for l in c if c[l]==1]
        if not d: found.add(g)
        if len(g)==nmax or len(d)>4*(nmax-len(g)): continue
        for l in ([min(d)] if d else list(c)):
            for p in at(l):
                if p not in g: st.append(g|{p})
    return sorted(len(g) for g in found),len(seen)
if P.get("skip_small")!="1": z,ns=small(9); ck("E7 closed sets of at most 9 plaquettes through a plaquette: the four cubes",z==[6]*4,"%s, %d nodes"%(z,ns))
# E8: single-site data for |f_h|, |f_i|, and the merged factor, valid on [ba,bz]
def c0(z): return 2*z.bessel_i(arb(1))/z
pi_=arb.pi(); tol=arb(2)**-60
def integ(f,lo,hi): return acb.integral(lambda z,_:f(z),acb(lo),acb(hi),rel_tol=tol,abs_tol=tol).real*4/pi_
up=lambda z:arb(z.upper()); dn=lambda z:arb(z.lower())
def moments(z):
    c=c0(z); one=lambda c_:acb(1); four=lambda c_:4*c_*c_
    gh=lambda w:integ(lambda a:(acb(z)*a.cos()).sinh()/acb(c)*a.sin()**2*w(a.cos()),arb(0),pi_/2)
    cut=(c.acosh()/z).acos()
    def fi(w):
        f=lambda a:((acb(z)*a.cos()).cosh()/acb(c)-1)*a.sin()**2*w(a.cos()); return integ(f,arb(0),cut)-integ(f,cut,pi_/2)
    return c,gh(one),gh(four),fi(one),fi(four),(c0(2*z)-1)/2/c**2,(c0(2*z)+1)/(2*c**2)-1,z.bessel_i(arb(3))/z.bessel_i(arb(1))
memo={}
def mom(z):
    if z not in memo: memo[z]=moments(arb(fmpq(z.numerator,z.denominator)))
    return memo[z]
def data(a,z):
    ca,ha,fa,ia,_,_,_,_=mom(a); cz,hz,fz,iz,jz,n2h,n2i,u2=mom(z); ba,bz=[arb(fmpq(y.numerator,y.denominator)) for y in (a,z)]
    dif=bz.cosh()/ca-ba.cosh()/cz
    def dat(m0,m1,c1,n2,tp): r=up((n2-dn(m0)**2).sqrt()); return [up(m1),r,up(mx(up(c1/3),r/5)),up(mx(up(tp-dn(m0)),up(m1)))]
    DH=dat(ha,hz,mx(up(abs(fz-ha)),up(abs(fa-hz))),n2h,bz.sinh()/cz)
    DI=dat(ia,iz,up(abs(jz-iz)+dif),n2i,mx(up(bz.cosh()/cz-1),up(1-1/cz)))
    r=up(n2i.sqrt()); return DH,DI,[arb(1),r,up(mx(up(u2),r/5)),up(mx(up(bz.cosh()/ca-1),up(1-1/cz)))]
bq=F(P["b"]); a=bq-F(1,4000); Dt=data(a,bq); le=lambda X,Y:all(bool(x<=y) for u,v in zip(X,Y) for x,y in zip(u,v))
z=a; step=F(1,1000); n=1; b0=F(1,5); fine=True
while z>b0 and fine:
    y=max(b0,z-step)
    if le(data(y,z),Dt): z=y; n+=1; step*=2
    else: step/=2; fine=step>F(1,10**6)
bb0=arb(fmpq(1,5)); c_=c0(bb0); n2h=(c0(2*bb0)-1)/2; n2i=(c0(2*bb0)+1)/(2*c_**2)-1
low_=[[bb0.sinh(),n2h.sqrt(),n2h.sqrt()/3,bb0.sinh()],[bb0.cosh()-1,n2i.sqrt(),n2i.sqrt()/3,bb0.cosh()-1],[arb(1),n2i.sqrt(),n2i.sqrt()/3,bb0.cosh()-1]]
ck("E8a data at the top interval dominate all smaller couplings",fine and le(low_,Dt) and bool(arb(fmpq(bq.numerator,bq.denominator)).sinh()<1),"%d intervals"%n)
E6=list(itertools.combinations(range(4),2)); SUBS=[]
for r in range(3,7):
    for q1 in itertools.combinations(range(6),r):
        dg=[sum(v in E6[e] for e in q1) for v in range(4)]
        if 1 not in dg: SUBS.append((q1,dg))
def prod(l):
    r=arb(1)
    for y in l: r*=y
    return r
mn=lambda l:min(l,key=lambda y:float(y.mid()))
def Bd(a,dg,D):
    if len(a)==3: return mn([D[a[i]][2]*prod(D[a[j]][1] for j in range(3) if j!=i) for i in range(3)])
    if len(a)==4: return mn([prod(D[e][1] if e in c else D[e][2] for e in a) for c in itertools.combinations(a,2)])
    if len(a)==5:
        hub=[e for e in a if all(dg[v]==3 for v in E6[e])][0]; val=D[hub][3]
        for v in range(4):
            if dg[v]==2: y,w=[e for e in a if e!=hub and v in E6[e]]; val*=mn([D[y][1]*D[w][2],D[y][2]*D[w][1]])
        return val
    return prod(D[e][1] for e in a)
perm=[[E6.index(tuple(sorted((p[u],p[v])))) for u,v in E6] for p in itertools.permutations(range(4))]; val={}; tab=[]
for n in range(4096):
    ty=[n//4**k%4 for k in range(6)]; key=min(tuple(ty[e] for e in p) for p in perm)
    if key not in val:
        D={e:Dt[v-1] for e,v in enumerate(key) if v}; tot=prod(D[e][0] for e in D)
        for a,dg in SUBS:
            if all(e in D for e in a): tot+=prod(D[e][0] for e in D if e not in a)*Bd(a,dg,D)
        val[key]=fup(tot.log())
    tab.append(val[key])
if P.get("skip_site")!="1":
    inp=[fdn(t.log()),fdn(pi.log()),fdn(pid.log()),fup(aH),fup(aD),fup(aX),fup(bb),fup(Pb),fup(rp.log()),fdn((1-1/L)**4)]+tab
    o=subprocess.run([BIN+"/star_max_a"],input=" ".join(map(repr,inp)),capture_output=True,text=True).stdout.split()
    lim=rho.log()-38*b.cosh().log()/L
    ck("E8b site inequality for all closed site types",A_(o[1])+A_("1/1000000000")<lim,"max %s < %s (%s types)"%(o[1],s_(lim),o[3]))
print("data (mean, rho, sigma, sup): h",[s_(y) for y in Dt[0]],"i",[s_(y) for y in Dt[1]],"m",[s_(y) for y in Dt[2]])
print("RESULT","PASS" if all(R) else "REJECT","b =",P["b"],"T =",T)
