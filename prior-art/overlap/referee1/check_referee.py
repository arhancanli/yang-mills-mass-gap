# Referee program, written from the statements only (no code of the reviewed text or of its sources used).
# Part 1: integer fixed-point arithmetic, 160 bits. Every elementary function has error < 2^-135; every bound is moved
# outward by SL = 2^-100 after each operation that is not exact, so the recursion below gives true upper bounds for r.
import math, time
import numpy as np
T0=time.time(); B=160; ONE=1<<B; SL=1<<60
def Fx(p,q=1): return (p<<B)//q
def dec(s): a,b=s.split("."); return Fx(int(a+b),10**len(b))
def fexp(t):
    t>>=12; s=ONE; a=ONE
    for k in range(1,16): a=(a*t>>B)//k; s+=a
    for _ in range(12): s=s*s>>B
    return s
def flog(x):
    g=int(math.log(x/ONE)*2.0**B); d=(x*fexp(-g)>>B)-ONE; return g+d-(d*d>>(B+1))+((d*d>>B)*d>>B)//3
def mul(a,b): return a*b>>B
def div(a,b): return (a<<B)//b
def inv_up(y):                                   # upper bound for phi^-1(y); None if y >= log 2
    e=2*(fexp(-y)-SL)-ONE
    if e<=0: return None
    q=math.isqrt(e<<B); return div(ONE-q,ONE+q)+8*SL
def phi(r): return 2*flog(ONE+r)-flog(ONE+mul(r,r))
def C_up(b): return mul(div(ONE+b,ONE-b),div(mul(ONE+mul(b,b),flog(ONE+b)),b)-mul(b,flog(b)))+SL
Q=ONE//4
def step(r,s,h=1):                               # r_(s+h) from r_s, u = 1+h/s, three sides, then time
    p,q=s+h,s
    for _ in range(3):
        if r is None or r>Q: return None
        y=2*p*flog(ONE+r)//q-flog(ONE+fexp(2*p*flog(r)//q))+SL
        r=inv_up(y)
    if r is None or r>Q: return None
    return fexp(p*flog(r)//q)+SL
def Cf(b): return (1+b)/(1-b)*((1+b*b)*math.log1p(b)/b-b*math.log(b))
def barrier(r,s):                                # m*s (float, rounded down) if the closing conditions hold at time s with some b
    x=r/ONE; b=x
    for _ in range(80):
        if b>0.25: return None
        b=x*math.exp(3*Cf(b)/s)*(1+1e-9)
    if b>0.25: return None
    bb=int(b*(1+1e-7)*2.0**B); c=3*C_up(bb)
    if bb>Q or mul(r,fexp(c//s))+SL>=bb: return None
    m=-flog(r)-c-c//s-SL
    return m/ONE if m>0 else None
def close(L,a,target,smax=6000):                 # certified (time s0, gap*L, first step decreases?, largest r) or None
    r=inv_up(a); s=L; first=None; top=0
    while s<smax:
        if r is None or r>Q: return None
        top=max(top,r); m=barrier(r,s)
        if m is not None and m*L/s>=target: return s,m*L/s,first,top/ONE
        r2=step(r,s)
        if r2 is None: return None
        if first is None: first=r2<r
        r=r2; s+=1
    return None
print("1a. the two rows of Theorem 1: four conditions, margins (monotone in L, so the first L is the worst)")
for L,a,R,b,c3,mL in ((256,".058",".0299",".0305","1.162",".01"),(64,".055",".0283",".0300","1.160",".03")):
    a,R,b,c3,mL=[dec("0"+z if z[0]=="." else z) for z in (a,R,b,c3,mL)]; c=3*c3
    M=[phi(R)-a,c3-C_up(b),b-mul(R,fexp(c//L)),-flog(R)-mL-c-c//L]
    print("   L>=%d:"%L,["%.3e"%(z/ONE) for z in M],all(z>SL for z in M))
tab=lambda L:{1:"0.030",2:"0.044",3:"0.049"}.get(L,"0.052" if L<64 else "0.055" if L<256 else "0.058")
tgt=lambda L:{1:0.055,2:0.050,3:0.068}.get(L,0.049 if L<64 else 0.03 if L<256 else 0.01)
fail=[];worst={};late=[];nd=[];mxr=0
for L in range(1,301):
    x=close(L,dec(tab(L)),tgt(L))
    if x is None: fail.append(L); continue
    k=tab(L); worst[k]=min(worst.get(k,(9,0)),(x[1],L))
    if x[0]>L: late.append(L)
    if x[2] is False: nd.append(L)
    if L<64: mxr=max(mxr,x[3])
print("1b. table 1.3, every L = 1..300: failures",fail,"; certified gap*L reached (value, L):",{k:("%.4f"%v[0],v[1]) for k,v in worst.items()})
print("    closes at once (excited weight falls from the first step on) for L >= %d; first step does NOT lower the bound at L ="%(max(late)+1),nd,"; largest r for L<64: %.4f"%mxr)
f30=[];nd=[]
for L in range(1,301):
    x=close(L,dec("0.030"),0.055)
    if x is None: f30.append(L)
    elif x[2] is False: nd.append(L)
print("    P<=0.030, gap*L>=0.055, every L = 1..300: failures",f30,"; first step does not lower the bound at",nd)
f58=[];g58=(9,0)
for L in range(1,256):
    x=close(L,dec("0.058"),1e-4)
    if x is None: f58.append(L)
    else: g58=min(g58,(x[1],L))
L0=max(f58)+1; w=[close(L,dec("0.058"),0.01) for L in range(L0,256)]
print("    P<=0.058 below L = 256: fails to close only for L <= %d; for every L = %d..255 it closes, gap*L >= 0.01: %s; closing time at most %d"%(max(f58),L0,all(w),max(z[0] for z in w if z)))
print("1c. planted thresholds, None = rejected:",{k:close(k[0],dec(k[1]),0.0,2500) for k in ((1,"0.035"),(2,"0.050"),(3,"0.053"),(4,"0.060"),(64,"0.0594"),(256,"0.0600"),(300,"0.0595"))})
F=lambda R:-flog(R)-3*C_up(R)
lo,hi=dec("0.02"),dec("0.04")
for _ in range(130):
    m=(lo+hi)//2; lo,hi=(m,hi) if F(m)>0 else (lo,m)
ps=phi(lo); print("1d. large L: R*=%.9f p*=%.9f  information p*/2=%.6f  total variation 1-exp(-p*/4)=%.6f (1/68=%.6f, 1/70=%.6f)"%(lo/ONE,ps/ONE,ps/ONE/2,1-fexp(-ps//4)/ONE,1/68,1/70))
print("    gap*R_0 at p =",{n:"%.4f"%(F(inv_up(v))/ONE) for n,v in (("0.058",dec("0.058")),("0.055",dec("0.055")),("0.05",dec("0.05")),("0.04",dec("0.04")),("0.03",dec("0.03")),("1/46",Fx(1,46)),("2^-13",ONE>>13))},"planted p=0.0595: %.4f, 0.060: %.4f"%(F(inv_up(dec("0.0595")))/ONE,F(inv_up(dec("0.060")))/ONE))
print("    -4 log(69/70)=%.6f  -4 log(67/68)=%.6f  exp(-0.0145)=%.6f  30 exp(-12.5)=%.4e  2^-13=%.4e  1/6912=%.4e"%(-4*math.log(69/70),-4*math.log(67/68),math.exp(-.0145),30*math.exp(-12.5),2**-13,1/6912))
def best(L):                                     # float scan: largest threshold the recursion can close
    def ok(a):
        E=math.exp(-a); r=(1-math.sqrt(2*E-1))/(1+math.sqrt(2*E-1)); s=L
        for _ in range(4000):
            z=-math.log(r)
            if z>3*Cf(min(r*1.2,.25))*(1+1/s)+.02 and r*math.exp(3*Cf(min(r*1.2,.25))/s)<1.2*r and r<.2: return True
            u=1+1/s
            for _ in range(3):
                y=2*u*math.log1p(r)-math.log1p(r**(2*u))
                if y>.6: return False
                q=math.sqrt(2*math.exp(-y)-1); r=(1-q)/(1+q)
                if r>.25: return False
            r**=u; s+=1
        return False
    lo,hi=.02,.0595
    for _ in range(11):
        m=(lo+hi)/2; lo,hi=(m,hi) if ok(m) else (lo,m)
    return lo
print("1e. largest threshold that the recursion closes (float scan):",{L:round(best(L),4) for L in (1,2,3,4,8,16,32,64,100,128,160,200,256,1000)})
print("    [%.0f s]"%(time.time()-T0))
# Part 2: adversarial search over level distributions, floating point. Levels 1, x_2..x_k.
rng=np.random.default_rng(20261222)
def rpar(x,t):
    y=x**(t[:,None] if np.ndim(t) else t); e=(1+(y*y).sum(1))/(1+y.sum(1))**2; ok=e>.5; q=np.sqrt(np.where(ok,2*e-1,0)); return np.where(ok,(1-q)/(1+q),np.nan)
def loss(x,v): return v*np.log1p((x**2).sum(1))-np.log1p((x**(2*v[:,None])).sum(1))
def two(r,v): return v*np.log1p(r*r)-np.log1p(r**(2*v))
def climb(obj,k,vmax,n=4000,it=250):
    x=rng.random((n,k))**rng.integers(1,8,(n,1)); x*=rng.random((n,1))/np.maximum(x.sum(1,keepdims=True),1e-9); v=1+rng.random(n)*(vmax-1); f=obj(x,v); sg=.5
    for i in range(it):
        y=np.clip(x*np.exp(sg*rng.normal(size=x.shape)*(rng.random(x.shape)<.6)),1e-12,1); w=np.clip(1+(v-1)*np.exp(sg*rng.normal(size=n)),1+1e-3,vmax); g=obj(y,w); b=np.nan_to_num(g,nan=-9)>np.nan_to_num(f,nan=-9)
        x[b]=y[b]; v[b]=w[b]; f=np.where(b,g,f); sg*=.985
    i=np.nanargmax(f); return f[i],np.sort(x[i])[::-1],v[i]
def o_time(c):
    def g(x,v):
        a,b=rpar(x,1),rpar(x,v); return np.where((a>1e-3)&(a<.98)&(b>1e-7),np.log(np.maximum(b,1e-300))/(v*np.log(np.maximum(a,1e-300)))*-1+c,np.nan)
    return g
def o_loss(rmax,fac,lo=1e-3):
    def g(x,v):
        r=rpar(x,1); return np.where((r<=rmax)&(r>lo),loss(x,v)/two(r,v)-fac,np.nan)
    return g
np.seterr(all="ignore")
print("2a. time lemma, max over 1..6 excited levels of 1 - log r(un)/(u log r(n)); must be <= 0:",["%.1e"%climb(o_time(1.),k,4.)[0] for k in range(1,7)]," planted exponent 1.02u: %.3f"%climb(o_time(1.02),2,4.)[0])
print("2b. loss lemma r<=1/4, max of loss/bound - 1; must be <= 0:",["%.1e"%climb(o_loss(.25,1.),k,4.)[0] for k in range(1,7)]," planted factor 0.99: %.3f"%climb(o_loss(.25,.99),2,4.)[0])
def o_sum(lo,hi):
    def g(x,v): S=x.sum(1); return np.where((S<=hi)&(S>=lo),loss(x,v)/two(S,v)-1,np.nan)
    return g
print("    same with the tail sum S<=1/4 in place of r (all that the proof uses): %.1e"%max(climb(o_sum(1e-3,.25),k,4.)[0] for k in (1,2,3,5)))
f,x,v=climb(o_sum(.8,.95),3,2.); print("    planted: the same for S up to 0.95 is FALSE, excess %.3f at levels"%f,np.round(x,3),"v=%.3f"%v)
r,v=np.meshgrid(np.linspace(.0005,.2,400),np.linspace(1.0001,2,300)); y=2*v*np.log1p(r)-np.log1p(r**(2*v)); q=np.sqrt(2*np.exp(-y)-1); U=(1-q)/(1+q)
Cn=lambda b:(1+b)/(1-b)*((1+b*b)*np.log1p(b)/b-b*np.log(b)); g=np.where(U<=.25,np.log(U/r)/((v-1)*Cn(r)),0)
print("2c. U_v(r) <= r exp((v-1)C(r)) on 120000 points with U<=1/4: largest ratio of exponents %.6f; planted C*0.97 violated %d times"%(g.max(),(g>.97).sum()))
# Part 3: exact transfer spectra of 2D three-state Potts tori (another model than in the reviewed programs)
def potts(Kt,Kx,w):
    n=3**w; s=(np.arange(n)[:,None]//3**np.arange(w))%3; h=np.exp(Kx*(s==np.roll(s,1,1)).sum(1)/2); D=sum((s[:,None,i]==s[None,:,i]).astype(float) for i in range(w)); return h[:,None]*np.exp(Kt*D)*h[None,:]
def rp(l,n): z=l**n; return rpar(np.array([z[1:]]),1)[0]
def Uf(v,r): q=np.sqrt(2*np.exp(-(2*v*np.log1p(r)-np.log1p(r**(2*v))))-1); return (1-q)/(1+q)
def spec(Kt,Kx,w): l=np.linalg.eigvalsh(potts(Kt,Kx,w))[::-1]; l=l/l[0]; return np.where(l>0,l,0)
tot=bad=0;wr=0;an=0;at=0
for K in (.25,.4,.5,.6):
    sp={w:spec(K,K,w) for w in range(4,8)}
    for s,ws in ((2,(5,6)),(3,(7,))):
        r0=rp(sp[2*s],s)
        if not r0<=.25: continue
        for w in ws: tot+=1; q=rp(sp[w],s)/Uf(w/(2*s),r0); wr=max(wr,q); bad+=q>1+1e-9; q2=rp(sp[w],s+1)/Uf(w/(2*s),r0)**(1+1/s); bad+=q2>1+1e-9; wr=max(wr,q2); tot+=1
for Kt,Kx in ((.05,2.),(.1,2.),(.1,2.5),(.2,1.6)):
    a,b=spec(Kt,Kx,4),spec(Kt,Kx,6); r0=rp(a,2)
    if r0<=.25: at+=1; an+=rp(b,2)>Uf(1.5,r0)*(1+1e-9)
print("3a. Potts tori: %d checks of the side step and of the time step, violations %d, largest true/bound %.4f; anisotropic couplings (setting violated): %d of %d break the bound"%(tot,bad,wr,an,at))
bad3=bad;bad=0;n=0;mr=9
for K in (.2,.4,.6,.8,1.0):
    for w in (3,4,5):
        T=potts(K,K,w); l=np.linalg.eigvalsh(T)[::-1]; T=T/l[0]; l=np.maximum(l/l[0],0)
        for L in (2,4):
            A=np.linalg.matrix_power(T,L//2); Z=(l**L).sum(); J=A*A/Z; nu=J.sum(1); P=np.outer(nu,nu); p=l**L/Z; p=p[p>1e-300]
            I=(J*np.log(J/P)).sum(); H=-(p*np.log(p)).sum(); BC=np.sqrt(J*P).sum(); TV=abs(J-P).sum()/2; a=-np.log((p*p).sum()); half=2*np.log((l**(L/2)).sum())-np.log(Z)
            ch=[a/2,-np.log(p[0]),-2*np.log(BC),I,H,half]; bad+=any(ch[i]>ch[i+1]+1e-10 for i in range(5)) or BC<1-TV-1e-12; n+=1; mr=min(mr,H/I)
print("3b. P/2 <= -log p_1 <= -2 log BC <= I <= entropy of p <= 2 log Z(L/2)-log Z(L), and BC >= 1-TV: %d tori, violations %d (least entropy/I %.3f)"%(n,bad,mr))
# Part 4: hermitian T with negative levels: even lengths only. Z'(t;v)=Z(2t;2v) has levels lambda^2 >= 0
l=np.array([1,.3,-.3]); Pn=lambda n:2*np.log((l**n).sum())-np.log((l**(2*n)).sum())
print("4.  levels 1, 0.3, -0.3: P(3) = %.2e (negative: step 1 is not available at odd times), P(4) = %.2e"%(Pn(3),Pn(4)))
print("    recursion with even times only (s -> s+2) at 2t equals the recursion at t:",all(abs(step(dec("0.029"),2*t,2)-step(dec("0.029"),t,1))<SL for t in (7,17,64,256)))
print("RESULT",("OK" if not(fail or f30 or bad or bad3) else "FAIL"),"[%.0f s]"%(time.time()-T0))
