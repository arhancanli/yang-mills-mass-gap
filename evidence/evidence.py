# Published SU(2) data against (Tr). Floating point; evidence, NOT proof.  python -I evidence.py [run_a.log]
import sys, math, re, numpy as np
import warnings; warnings.filterwarnings("ignore")
from scipy.special import iv, kn
from scipy.optimize import brentq, least_squares
rng=np.random.default_rng(7); TH=1/46; K1,K2=0.172,0.18
fails=[]
def chk(name,ok,planted=False):
    print(('PLANTED ' if planted else 'CHECK   ')+name+': '+(('caught' if not ok else 'NOT CAUGHT') if planted else ('ok' if ok else 'FAIL')))
    if ok==planted: fails.append(name)
# ---------- data ----------
AT4=[(2.2986,.36778,.00069,1.224,.016),(2.3714,.29023,.00050,1.025,.012),(2.427,.24013,.00041,.8469,.0076),(2.509,.18011,.00022,.6563,.0056),(2.60,.13283,.00030,.5001,.0041),(2.70,.09737,.00023,.3652,.0035)]
AT3=[(2.2986,.36590,.00093),(2.3714,.28779,.00071),(2.427,.23750,.00056),(2.452,.21791,.00083),(2.509,.17857,.00026),(2.60,.13279,.00029),(2.65,.11342,.00026),(2.70,.09698,.00024),(2.75,.08375,.00021),(2.80,.07242,.00028)]
TEP=[(2.0,.69,.05,1.76,.16),(2.1,.608,.016,1.74,.13),(2.2,.467,.010,1.44,.08)]
CNP=[(2.27,.157,.008),(2.30,.131,.004),(2.32,.115,.006),(2.35,.095,.003),(2.37,.083,.003),(2.40,.068,.001),(2.42,.0593,.0004),(2.45,.0482,.0002),(2.47,.0420,.0004),(2.50,.0341,.0002),(2.55,.0243,.0013),(2.60,.0175,.0016)]
BC={1:(.8730,.0002),2:(1.8800,.0030),3:(2.1768,.0030),4:(2.299188,.000061),5:(2.3726,.0045),6:(2.426366,.000052),8:(2.510363,.000071),10:(2.57826,.00014),12:(2.63625,.00035),16:(2.7395,.0100)}
GF=[(2.3,1.3593,.0028),(2.43,2.1023,.0030),(2.51,2.7590,.0073),(2.574,3.4103,.0072),(2.62,3.954,.010),(2.67,4.622,.017),(2.71,5.199,.022),(2.751,5.909,.034),(2.816,7.092,.048),(2.875,8.510,.064)]
SF=[(2.037,3.4564,.0032,3.7425,.0083),(2.380,3.1898,.0043,3.5000,.011),(2.840,2.9568,.0056,3.2433,.016),(3.550,2.7124,.010,3.0071,.023)] # gbar^2, b(L=5), err gbar^2, b(L=10), err
SF2=[(6,12,2.5752,.0028,2.8485,.0032),(7,14,2.6376,.0020,2.9102,.0062)]
PR={5:[(.6926,.00116),(.7341,.0020),(.7799,.00331),(.8301,.00519),(.885,.00812),(.945,.01314),(.9934,.02284)],6:[(.6828,.00109),(.7278,.00179),(.7768,.00294),(.8301,.00471),(.8881,.00766),(.9507,.01274),(.9953,.02068)],8:[(.7967,.00271),(.8248,.0036),(.8841,.00601),(.9474,.01066),(.9931,.01779)]}
BOX4=[(2.0,-3.,4.),(2.2,0.,5.),(2.3,56.,6.)] # dP/db at T=4 from ../box-number/check_mc.log (another program)
c1=11/(3*math.pi**2); c2=32*17/(96*math.pi**4)
def two_loop_shift(b): # b' with ln(a(b)/a(b'))=ln2
    g=lambda x:(x-c2/c1*math.log(c1*x+c2))/c1
    return brentq(lambda x:g(x)-g(b)-math.log(2),b,b+2)-b
print('--- 1. two loop drop per doubling:',{b:round(two_loop_shift(b),4) for b in (2.3,2.6,3,4,6,10,100)},' one loop',round(c1*math.log(2),4))
# ---------- 2. scale shifts ----------
def shift_curve(pts,deg,bs,nb=400,sign=1):
    x=np.array([p[0] for p in pts]);y=np.log([p[1] for p in pts]);e=np.array([p[2]/p[1] for p in pts]);out=[]
    c0=np.polyfit(x-2.5,y,deg,w=1/e);chi=float((((np.polyval(c0,x-2.5)-y)/e)**2).sum())
    for k in range(nb+1):
        yy=y if k==0 else y+e*rng.standard_normal(len(y)); c=np.polyfit(x-2.5,yy,deg,w=1/e); f=lambda b:np.polyval(c,b-2.5)
        r=[]
        for b in bs:
            t=f(b)-sign*math.log(2)
            try: r.append(brentq(lambda z:f(z)-t,b+.02,b+.8)-b)
            except ValueError: r.append(np.nan)
        out.append(r)
    o=np.array(out);return o[0],np.nanstd(o[1:],axis=0),chi,len(x)-deg-1
def show(name,pts,deg,bs,sign=1):
    s,e,chi,dof=shift_curve(pts,deg,bs,sign=sign);i=int(np.nanargmin(s))
    print(f'{name} deg {deg} chi2/dof {chi:.1f}/{dof}: '+' '.join(f'{b:.2f}:{v:.3f}({1000*d:.0f})' for b,v,d in zip(bs,s,e))+f' | min {s[i]:.4f}({e[i]:.4f}) at b={bs[i]:.2f}'); return s[i],e[i],bs[i]
print('--- 2. drop per halving of a, from published scales')
bs=np.arange(2.30,2.521,.02)
m1=show('string tension [AT] l~3',AT3,3,bs); show('string tension [AT] l~3',AT3,4,bs)
m2=show('string tension [AT] l~4',AT4,3,np.arange(2.30,2.441,.02))
m3=show('gradient flow L1 [BC]',GF,3,np.arange(2.30,2.561,.02),sign=-1); show('gradient flow L1 [BC]',GF,4,np.arange(2.30,2.561,.02),sign=-1)
show('string tension [T] coarse+[AT]',[(p[0],p[1],p[2]) for p in TEP]+AT3,4,np.arange(2.0,2.301,.05))
show('string tension [CNP]',[(b,math.sqrt(s),d/2/math.sqrt(s)) for b,s,d in CNP],2,np.arange(2.28,2.37,.02))
print('deconfinement:',' '.join(f'{n}->{2*n}: {BC[2*n][0]-BC[n][0]:.4f}({math.hypot(BC[2*n][1],BC[n][1]):.4f})' for n in (1,2,3,4,5,6,8)))
print('Schroedinger functional L/a=5->10:',' '.join(f'g2={g}: {b2-b1:.3f}({4/g/g*math.hypot(e1,e2):.3f}) at b={b1}' for g,b1,e1,b2,e2 in SF),'; g2=4.765:',' '.join(f'{l}->{m}: {b2-b1:.3f}({math.hypot(e1,e2):.3f})' for l,m,b1,e1,b2,e2 in SF2))
# ---------- 3. spectrum model of P ----------
GL=[(3.781,1),(6.126,1),(7.54,1),(7.77,1),(8.56,1),(5.343,2),(6.967,2),(7.722,2),(8.14,3),(8.46,3),(5.353,3),(7.218,3),(8.23,3),(6.017,1),(8.00,1),(7.037,2),(6.997,3),(8.468,3),(8.574,2)] # M/sqrt(sigma), multiplicity [AT] continuum
def Ep(m,p2lat,lat): return 2*np.arcsinh(np.sqrt(np.sinh(m/2)**2+p2lat/4)) if lat else np.sqrt(m*m+p2lat)
def modes(L,d,lat,scale=1.):
    n=np.arange(-(L//2)+(1 if L%2==0 else 0),L//2+1) if lat else np.arange(-9,10)
    k=2*math.pi*n/L*scale; k2=4*np.sin(k/2)**2 if lat else k*k
    if d==1: return k2
    if d==2: return (k2[:,None]+k2[None,:]).ravel()
    return (k2[:,None,None]+k2[None,:,None]+k2[None,None,:]).ravel()
def parts(T,s,m0=None,lat=True):
    """glueball part and wound-tube part of the one-body sum f(T) on (2T)^3; s=a sqrt(sigma) (or x=T, s=1 in the continuum)"""
    L=2*T; k3=modes(L,3,lat); k2=modes(L,2,lat); g=0
    for i,(r,mu) in enumerate(GL):
        m=m0 if (i==0 and m0 is not None) else r*s; g+=mu*np.exp(-T*Ep(m,k3,lat)).sum()
    l=L*s; w=0
    for (nl,nr,mu) in ((0,0,1),(1,0,4),(1,1,4)):
        q=nl-nr; E2=l*l+4*math.pi*(nl+nr-1/6)+(2*math.pi*q/l)**2
        w+=3*mu*np.exp(-T*Ep(math.sqrt(max(E2,1e-9))*s,k2,lat)).sum()
    w+=6*np.exp(-T*Ep(math.sqrt(max(2*l*l-2*math.pi/3,1e-9))*s,modes(L,1,lat),lat)).sum()*1.5
    return g,w
def Pm(T,s,m0=None,lat=True,fac=1.): g,w=parts(T,s,m0,lat); return 2*(g+w)*fac
xs=brentq(lambda x:Pm(x,1.,lat=False)-TH,1.6,3.5); g,w=parts(xs,1.,lat=False)
xlo,xhi=[brentq(lambda x:Pm(x,1.,lat=False,fac=f)-TH,1.4,4) for f in (.7,1.4)]
print(f'--- 3. continuum spectrum: P=1/46 at T sqrt(sigma) = {xs:.3f} (model factor 0.7..1.4: {xlo:.3f}..{xhi:.3f}); glueballs {2*g:.4f}, wound tubes {2*w:.4f}; temperature 1/T = {1/xs/.7091:.3f} T_c; box side {2*xs:.2f}/sqrt(sigma)')
def phat(tt): # p/T^4 of the free glueball gas
    x=1/(tt*.7091); return sum(mu*(r*x)**2/(2*math.pi**2)*sum(kn(2,n*r*x)/n**2 for n in (1,2,3)) for r,mu in GL)
for n,r in PR.items(): print(f'pressure Nt={n} [CNP fig]: '+' '.join(f'{t:.3f}:{p:.5f}/{phat(t):.5f}' for t,p in r)+'  (T/Tc: published p/T^4 / free glueballs of the table)')
print('bulk part 16 p(t)-p(t/2) at t=0.683 from the published value:',round(16*.00109,4),' model glueball part at the same T:',round(2*parts(1/(.6828*.7091),1.,lat=False)[0],4))
def Tstar(s,m0=None,fac=1.):
    T0=max(2,int(xs/s)-3); prev=None
    for T in range(T0,T0+12):
        p=Pm(T,s,m0,True,fac)
        if p<=TH: return T-1+(math.log(prev)-math.log(TH))/(math.log(prev)-math.log(p)) if prev else float(T)
        prev=p
rows=[]
for b,s,ds,m,dm in TEP+AT4:
    t=Tstar(s,m); sm=[Tstar(max(.05,s+ds*rng.standard_normal()),m+dm*rng.standard_normal()) for _ in range(12 if s<.2 else 40)]
    lo,hi=Tstar(s,m,.7),Tstar(s,m,1.4); rows.append((b,t,np.std(sm),lo,hi)); print(f'b={b:.4f} T*={t:.2f}({np.std(sm):.2f}) model range {lo:.2f}..{hi:.2f}  T* a sqrt(sigma)={t*s:.3f}')
for b,s,ds in AT3[-2:]+[(2.85,.0636,.0012)]:
    t=xs/s; rows.append((b,t,t*ds/s,xlo/s,xhi/s)); print(f'b={b:.4f} T*={t:.2f}({t*ds/s:.2f}) scaling')
rows=[r for r in rows if r[0]>=2.2]; B=np.array([r[0] for r in rows]);LT=np.log2([r[1] for r in rows]);LL=np.log2([r[3] for r in rows]);LH=np.log2([r[4] for r in rows]);LE=np.array([r[2]/r[1]/math.log(2) for r in rows])
from numpy.polynomial import polynomial as Po
def bstar(y,T):
    c=np.polyfit(B-2.5,y,3,w=1/np.maximum(LE,.004)); return brentq(lambda b:np.polyval(c,b-2.5)-math.log2(T),2.12,2.95)
# ---------- 4. direct small boxes ----------
u=lambda b:iv(2,b)/iv(1,b)
MC={}
if len(sys.argv)>1:
    for l in open(sys.argv[1]):
        m=re.match(r'STEP T=(\d) b=([\d.]+).*dPdb=(-?[\d.]+) err=([\d.]+).*fac=1.000',l)
        if m and not(m[1]=='1' and float(m[3])<0): MC.setdefault(int(m[1]),{}).setdefault(float(m[2]),[]).append((float(m[3]),float(m[4])))
LEAD={1:(24,2),2:(480,8),3:(1296,12),4:(3072,16)}
def fitP(T,nc):
    A,n=LEAD[T];bb=np.array(sorted(MC[T]));d=[];e=[]
    for b in bb: w=np.array([1/x[1]**2 for x in MC[T][b]]);v=np.array([x[0] for x in MC[T][b]]);d.append((w*v).sum()/w.sum());e.append(w.sum()**-.5)
    d=np.array(d);e=np.array(e)
    P=lambda b,c:A*u(b)**n*np.exp(sum(ck*u(b)**(2*k+2) for k,ck in enumerate(c)))
    D=lambda b,c:(P(b+1e-4,c)-P(b-1e-4,c))/2e-4
    def one(dd): return least_squares(lambda c:(D(bb,c)-dd)/e,np.zeros(nc)).x
    c=one(d);chi=(((D(bb,c)-d)/e)**2).sum();cs=[one(d+e*rng.standard_normal(len(d))) for _ in range(60)]
    f=lambda c:brentq(lambda b:P(b,c)-TH,.02,2.6)
    bs=[f(k) for k in cs];return f(c),np.std(bs),chi,len(bb)-nc,lambda b:P(b,c),lambda b:np.std([P(b,k) for k in cs])
for b,d,e in BOX4: MC.setdefault(4,{}).setdefault(b,[]).append((d,e))
bst={}
print('--- 4. direct: P = A u^n exp(c1 u^2+...), A u^n = leading strong-coupling term, c fitted to Monte Carlo dP/db')
for T,nc in ((1,3),(2,2),(2,3),(3,2),(3,1),(4,1),(4,2)):
    if T in MC and len(MC[T])>=nc:
        f=fitP(T,nc);print(f'T={T} ({nc} coefficients): b*={f[0]:.4f}({f[1]:.4f}) chi2/dof {f[2]:.1f}/{f[3]}; P(1/3)={f[4](1/3):.2e} P(0.161)={f[4](.161):.2e}'); bst.setdefault(T,(f[0],f[1]))
sg=np.poly1d(np.polyfit([p[0]-2.4 for p in TEP[1:]+AT4],np.log([p[1] for p in TEP[1:]+AT4]),3,w=[p[1]/p[2] for p in TEP[1:]+AT4])); mg=np.poly1d(np.polyfit([p[0]-2.4 for p in TEP[1:]+AT4],np.log([p[3] for p in TEP[1:]+AT4]),2,w=[p[3]/p[4] for p in TEP[1:]+AT4]))
Pmb=lambda T,b:Pm(T,math.exp(sg(b-2.4)),math.exp(mg(b-2.4)))
for T in (3,4):
    for b in sorted(MC.get(T,{})): print(f'model against Monte Carlo T={T} b={b}: dP/db model {(Pmb(T,b+.01)-Pmb(T,b-.01))/.02:.2f}  MC '+' '.join(f'{x[0]:.2f}({x[1]:.2f})' for x in MC[T][b])+f'   P model {Pmb(T,b):.4f}')
mod={}
for T in (4,5):
    mod[T]=[brentq(lambda b:f*Pmb(T,b)-TH,1.9,2.5) for f in (1.,1.4,.7)]; print(f'model b*({T}) = {mod[T][0]:.4f} (factor 1.4 .. 0.7: {mod[T][1]:.4f} .. {mod[T][2]:.4f})')
# ---------- 5. b*(T) and shifts ----------
print('--- 5. b*(T) and drop per doubling')
val={}
if 4 in bst: # two estimates: spectrum model and strong-coupling fit to Monte Carlo; the range covers both
    f4=fitP(4,2); d4=f4[0]-mod[4][0]; val[4]=((f4[0]+mod[4][0])/2,abs(d4)/2,mod[4][1],f4[0]+f4[1]); val[5]=(mod[5][0]+d4/4,.03,mod[5][1],mod[5][2]+d4/2)
for T in (6,8,10,12,16,20,24,32):
    v=bstar(LT,T); boot=[bstar(LT+LE*rng.standard_normal(len(LT)),T) for _ in range(200)]; lo,hi=bstar(LH,T),bstar(LL,T); val[T]=(v,np.std(boot),lo,hi)
for T in (1,2,3):
    if T in bst: val[T]=(bst[T][0],bst[T][1],bst[T][0]-2*bst[T][1],bst[T][0]+2*bst[T][1])
for T in sorted(val): print(f'  b*({T})={val[T][0]:.4f}({val[T][1]:.4f}) range {val[T][2]:.3f}..{val[T][3]:.3f}',end=';' if T%4 else '\n')
print()
sh={}
for T in (1,2,3,4,5,6,8,10,12,16):
    if T in val and 2*T in val:
        a,c=val[T],val[2*T]
        adv=min(c[2]-a[2],c[3]-a[3]) if T>5 else c[2]-a[0]; one=c[2]-a[3]  # opposite ends of the two ranges
        sh[T]=(c[0]-a[0],math.hypot(a[1],c[1]),adv,one); print(f'  {T}->{2*T}: {sh[T][0]:.3f}({sh[T][1]:.3f}); common model factor {adv:.3f}; opposite ends of both ranges {one:.3f}; margin over 0.172 {sh[T][0]-K1:+.3f}, over 0.18 {sh[T][0]-K2:+.3f}')
# ---------- 6. length-bound form ----------
print('--- 6. passing length: log2(T*(b)/S0) <= (b-1/3)/kappa')
bt=2.80; Lt=math.log2(xs/.07242)
def lT(b):
    if b<=val[1][0]: return 0.
    if b<=val[2][0]: return 1.
    if b<=val[3][0]: return math.log2(3)
    if b<=val[4][0]: return 2.
    if b<=val[5][0]: return math.log2(5)
    if b<=2.80: return max(math.log2(6),math.log2(math.ceil(2**np.polyval(np.polyfit(B-2.5,LT,3,w=1/np.maximum(LE,.004)),b-2.5))))
    g=lambda x:(x-c2/c1*math.log(c1*x+c2))/c1/math.log(2); return Lt+g(b)-g(bt)
if 3 in val:
    G=np.concatenate([np.arange(1/3,2.86,.01),np.arange(2.9,12,.1)])
    for K in (K1,K2):
        slack=np.array([(b-1/3)/K+1-lT(b) for b in G]); i=int(slack.argmin()); print(f'drop {K}: S0=2, slack in doublings: min {slack[i]:.2f} at b={G[i]:.3f}; '+' '.join(f'b={b}: {(b-1/3)/K+1-lT(b):.1f}' for b in (1.0,1.5,2.0,2.3,2.6,2.85,4,10)))
        sl=[(val[T][0]-1/3)/K-math.log2(T/2) for T in sorted(val) if T>=2]; print(f'  slack at b=b*(T), T='+' '.join(f'{T}:{v:.2f}' for T,v in zip([t for t in sorted(val) if t>=2],sl)))
    print('T=1 passes only to b =',round(val[1][0],3),'< 0.161, so S0=1 fails at the start; S0=2 passes at 1/3')
    print('end-point mean drop from b down to 1/3:',{f'S0={S}':{b:round((b-1/3)/max(lT(b)-math.log2(S),1e-9),3) if lT(b)>math.log2(S)+.2 else 'inside' for b in (2.3,2.6,2.85,4,6,10,100,1000)} for S in (2,1012)})
    bb=brentq(lambda b:lT(b)-math.log2(1012),2.9,8);print(f'b*(1012) (two-loop continuation from 2.80) = {bb:.2f}, drop there {two_loop_shift(bb):.3f}')
    for lab,(p,q) in {'4->32':(4,32),'2->32':(2,32),'5->20':(5,20)}.items(): print(f'mean drop {lab}: {(val[q][0]-val[p][0])/math.log2(q/p):.3f}',end='; ')
    print()
for lab,(p,q) in {'8->32':(8,32),'6->24':(6,24)}.items(): print(f'mean drop {lab}: {(val[q][0]-val[p][0])/math.log2(q/p):.3f}',end='; ')
print()
print('--- 7. (Tr) at the tightest coupling b*(T): size of P(2T; b*(T)+drop) in units of 1/46 (model; T=2 from the Monte Carlo fit at T=4)')
f4=fitP(4,2); print('  T=2:',' '.join(f'{K}: {f4[4](val[2][0]+K)/TH:.4f}({f4[5](val[2][0]+K)/TH:.4f})' for K in (K1,K2)))
def bmod(T): return brentq(lambda b:math.log(Pmb(T,b)/TH),1.95,2.6)
tab={}
for T in (4,5,6,8,10,12):
    b0=bmod(T); tab[T]={K:Pmb(2*T,b0+K)/TH for K in (K1,K2,.2575)}; print(f'  T={T} b*={b0:.4f}: '+' '.join(f'{K}: {v:.3f}' for K,v in tab[T].items()))
# ---------- 8. planted ----------
def verdict(pts,K,bs): s,e,_,_=shift_curve(pts,3,bs,nb=60); return bool(np.nanmin(s-2*e)>K)
q=np.arange(2.30,2.45,.02)
chk('[AT] tension drop > 0.172 by 2 sigma',verdict(AT3,K1,q)); chk('[AT] tension drop > 0.18 by 2 sigma',verdict(AT3,K2,q))
chk('(Tr) with drop 0.172 and 0.18 on T=4..12 (model)',all(v[K]<1 for v in tab.values() for K in (K1,K2)))
chk('(Tr) with the one-loop drop 0.2575 on T=4..12',all(v[.2575]<1 for v in tab.values()),planted=True)
chk('sigma used in place of sqrt(sigma)',verdict([(b,s*s,2*s*d) for b,s,d in AT3],K1,q),planted=True)
chk('scale falling 1.25 times faster below b=2.6',verdict([(b,.1328*(s/.1328)**1.25,d) for b,s,d in AT3],K1,q),planted=True)
chk('published pressure within 45% of the free glueball sum for T/Tc<0.79',all(abs(math.log(p/phat(t)))<.45 for r in PR.values() for t,p in r if t<.79))
chk('same with the lightest mass 20% larger',all(abs(math.log(p/(phat(t)*math.exp(-.2*3.781/(t*.7091)))))<.45 for r in PR.values() for t,p in r if t<.79),planted=True)
print('RESULT',('OK' if not fails else 'FAIL '+str(fails)))
