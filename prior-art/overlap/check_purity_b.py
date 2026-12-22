# Program B. Independent route: decimal arithmetic with outward slack for the recursion (phi^-1 guessed, then verified on phi itself),
# and tests of the two lemmas and of the whole step on random spectra, the 2D Ising model and the 4D massive lattice scalar.
from decimal import Decimal as Q, getcontext
import numpy as np, math
getcontext().prec=40; E=Q(10)**-32; ONE=Q(1); L2=Q(2).ln()
phi=lambda r:2*(1+r).ln()-(1+r*r).ln()
def inv_up(y):                       # z with phi(z)>=y: a guess, then phi itself is checked
    y+=E; assert y<L2
    q=(2*(-y).exp()-1).sqrt(); z=(1-q)/(1+q)+100*E
    assert phi(z)-E>=y; return z
def C(b): return (1+b)/(1-b)*((1+b*b)*(1+b).ln()/b-b*b.ln())
def run(L,a,smax=5000):
    r=inv_up(Q(a)); s=L; b=Q("0.02"); c=3*C(b)+E
    while s<smax:
        if r>Q("0.25"): return None
        if r<Q("1e-3") and r*(c/s).exp()+E<b:
            m=-r.ln()-c*(1+ONE/s)-E
            if m>0: return s,float(m*L/s)
        u=1+ONE/s
        for _ in range(3):
            if r>Q("0.25"): return None
            y=2*u*(1+r).ln()-(1+(2*u*r.ln()).exp()).ln()+E
            if y>Q("0.6"): return None
            r=inv_up(y)
        r=(u*r.ln()).exp()+E; s+=1
    return 'not closed by size %d, r=%.5f'%(smax,r)
print("1. recursion: L, a, (closing size, certified gap*L)")
for L,a in [(1,"0.030"),(2,"0.044"),(3,"0.049"),(4,"0.052"),(5,"0.052"),(9,"0.052"),(17,"0.052"),(33,"0.052"),(63,"0.052"),(64,"0.055"),(4,"0.060"),(256,"0.0595")]: print("  ",L,a,run(L,a))
f=lambda r:2*np.log1p(r)-np.log1p(r*r)
def inv(y): q=np.sqrt(np.maximum(2*np.exp(-y)-1,0)); return (1-q)/(1+q)
rng=np.random.default_rng(5); v1=v2=w1=w2=n=0; g1=g2=-9.
for _ in range(60000):
    k=rng.integers(1,9); x=rng.random(k)**rng.integers(1,6); x*=rng.random()*0.30/x.sum()
    if rng.random()<.25: x=np.array([rng.random()*.25])
    u=1+rng.exponential(.7)
    a=lambda t:2*np.log1p((x**t).sum())-np.log1p((x**(2*t)).sum())
    r1,ru=inv(a(1)),inv(a(u))
    if r1>=.25 or r1<1e-3 or ru<1e-7: continue
    n+=1; d=np.log(ru)-u*np.log(r1); g1=max(g1,d); v1+=d>1e-7; w1+=d>-.02*u*abs(np.log(r1))
    l=u*np.log1p((x**2).sum())-np.log1p((x**(2*u)).sum()); R=u*np.log1p(r1**2)-np.log1p(r1**(2*u)); g2=max(g2,l-R); v2+=l-R>1e-12; w2+=l>.97*R+1e-15
print("   256 0.058",run(256,"0.058",60000))
F=lambda R:-R.ln()-3*C(R)
lo,hi=Q("0.02"),Q("0.04")
for _ in range(100):
    m=(lo+hi)/2
    if F(m)>0: lo=m
    else: hi=m
print("   continuum: R*=%.10f p*=%.10f; rates at p=.058, 1/46, 2^-13: %.5f %.5f %.5f"%(lo,phi(lo),F(inv_up(Q("0.058"))),F(inv_up(ONE/46)),F(inv_up(ONE/8192))))
print("2. random spectra: %d cases; violations of the time lemma %d (max %.1e), of the loss lemma %d (max %.1e); planted sharper versions violated %d, %d times"%(n,v1,g1,v2,g2,w1,w2))
def U(v,r): return inv(2*v*np.log1p(r)-np.log1p(r**(2*v)))
def ising(K,b):
    N=2**b; s=1-2*((np.arange(N)[:,None]>>np.arange(b))&1); e=K*(s*np.roll(s,1,1)).sum(1)
    T=np.exp(K*(s@s.T)+e[:,None]/2+e[None,:]/2); w=np.linalg.eigvalsh(T)[::-1]; w=w/w[0]; return np.where(w>0,w,0)
bad=tot=pl=0; worst=-9
for K in (.15,.2,.25,.3,.35):
    sp={b:ising(K,b) for b in range(4,11)}
    r=lambda t,b:inv(2*np.log((sp[b]**t).sum())-np.log((sp[b]**(2*t)).sum()))
    for s in (2,3,4):
        r0=r(s,2*s)
        if r0>.25: continue
        for b in (2*s+1,2*s+2):
            tot+=1; rr=r(s,b); up=U(b/(2*s),r0); worst=max(worst,rr/up); bad+=rr>up*(1+1e-9); pl+=rr>r0*(up/r0)**.4
print("3. 2D Ising, exact transfer spectra: %d side extensions, violations %d, largest ratio true/bound %.4f; planted (40%% of the allowed growth) violated %d"%(tot,bad,worst,pl))
def h(n,w,M):
    k=[2-2*np.cos(2*np.pi*np.arange(x)/x) for x in w]; o=2*np.arcsinh(np.sqrt(M*M+k[0][:,None,None]+k[1][None,:,None]+k[2][None,None,:])/2)
    return -np.log1p(-np.exp(-n*o)).sum(), -np.log1p(-np.exp(-2*n*o)).sum()
def rs(n,w,M): a,b=h(n,w,M); return inv(2*a-b)
bad=tot=0; worst=-9
for s in (4,6,10):
    for ML in (6.5,7.2,8.5):
        M=ML/s; base=max(rs(s,w,M) for w in ((2*s,)*3,))
        if base>.25: continue
        u=1+1/s; x=base
        for j in (1,2,3):
            x=U(u,x); w=(2*s+2,)*j+(2*s,)*(3-j); tot+=1; rr=rs(s,w,M); worst=max(worst,rr/x); bad+=rr>x*(1+1e-9)
        tot+=1; rr=rs(s+1,(2*s+2,)*3,M); bad+=rr>x**u*(1+1e-9); worst=max(worst,rr/x**u)
print("4. 4D massive lattice scalar, three sides and the time step: %d checks, violations %d, largest ratio %.4f"%(tot,bad,worst))
lo,hi=.02,.4
for _ in range(60):
    m=(lo+hi)/2; a,b=h(64,(128,)*3,m)
    if 2*a-b>.055: lo=m
    else: hi=m
print("   scalar with P(64)=.055: mass*64 = %.3f, true gap*64 = %.3f, certified 0.03"%(hi*64,64*2*math.asinh(hi/2)))
print("RESULT B",'OK' if not(v1 or v2 or bad) else 'FAIL')
