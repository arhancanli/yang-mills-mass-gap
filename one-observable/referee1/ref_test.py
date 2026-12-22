# Independent referee test for OBSERVABLE.md (written from scratch; imports nothing from the lane). Floating point / mpmath.
import time, itertools, math, warnings
import numpy as np, mpmath as mp
from scipy.special import ive
from scipy.optimize import brentq
warnings.filterwarnings('ignore'); T0=time.time(); fails=[]
eta=2.0**-13; C0=2431.0
def ck(name,ok,msg='',planted=False):
    tag=('ok  ' if ok else 'FAIL') if not planted else ('ok   (planted wrong statement is REJECTED)' if not ok else 'FAIL (planted wrong statement was accepted)')
    if (not planted and not ok) or (planted and ok): fails.append(name)
    print(f'  {tag} {name} | {msg}',flush=True)

# ---------- Theorem 6 engine -------------------------------------------------------------------------------------
def logcont(f,zs):
    """continue log f along the list zs from zs[0] (f>0 there); f returns (log|f|, phase mod 2 pi); refine until phase steps are small"""
    la,an=f(zs[0]); out=[complex(la,0.0)]; ph=0.0; zp,ap=zs[0],an
    for z in zs[1:]:
        stack=[z]
        while stack:
            q=stack[-1]; la,an=f(q); d=(an-ap+math.pi)%(2*math.pi)-math.pi
            if abs(d)>0.6 and abs(q-zp)>1e-12: stack.append((q+zp)/2); continue
            stack.pop(); ph+=d; zp,ap=q,an
        out.append(complex(la,ph))
    return np.array(out)
def pol(v): return math.log(abs(v)),float(np.angle(v))
def harm(alpha,beta,rho,x,K=40):
    """harmonic measure at real x of the slit [alpha,beta] in {Re>0,|w|<rho} minus slit"""
    mid,h=(alpha+beta)/2,(beta-alpha)/2
    N=3*K; th=(np.arange(N)+.5)*np.pi/N; s=mid+h*np.cos(th)
    def smooth(x,s): return np.log(rho**2-s*x)-np.log(rho)-(np.log(rho**2+s*x)-np.log(rho)-np.log(x+s))
    thc=(np.arange(K)+.5)*np.pi/K; X=mid+h*np.cos(thc)
    Tk=np.cos(np.outer(np.arange(K),th)); A=np.zeros((K,K))
    for k in range(K):
        A[:,k]=[np.pi/N*np.sum(smooth(xx,s)*Tk[k]) for xx in X]
        A[:,k]+= (np.pi*np.log(2)-np.pi*np.log(h)) if k==0 else np.pi/k*np.cos(k*thc)
    c=np.linalg.solve(A,np.ones(K)); nu=c@Tk
    return np.array([np.pi/N*np.sum((smooth(xx,s)-np.log(abs(xx-s)))*nu) for xx in np.atleast_1d(x)])
def region(Z,dimfac,binv,n,R1,r,m=160):
    """boundary of W upper half: from R1/n up the chord, along the arc to 2r. returns zero counts and sup|D|"""
    x0=R1/n; y1=np.sqrt(4*r*r-x0*x0)
    ch=x0+1j*y1*np.linspace(0,1,m)**2; t1=np.arctan2(y1,x0); arc=2*r*np.exp(1j*np.linspace(t1,0,m))[1:]
    zs=np.concatenate([ch,arc]); L=[]; cnt=[]
    for N in (n,2*n):
        l=logcont(lambda w:pol(Z(binv(w),N)),list(zs)); L.append(l); cnt.append(int(round(l[-1].imag/np.pi)))
    D=dimfac*L[0]-L[1]; return cnt,np.abs(D).max()
print('## 1. Theorem 6 in exactly solvable cases')
def run6(name,Z,dimfac,a,binv,r,R1,J,ns,bt,Dreal):
    al,be=sorted(map(a,J)); assert be<r; worst=9e9; sups=[]; cs=[]
    for n in ns:
        cnt,M=region(Z,dimfac,binv,n,R1,r); sups.append(M)
        if cnt!=[0,0]: return ('zeros',n,cnt)
        t=R1/n; mJ=max(Dreal(b,n) for b in np.linspace(J[0],J[1],9))
        x=np.array([a(b) for b in bt]); x=x[(x<al)&(x>2*t)]
        if len(x)==0: continue
        om=harm(al-t,be-t,2*r-t,x-t)
        for w,o in zip(x,om):
            d=Dreal(binv(w).real,n)
            if d<1e-280: continue
            bound=(1-o)*np.log(max(M,1))+o*np.log(mJ); worst=min(worst,bound-np.log(d)); cs.append(o/(w-t))
    return ('ok',worst,sups,min(cs))
# 1a. 1D Ising: Z = 1+tanh(b)^n (bulk removed); zeros exactly at |Im b| = pi/4, strip corollary with h=pi/4, a=exp(-2b)
Z1=lambda b,n:1+np.tanh(b)**n
D1=lambda b,n:2*np.log1p(np.tanh(b)**n)-np.log1p(np.tanh(b)**(2*n))
a1=lambda b:float(np.exp(-2*b)); inv1=lambda w:-0.5*np.log(complex(w))
res=run6('1D',Z1,2,a1,inv1,0.45,1.0,(0.45,0.7),[16,32,64,128,256,512],np.linspace(.75,5,60),D1)
ck('1D Ising, strip pi/4',res[0]=='ok' and res[1]>-1e-9,f'min log slack {res[1]:.3f}; sup|D| on region by n: {np.round(res[2],3)}; min omega/(w-R1/n) = {res[3]:.3f}')
g=[-np.log(np.tanh(b))/np.exp(-2*b) for b in (1,2,4,8)]; ck('1D gap/a(b) bounded below',min(g)>1.9,f'{np.round(g,3)} (exponent sharp)')
# 1b. 2D SU(2) Wilson: Z=sum_d (I_d/I_1)^A, A=N^2 plays the role of n (second box: 4A). First a(b)=1/b, then a corrected map.
def Z2lp(b,A):
    b=complex(b); K=int(min(400,30+6*abs(b))); I=ive(np.arange(1,K),b); q=I/I[0]; q=q[np.abs(q)>1e-250]; l=A*np.log(q); m=l.real.max()
    v=np.sum(np.exp(l-m)); return m+math.log(abs(v)),float(np.angle(v))
def Z2v(b,A): m,p=Z2lp(b,A); return m,p
def D2(b,A):
    I=ive(np.arange(1,int(min(400,30+6*b))),b); q=I[1:]/I[0]; q=q[q>0]; return 4*np.log1p(np.sum(q**A))-np.log1p(np.sum(q**(4*A)))
def region4(A,R1,r,binv,m=160):
    x0=R1/A; y1=np.sqrt(4*r*r-x0*x0); ch=x0+1j*y1*np.linspace(0,1,m)**2; t1=np.arctan2(y1,x0); arc=2*r*np.exp(1j*np.linspace(t1,0,m))[1:]
    zs=list(np.concatenate([ch,arc])); l1=logcont(lambda w:Z2lp(binv(complex(w)),A),zs); l2=logcont(lambda w:Z2lp(binv(complex(w)),4*A),zs)
    return [int(round(l1[-1].imag/np.pi)),int(round(l2[-1].imag/np.pi))],np.abs(4*l1-l2).max()
from scipy.special import iv
fr=lambda x,y:abs(iv(2,complex(x,y))/iv(1,complex(x,y)))-1
pts=[]
for y in (3.0,3.4,3.7,4.2,7.0,10.2,20.5,51.8):
    xs_=np.linspace(1e-3,6,1200); g_=np.array([fr(x,y) for x in xs_]); s=np.where(g_[:-1]*g_[1:]<0)[0]
    if len(s): pts.append((y,round(float(brentq(lambda x:fr(x,y),xs_[s[-1]],xs_[s[-1]+1])),3)))
print('    curve |I_2(b)|=|I_1(b)| in Re b>0, (Im b, Re b):',pts,' : zeros of Z_b(N) accumulate on it as N grows, at FIXED b')
def newt(A,z):
    F=lambda b:np.sum(np.exp(A*np.log((lambda I:I/I[0])(ive(np.arange(1,60),b))))) if True else 0
    z0,z1=z,z+1e-4; f0,f1=F(z0),F(z1)
    for _ in range(80):
        if f1==f0 or not np.isfinite(f1): break
        z2=z1-f1*(z1-z0)/(f1-f0); z0,f0,z1=z1,f1,z2; f1=F(z1)
        if abs(z1-z0)<1e-13: break
    return z1,abs(f1)
best={}
for N in (4,8,16,32):
    b_=None
    for y in np.linspace(2.7,5,24):
        for x in np.linspace(.2,1.6,8):
            z,f=newt(N*N,complex(x,y))
            if f<1e-7 and z.real>.01 and 2<z.imag<6: v=(N*N/z).real; b_=(v,z) if b_ is None or v>b_[0] else b_
    best[N]=b_
print('    2D SU(2) Wilson: zero with largest Re(N^2/b), 2<Im b<6:',{N:('%.2f at b=%.3f%+.3fi'%(v[0],v[1].real,v[1].imag) if v else None) for N,v in best.items()})
vals=[best[N][0] for N in (4,8,16,32) if best[N]]
doc={8:2.0261,16:0.4590,32:0.2789}
ck('../check_region.log: "max Re(N^2/b)" over the zeros of Z_b(N), N=8,16,32',all(best[N][0]<=v+1e-3 for N,v in doc.items()),' '.join(f'N={N}: log {v}, found {best[N][0]:.2f}' for N,v in doc.items()),planted=True)
ck('2D SU(2) WILSON action satisfies the zero-free hypothesis with a(b)=1/b (some R1 for all N)',len(vals)<4 or vals[-1]<5*max(vals[0],1),'max Re(N^2 a) grows with N',planted=True)
CC=2.0; bz=lambda w:1+1/w+CC*np.log(1+1/w); r=.7
invb=lambda b:1/brentq(lambda z:1+z+CC*math.log(1+z)-b,1e-9,b)
R1=3.0; worst=9e9; sup=[]; zc=[]
for N in (4,8,16,32,64):
    A=N*N; c,M=region4(A,R1,r,bz); zc.append(c); sup.append(M); al,be=invb(9.),invb(5.); t=R1/A; mJ=max(D2(b,A) for b in np.linspace(5,9,9))
    if 1.5*t>al*.98: continue   # no real point left of the slit yet at this size
    x=np.linspace(1.5*t,al*.98,40); om=harm(al-t,be-t,2*r-t,x-t)
    for w,o in zip(x,om):
        d=D2(bz(w).real if hasattr(bz(w),'real') else bz(w),A)
        if d>1e-280 and mJ>1e-280: worst=min(worst,(1-o)*np.log(max(M,1))+o*np.log(mJ)-np.log(d))
ck('2D SU(2) Wilson with the corrected map b=1+1/a+2 log(1+1/a), R1=3',worst>-1e-9 and all(c==[0,0] for c in zc),f'zero counts {zc}, min log slack {worst:.3f}, sup|D| {np.round(sup,2)}')
hkD=lambda A:4*math.log(sum(math.exp(-A*(d*d-1)/2) for d in range(1,4000)))-math.log(sum(math.exp(-4*A*(d*d-1)/2) for d in range(1,4000)))
ck('Theorem 6(ii) read literally for R<R_1 (D bounded as R->0), 2D SU(2) heat kernel',hkD(1e-5)<10,f'D(R)= '+' '.join(f'{hkD(x):.2f}' for x in (.3,1e-2,1e-3,1e-5))+' at R=.3,1e-2,1e-3,1e-5: grows like 1.5 log(1/R)',planted=True)
# 1c. planted: 2D Ising (Kaufman), claim a zero-free half-strip |Im K|<0.15, Re K>0.1
def kauf(K,n,parts=False):
    K=complex(K); c=np.cosh(2*K)/np.tanh(2*K); l=np.arange(2*n); g=np.arccosh(c-np.cos(np.pi*l/n)+0j)
    g[0]=2*K+np.log(np.tanh(K)); g[n]=2*K-np.log(np.tanh(K)); o,e=g[1::2],g[0::2]
    ls=lambda v,s:np.sum(n*v/2*np.sign(v.real+1e-300)+0j)   # factor exp(n|g|/2)
    P=lambda v,s:(np.sum(np.where(v.real>=0,1,-1)*n*v/2),np.prod(1+s*np.exp(-n*v*np.where(v.real>=0,1,-1))))
    lo,po=P(o,1); lm,pm=P(o,-1); le,pe=P(e,1); lf,pf=P(e,-1); sg=(-1)**np.sum(e.real<0)
    if parts: return 0.5*(np.sum(np.abs(o.real))-np.sum(e.real))   # gap of the n-site transfer matrix
    lead=lo; return lead+n*n/2*np.log(np.sinh(2*K))-n*n*np.log(np.cosh(K))*0-0.0, (po+pm+np.exp(le-lo)*(pe+sg*pf))/2   # log-part, factor ; Z = 2^{n^2/2}*exp*factor
def lZ(K,n): L,f=kauf(K,n); return L+n*n/2*np.log(2)+np.log(f)
def brute(n,K):
    N=n*n; s=1-2*((np.arange(2**N)[:,None]>>np.arange(N))&1).reshape(-1,n,n).astype(np.int8); E=np.zeros(2**N,int)
    E+=np.sum(s*np.roll(s,1,1),(1,2),dtype=int)+np.sum(s*np.roll(s,1,2),(1,2),dtype=int); v,c=np.unique(E,return_counts=True)
    return lambda K:np.sum(c*np.exp(v*K)), (v,c)
b4,(v4,c4)=brute(4,0); b2,(v2,c2)=brute(2,0)
err=max(abs(np.exp(lZ(K,4))/b4(K)-1) for K in (.2,.44,.48,.7,.3+.1j,.36+.19j)); ck('Kaufman = enumeration 4x4 (real and complex K)',err<1e-9,f'rel err {err:.1e}')
def nearest(n):
    F=lambda K:kauf(K,n)[1]; best=None
    for x in Kc_-np.array([.1,.3,.5,.8,1.1])/n:
        for y in np.array([.5,.7,.8,.9,1.1])/n:
            z=complex(x,y)
            for _ in range(60):
                h=1e-6; f=F(z); st=f*2*h/(F(z+h)-F(z-h)); st*=min(1,.05/n/max(abs(st),1e-300))*1.0 if abs(st)>.3/n else 1; z-=st
                if abs(st)<1e-13: break
            if abs(st)<1e-9 and .2<z.real<.6 and 1e-6<z.imag<.5 and (best is None or z.imag<best.imag): best=z
    return best
Kc_=math.log(1+math.sqrt(2))/2
zs={n:nearest(n) for n in (8,16,32,64)}
print('    lowest zeros:',{n:(round(z.real,4),round(z.imag,4),'n Im=%.3f'%(n*z.imag)) for n,z in zs.items()})
ck('strip |Im K|<0.15 free of zeros for 2D Ising',all(z is None or z.imag>=.15 for z in zs.values()),'zeros found inside for every n',planted=True)
gp=[(n,kauf(.6,n,True)) for n in (8,16,32,64)]; aK=math.exp(-math.pi*.6/.3)
ck('conclusion "gap >= c a(K)" for 2D Ising at K=0.6',gp[-1][1]/aK>1e-3,'gap_n/a: '+' '.join(f'{x/aK:.1e}' for _,x in gp),planted=True)
D2I=lambda K,n:(4*lZ(K,n)-lZ(K,2*n)).real
Kc=math.log(1+math.sqrt(2))/2; ck('test passes at fixed n a(K) at K_c',D2I(Kc,64)<eta,'D(K_c)= '+' '.join(f'{D2I(Kc,n):.4f}' for n in (16,32,64)),planted=True)

print('## 2. u(n) >= u(2n) in 2D Ising')
D4=lambda K:4*math.log(b2(K))-math.log(b4(K)); L3=3*math.log(2)
v=[(K,D4(K)-L3) for K in (1,1.5,2,3)]; ck('n=2, enumeration only: D(2)>3 log 2 at large K, limit 3 log 2',all(x>0 for _,x in v),' '.join(f'K={k}:{x:.2e}' for k,x in v)+' -> D must decrease, so u(2)<u(4) somewhere')
dD=(D4(1.0001)-D4(.9999))/2e-4; ck('sign u(2)-u(4)<0 at K=1 (enumeration)',dD<0,f'dD/dK={dD:.3e}')
mp.mp.dps=60
def mlZ(K,n):
    K=mp.mpf(K); c=mp.cosh(2*K)*mp.coth(2*K); g=[mp.acosh(c-mp.cos(mp.pi*l/n)) for l in range(2*n)]; g[0]=2*K+mp.log(mp.tanh(K))
    o,e=g[1::2],g[0::2]; pr=lambda v,f:mp.fprod(2*f(n*x/2) for x in v)
    return mp.log((2*mp.sinh(2*K))**(mp.mpf(n*n)/2)/2*(pr(o,mp.cosh)+pr(o,mp.sinh)+pr(e,mp.cosh)+pr(e,mp.sinh)))
def u(n,K=mp.mpf('0.48'),h=mp.mpf(10)**-15): return (mlZ(K+h,n)-mlZ(K-h,n))/(2*h)/(2*n*n)
us={n:u(n) for n in (8,16,32,64)}; d=[float(us[n]-us[2*n]) for n in (8,16,32)]
ck('K=0.48: u(16)-u(32)=-4.0e-5, u(32)-u(64)=-1.4e-6',abs(d[1]+4.0e-5)<1e-6 and abs(d[2]+1.4e-6)<1e-7,f'n=8,16,32: {d}')
print('## 3. Theorem 4')
rng=np.random.default_rng(5); bad=0; tight=9
for _ in range(20000):
    Q=rng.integers(1,6); q=Q+1; k=10.0**rng.uniform(-9,-1.2)/(3*(Q+1)**2)
    top=1-np.sqrt(3*k)*rng.uniform(0,1.2,rng.integers(0,Q+3)); tail=k*rng.dirichlet(np.ones(6))*rng.uniform(0,3)
    y=np.concatenate([top,tail]); S=y.sum(); lhs=np.sum(y*(1-y)**2)
    Z=[1+np.sum(y**j) for j in (1,2,3)]; Y=np.concatenate([[1.],y]); ec=0.5*np.sum(np.outer(Y,Y)*np.subtract.outer(Y,Y)**2)/Z[1]**2; kap=(1+S)**2*ec; bad+= lhs>kap*(1+1e-9)+1e-18
    if S<=Q and kap<1/(3*(Q+1)**2):
        x=np.sort(np.concatenate([[1.],y]))[::-1]; s=x[q:].sum(); bad+= s>9/4*kap*(1+1e-6)+1e-15; tight=min(tight,(9/4*kap+1e-300)/(s+1e-300))
        e=np.zeros(q+2); e[0]=1
        for t in x: e[1:]+=t*e[:-1].copy()
        bad+= e[q+1]>9/4*kap*(q+1)**q/math.factorial(q)*(1+1e-6)+1e-15
ck('counting and tail bound on 20000 spectra',bad==0,f'violations {bad}, smallest bound/tail {tight:.3f}')
def rect(K,m,n):   # torus m x n, n-site transfer matrix, time m
    K=mp.mpf(K); c=mp.cosh(2*K)*mp.coth(2*K); g=[mp.acosh(c-mp.cos(mp.pi*l/n)) for l in range(2*n)]; g[0]=2*K+mp.log(mp.tanh(K)); o,e=g[1::2],g[0::2]
    pr=lambda v,f:mp.fprod(2*f(m*x/2) for x in v)
    return mp.log((2*mp.sinh(2*K))**(mp.mpf(m*n)/2)/2*(pr(o,mp.cosh)+pr(o,mp.sinh)+pr(e,mp.cosh)+pr(e,mp.sinh)))
cc={n:float(n*(rect('0.48',n,n)-2*rect('0.48',2*n,n)+rect('0.48',3*n,n))) for n in (16,32,64)}
ck('"c alone decides the test" (verdict item 3): n decoupled 2D Ising layers, K=0.48',cc[64]>1e-6,f'3D stack c = {cc} -> 0, while S -> 2^n-1 so every (T_q) fails',planted=True)
cK={n:float(rect(mp.log(1+mp.sqrt(2))/2,n,n)-2*rect(mp.log(1+mp.sqrt(2))/2,2*n,n)+rect(mp.log(1+mp.sqrt(2))/2,3*n,n)) for n in (32,64)}; print('    c at K_c:',cK)

print('## 4. Theorems 5, 5 prime, constants')
th=1.125+math.sqrt(1.125**2-1); m1=1e9
for k in range(7,4000):
    j=math.ceil(math.log2(48+5.8*k)); assert k-j>=0; ln=math.log(4)+k*math.log(2); lM=math.log(385)+4*ln
    m=math.ceil(5.046*(math.log(4)+lM-math.log(eta))); le=-math.log(C0)+2.0**j*math.log(C0*eta)
    tot=np.logaddexp(np.logaddexp(m*math.log(th)+le,m*math.log(th)+lM-m*math.log(2)),lM-m*math.log(2)); m1=min(m1,math.log(eta)-tot)
ck("5': sum < eta for 7<=k<4000, k-j_k>=0",m1>0,f'T_m base {th:.6f}, smallest log margin {m1:.3f}')
ck('4.1: D(n\') <= 60000 C0^-1 (C0 eta)^16 <= 1e-7',6e4/C0*(C0*eta)**16<1e-7 and eta<1/6912,f'{6e4/C0*(C0*eta)**16:.2e}')
bs=lambda D,n,hi:brentq(lambda b:D(b,n)-eta,1e-3,hi); ok=True; rat=[]
for nm,Df,ns,fac,hi in (('1D',D1,[8,16,32,64,128],2,20),):
    B=[bs(Df,n,hi) for n in ns]
    for i in range(1,len(ns)):
        g_=np.linspace(1e-3,B[i],4000); K=np.max(np.gradient([Df(x,ns[i]) for x in g_],g_)); lhs=B[i]-B[i-1]; ok&=lhs>=.703*eta/K; rat.append(lhs/(.703*eta/K))
        rho=min(1,4*B[i-1],abs(complex(0,math.pi/4))); ok&= B[i]>=B[i-1]+rho/64
ck('Theorem 5 and disc step on 1D Ising',ok,f'step/(0.703 eta/K) = {np.round(rat,2)}')

print('## 5. photons, Potts, heat kernel, scaling')
def epst(L,nm=14):
    r=np.arange(-nm,nm+1); X=np.meshgrid(*r[None].repeat(3,0),indexing='ij'); d=sum((x*l)**2 for x,l in zip(X,L)); 
    # Ewald for sum' |mL|^-4 in 3D
    V=np.prod(L); a=math.pi/V**(2/3); d=d.ravel(); d=d[d>0]; A=a*d; s=np.sum(np.exp(-A)*(1+A)/d**2)
    k=sum((x/l)**2 for x,l in zip(X,L)).ravel()*math.pi**2; k=k[k>0]
    from scipy.integrate import quad
    # reciprocal: (pi^{3/2}/V) int_0^a t^{1/2-... }: term = pi^{1.5}/V * int_0^a t^{-1/2} e^{-k/t} dt (Gamma(2)=1)
    kk,cn=np.unique(np.round(k,9),return_counts=True); sel=kk<40*a
    rec=sum(c*quad(lambda t:t**-.5*math.exp(-q/t),0,a)[0] for q,c in zip(kk[sel],cn[sel]))
    return s+math.pi**1.5/V*(rec+2*math.sqrt(a))-a*a/2
def photon(T,L,e2,nm=12):
    V=np.prod(L); cas=T*V/math.pi**2*epst(L); r=np.arange(-nm,nm+1); X=np.meshgrid(r,r,r,indexing='ij'); k=2*np.pi*np.sqrt(sum((x/l)**2 for x,l in zip(X,L))).ravel(); k=k[k>0]
    osc=-2*np.sum(np.log1p(-np.exp(-T*k))); n=np.arange(-400,401.); z=0
    for i in range(3): g=L[i]**2/V; z+=np.log(np.sum(np.exp(-T*e2*g*n*n/2)))+np.log(np.sum(np.exp(-T*2*np.pi**2/e2*g*n*n)))
    return cas+osc+z
sym=photon(1,[2,1,1],3.)-photon(2,[1,1,1],3.); D0=15*photon(1,[1,1,1],2*np.pi)
base={T:photon(T,[1,1,1],1.)for T in(1,2,3)}
def zm(T,e2): n=np.arange(-2000,2001.); return 3*(np.log(np.sum(np.exp(-T*e2*n*n/2)))+np.log(np.sum(np.exp(-T*2*np.pi**2/e2*n*n))))
cph=lambda e2:sum(s*(base[T]-zm(T,1.)+zm(T,e2)) for T,s in((1,1),(2,-2),(3,1))); G=np.exp(np.linspace(math.log(.02),math.log(2*np.pi),300)); Dm=[15*(base[1]-zm(1,1.)+zm(1,e)) for e in G]
ck('photons: axis symmetry, D min 32.98 at e2=2pi, c>=0.457',abs(sym)<1e-8 and abs(D0-32.98)<.01 and abs(min(Dm)-D0)<1e-3 and min(map(cph,G))>.457,f'sym {sym:.1e}, D {D0:.4f}, min c {min(map(cph,G)):.5f}')
def potts(q,b):   # n=2 (double bonds) and n=4, vectors by orbit of start state
    B=np.exp(b*np.eye(q)); 
    def lz(n):
        W=np.ones((1,)*n); 
        for i in range(n): 
            s=[1]*n; 
            if n==2 or True: idx=np.ix_(*[range(q)]*n)
        g=np.indices((q,)*n); E=sum((g[i]==g[(i+1)%n]) for i in range(n)); W=np.exp(b*E)
        seen={}; 
        def canon(t): m={}; return tuple(m.setdefault(x,len(m)) for x in t)
        tot=0
        for t in itertools.product(range(min(q,n)),repeat=n):
            if canon(t)!=t: continue
            k=max(t)+1; orb=math.perm(q,k); v=np.zeros((q,)*n); v[t]=1
            for _ in range(n):
                v=v*W
                for ax in range(n): v=np.moveaxis(np.tensordot(B,v,(1,ax)),0,ax)
            tot+=orb*v[t]
        return math.log(tot)
    return 4*lz(2)-lz(4)
bc=math.log(1+math.sqrt(10)); mx=max(potts(10,bc*x) for x in (1.03,1.05,1.067,1.08,1.1)); ck('Potts q=10: max D(2)=7.039 > 3 log 10',abs(mx-7.039)<2e-3,f'{mx:.4f} vs {3*math.log(10):.4f}')
hk=lambda x:sum(math.exp(-x*(d*d-1)/2) for d in range(2,60))-1; xs=brentq(hk,.1,1); print(f'    heat kernel: |Z-1|<1, hence Z nonzero, for Re A > {xs:.4f} (a proof; the document only quotes a zero search, max Re A = 0.277)')
b1=11/(3*math.pi**2); print(f'    b1={b1:.4f}, pi b1/2={math.pi*b1/2:.4f}')
rt=[]
for s in (10,1e2,1e3,1e4):
    beta=brentq(lambda x:x/b1-51/121*math.log(x/b1)-s,b1*2,b1*(s+50)); rt.append(math.exp(s-beta/b1))
ck('C2 with the PURE exponential a=exp(-b/b1) (critical strip), two-loop trajectory: a(beta_N)/a_N bounded below',rt[-1]/rt[0]>.5,'ratio at s=10,1e2,1e3,1e4: '+' '.join(f'{x:.3f}' for x in rt),planted=True)
print(f'RESULT failures: {fails} time {time.time()-T0:.0f}s')
