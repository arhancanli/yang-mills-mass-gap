# Referee program, written from scratch (does not import or copy ../check_zeros.py). Floating point, a test and not a proof.
# General form of the lemma in dimension d with Nb unit-bounded terms per site: |Z_n(b)|<=exp(Nb n^d |b|),
#   D = 2^d log Z(n) - log Z(2n),  |D(b)| <= max(C1, 8*2^d*Nb*R/(1-u)) n^d exp(-c1*om*n),  om=(1-u)/(2 log(R/b0)).   (d=4,Nb=6 gives 768)
import math, cmath, itertools, time, numpy as np, mpmath as mp
from scipy.special import ive
import scipy.sparse as sp, scipy.sparse.linalg as sla
T0=time.time(); pi=math.pi; FAIL=[]
def ok(name,c,extra=""):
    print(("  ok   " if c else "  FAIL ")+name+(" | "+extra if extra else ""));  FAIL.append(name) if not c else None

print("1. rectangle -w<Re z<b+w, |Im z|<w: Green function G=-log|psi(b)| by images, checked against Jacobi sn")
def green(b,w):
    g=lambda t: -math.log(math.tanh(pi*t/(4*w))) if pi*t/(4*w)<15 else 2*math.exp(-pi*t/(2*w))
    l=b+2*w; return sum(g((2*k+1)*l-2*w)-2*g((2*k+1)*l)+g((2*k+1)*l+2*w) for k in range(40))
def one_minus_u(b,w): return -math.expm1(-green(b,w))
def u_sn(b,w):
    mp.mp.dps=60; a=mp.mpf(b)/2+w; q=mp.exp(-mp.pi*2*w/a); m=mp.mfrom(q=q); K=mp.ellipk(m)
    H=lambda x: mp.ellipfun('sn',K*(x-mp.mpf(b)/2+1j*mp.mpf(w))/a,m=m)
    A,B=H(mp.mpf(0)),H(mp.mpf(b)); return float(1-abs((A-B)/(A-mp.conj(B))))
e=max(abs(u_sn(b,w)/one_minus_u(b,w)-1) for b,w in ((1,1),(2,.5),(3,.4),(5,.6)))
ok("two formulas for 1-u agree",e<1e-9,"max rel diff %.1e"%e)
r=[one_minus_u(b,1.0)*math.exp(pi*b/2) for b in (.01,.1,.5,1,2,4,8,16)]
ok("1-u >= 0.839 exp(-pi b/2w) for all b/w",min(r)>.839,"ratios %s ; limit 2(1-e^-pi)^2=%.4f"%(" ".join("%.3f"%x for x in r),2*(1-math.exp(-pi))**2))

def bound_log(n,d,Nb,b,R,oneu,b0,c1,C1,om=None):
    om=oneu/(2*math.log(R/b0)) if om is None else om
    return math.log(max(C1,8*2**d*Nb*R/oneu))+d*math.log(n)-c1*om*n

print("2. 1D Ising ring (d=1,Nb=1), Z=cosh^n(1+tanh^n): all zeros on |Im b|=pi/4; rectangle with w=pi/4; b0=0.3")
def logD1(n,b):
    lt=math.log1p(-2/(math.exp(2*b)+1))*n           # log tanh^n
    x=math.exp(lt); return math.log(2)+lt if x<1e-8 else math.log(2*math.log1p(x)-math.log1p(x*x))
b0=.3; c1=-math.log(math.tan(b0)); C1=4.0
sup=max(abs(2*cmath.log(1+cmath.tanh(z)**n)-cmath.log(1+cmath.tanh(z)**(2*n)))/(n*math.exp(-c1*n)) for n in range(1,30) for z in [b0*cmath.exp(1j*k*pi/50) for k in range(100)])
ok("(S) on |b|=0.3",sup<=C1,"sup ratio %.3f <= C1=4"%sup)
def run1(omf,wfac=1.0):
    bad=0;cnt=0;sl=[]
    for b in (.5,1,2,3,4,5,6):
        w=pi/4*wfac; R=math.hypot(b+w,w); o=one_minus_u(b,w)
        for n in [int(1.3**k)+1 for k in range(0,75)]:
            B=bound_log(n,1,1,b,R,o,b0,c1,C1,omf(b,w,R,o)); l=logD1(n,b); cnt+=1; bad+=l>B; sl.append(B-l)
    return cnt,bad,min(sl)
c,bad,s=run1(lambda b,w,R,o:None); ok("lemma bound holds",bad==0,"cases %d, violations %d, least log slack %.2f"%(c,bad,s))
c,bad,s=run1(lambda b,w,R,o:.839*math.exp(-pi*b/(4*w))/(2*math.log(R/b0))); ok("PLANTED exponent pi b/(4w) is caught",bad>0,"violations %d of %d, worst %.1e"%(bad,c,s))
c,bad,s=run1(lambda b,w,R,o:None,1.5); ok("PLANTED strip 1.5 x too wide (contains zeros) is caught",bad>0,"violations %d of %d, worst %.1e"%(bad,c,s))
lp=lambda b:(math.log(2**14)/-math.log1p(-2/(math.exp(2*b)+1)))
print("  true least passing n * exp(-2b):"," ".join("%.3f"%(lp(b)*math.exp(-2*b)) for b in (2,4,8,12)),"(exponent pi/2w=2 is sharp here)")

print("3. prefactor in the strip form: least n with bound<2^-13, divided by b*exp(pi b/2w), w=0.467, b0=1/500, c1=1, C1=96, d=4")
def npass(b,koebe):
    w=.467;b0_=1/500;R=math.hypot(b+w,w);lo=math.log(2*(1-math.exp(-pi))**2)-pi*b/(2*w)  # log(1-u) asymptotically
    lr=math.log(4*w/b0_+2) if koebe else math.log(R/b0_); y=1.0
    for _ in range(200): y=2*lr*(13*math.log(2)+max(math.log(96),math.log(768*R)-lo)+4*(math.log(y)-lo))    # n=y/(1-u)
    return y*math.exp(-lo-pi*b/(2*w))/b
for k,t in ((0,"rho=b0/R as printed"),(1,"rho from Koebe")): print("  %-20s"%t," ".join("b=%g:%.0f"%(b,npass(b,k)) for b in (10,1e2,1e3,1e4,1e5,1e6)))

print("4. 2D SU(2) torus (d=2,Nb=1), Z_A=sum_k (2I_k(b)/b)^A, A=n^2, 4n^2: zeros counted by winding, inequality tested")
def F2(z,A):
    z=np.asarray(z,complex); k=np.arange(1,40)[:,None]; I=ive(k,z[None,:]); r=I/I[0]; return (r**A).sum(0)        # Z/(2I_1/b)^A
def logI(z): return np.log(2*ive(1,z)/z)+np.abs(np.real(z))
def wind(f,x0,x1,w,m=4000):
    P=np.concatenate([np.linspace(x0-1j*w,x1-1j*w,m),np.linspace(x1-1j*w,x1+1j*w,m),np.linspace(x1+1j*w,x0+1j*w,m),np.linspace(x0+1j*w,x0-1j*w,m)])
    v=f(P); d=np.angle(np.roll(v,-1)/v); return d.sum()/(2*pi),np.abs(d).max()
def D2(z,n): return 4*np.log(F2(z,n*n))-np.log(F2(z,4*n*n))      # the I_1 factor cancels exactly; F2 near 1 on the discs used
bad=cnt=0;sl=[];info=[]
for n in (2,3,4,6,8):
  for b in (1.5,2.5,4.0,6.0):
    w=2.0
    while True:
        a=[wind(lambda z:F2(z,A),-w+1e-9,b+w,w) for A in (n*n,4*n*n)]
        if all(abs(x[0])<1e-6 and x[1]<1 for x in a): break
        w*=.85
    b0_=min(.5,.9*w); circ=b0_*np.exp(1j*np.linspace(0,2*pi,400)); m=np.abs(D2(circ,n)).max(); R=math.hypot(b+w,w); o=one_minus_u(b,w); u=1-o
    r=(1+u)/2; om=math.log(r/u)/math.log(r*R/b0_); assert om>=o/(2*math.log(R/b0_))
    B=(1-om)*math.log(32*R*n*n/o)+om*math.log(m); d=float(np.abs(D2(np.array([b+0j]),n))[0]); l=math.log(d) if d>0 else -99
    cnt+=1;bad+=l>B;sl.append(B-l); info.append((n,b,w))
ok("three-circle form of the lemma",bad==0,"cases %d, violations %d, least log slack %.2f; zero-free w found: %s"%(cnt,bad,min(sl)," ".join("n%d,b%g:%.2f"%x for x in info[3::4])))
def newton(f,z,it=60):
    for _ in range(it):
        h=1e-6; v=f(np.array([z,z+h,z-h])); dz=v[0]*2*h/(v[1]-v[2]); z-=dz*min(1,.3/abs(dz))
        if abs(dz)<1e-13: break
    return z
zs={}
for A in (16,64):
    S=set()
    for x in np.arange(.5,8,.5):
        for y in np.arange(.5,6,.5):
            z=newton(lambda q:F2(q,A),x+1j*y)
            if abs(F2(np.array([z]),A)[0])<1e-8 and 0<z.real<9 and 0<z.imag<7: S.add((round(z.real,4),round(z.imag,4)))
    zs[A]=sorted(S,key=lambda t:t[1])[:3]
print("  lowest zeros found:",{A:["%.4f%+.4fi"%t for t in v] for A,v in zs.items()})

print("5. (S) with the explicit polymer constants, d=2: Delta=4, alpha=1/2, c1=1")
def b0_poly(d,al=.5,c=1.0): De=8*d-12; x=al/((De+1)+al*De*math.e); return math.log1p(x*math.exp(-al-c)),De
bb,De=b0_poly(2); rat=[]
mp.mp.dps=60
for n in (2,3,4):                                                             # high precision: D is far below double rounding
    for k in range(0,8):
        z=bb*mp.expjpi(mp.mpf(k)/8); r=[mp.besseli(j,z)/mp.besseli(1,z) for j in range(1,8)]
        s=lambda A: mp.fsum(x**A for x in r[1:]); D=4*mp.log1p(s(n*n))-mp.log1p(s(4*n*n)); rat.append(float(abs(D)/(4*n*n*mp.exp(-n))))
ok("|D|<=4 n^2 e^-n on |b|=%.4f"%bb,max(rat)<=1,"largest ratio %.1e"%max(rat))
b4,De4=b0_poly(4); t=math.expm1(1/500); x=t*math.exp(1.5); ok("d=4: Kotecky-Preiss at b0=1/500, c1=1, alpha=1/2",21*x/(1-20*math.e*x)<=.5,"sum %.4f <= 0.5; largest b0 by this count %.5f"%(21*x/(1-20*math.e*x),b4))
def links(p): x,i,j=p; s=lambda v,a:tuple(v[k]+(k==a) for k in range(4)); return ((x,i),(x,j),(s(x,i),j),(s(x,j),i))
def nb(p):
    out=set()
    for (x,a) in links(p):
        for c in range(4):
            if c!=a:
                for sh in (0,1):
                    y=tuple(x[k]-(sh and k==c) for k in range(4)); out.add((y,min(a,c),max(a,c)))
    out.discard(p); return out
p0=((0,0,0,0),0,1); L=[{frozenset([p0])}]
for _ in range(2): L.append({s|{q} for s in L[-1] for p in s for q in nb(p) if q not in s})
ok("plaquette animals containing a given plaquette",all(len(L[k-1])<=(20*math.e)**(k-1) for k in (1,2,3)),"k=1,2,3: %s, bound (20e)^(k-1): 1, 54, 2956"%[len(s) for s in L])

print("6. 2D Ising torus by Kaufman's formula (d=2,Nb=2), complex K")
def lI(K,n):   # log Z/2^(n^2), vector K, n even
    K=np.atleast_1d(np.asarray(K,complex)); S=np.sinh(2*K);C=np.cosh(2*K)
    ch=lambda r:np.arccosh(C*C/S-math.cos(pi*r/n)+0j)*n/2
    lc=lambda x:np.where(x.real>0,x,-x)+np.log1p(np.exp(-2*np.where(x.real>0,x,-x))); ls=lambda x:x+np.log(1-np.exp(-2*x)+0j)
    g0=(2*K+np.log(np.tanh(K)))*n/2; gn=(2*K-np.log(np.tanh(K)))*n/2
    P1=sum(lc(ch(2*r+1)) for r in range(n));P2=sum(ls(ch(2*r+1)) for r in range(n)); P3=sum(lc(ch(2*r)) for r in range(n))
    P4=2*sum(ls(ch(2*r)) for r in range(1,n//2))+np.log(2*np.sinh(g0)+0j)+np.log(2*np.sinh(gn)+0j)
    M=np.max([P1.real,P2.real,P3.real,P4.real],0); s=np.exp(P1-M)+np.exp(P2-M)+np.exp(P3-M)+np.exp(P4-M)
    return s, M+(n*n/2)*np.log(2*S)-math.log(2)-n*n*math.log(2)
def lz(K,n): s,m=lI(K,n); return np.log(s)+m
E=np.zeros(65536);sp_=((np.arange(65536)[:,None]>>np.arange(16))&1)*2-1; G=sp_.reshape(-1,4,4); E=(G*np.roll(G,1,1)).sum((1,2))+(G*np.roll(G,1,2)).sum((1,2))
er=0
for K in (.3,.7,.35+.2j,.2+.5j): z=np.exp(K*E).mean(); er=max(er,abs(np.exp(lz(K,4)[0])/z-1))
ok("Kaufman = brute force on 4x4",er<1e-9,"rel err %.1e"%er)
def zf(n): return lambda K:(lambda s,m:np.exp(np.log(s)+m-m.real-np.log(np.abs(s))))(*lI(K,n))       # unit phase of Z
bad=cnt=0;sl=[];wl=[]
for n in (4,8,16):
  for b in (.2,.3,.38):
    w=.5
    while True:   # half plane trick: Z even in K for even n, so test the rectangle 1e-3<Re<b+w and its mirror image
        a=[wind(zf(N),1e-3,b+w,w,6000) for N in (n,2*n)]
        if all(abs(x[0])<1e-6 and x[1]<1.5 for x in a): break
        w*=.9
    # continuous log along rays from 0 on |z|=b0
    b0_=min(.1,.9*w); m=0
    for th in np.linspace(0,pi,60):
        ray=np.linspace(1e-3,1,200)*b0_*np.exp(1j*th); v=[]
        for N in (n,2*n): l=lz(ray,N); v.append(l.real[-1]+1j*np.unwrap(l.imag)[-1]-1j*2*pi*round(np.unwrap(l.imag)[0]/(2*pi)))
        m=max(m,abs(4*v[0]-v[1]))
    R=math.hypot(b+w,w);o=one_minus_u(b,w);u=1-o;r=(1+u)/2;om=math.log(r/u)/math.log(r*R/b0_)
    B=(1-om)*math.log(64*R*n*n/o)+om*math.log(max(m,1e-12)); d=(4*lz(b,n)-lz(b,2*n)).real[0]; l=math.log(d); cnt+=1;bad+=l>B;sl.append(B-l);wl.append((n,b,w))
ok("below K_c: lemma holds",bad==0,"cases %d, violations %d, least log slack %.2f; w: %s"%(cnt,bad,min(sl)," ".join("n%d,K%g:%.2f"%x for x in wl)))
def near(n):
    f=lambda K:(lambda s,m:s*np.exp(m-lz(.44,n)[0].real))(*lI(K,n)); best=None
    for x in .4407-np.array([.0,.1,.2,.3,.4])/n:      # finite-size window K_c-O(1/n)
        for y in np.linspace(.5,1.2,8)/n:
            z=x+1j*y
            for _ in range(40):
                h=1e-6; v=f(np.array([z,z+h,z-h])); dz=v[0]*2*h/(v[1]-v[2])
                if not np.isfinite(dz): break
                z-=dz*min(1,.3/n/abs(dz))
                if abs(dz)<1e-12: 
                    if z.imag>1e-3 and .3<z.real<.6 and (best is None or z.imag<best.imag): best=z
                    break
    return best
z=[(n,near(n)) for n in (4,8,16,32)]
print("  nearest zero K1(n):"," ".join("n=%d: %.4f%+.4fi (n Im=%.3f)"%(n,a.real,a.imag,n*a.imag) for n,a in z))
print("  D above K_c at K=0.6: "," ".join("n=%d: %.6f"%(n,(4*lz(.6,n)-lz(.6,2*n)).real[0]) for n in (4,8,16)),"; 3 log 2 = %.6f: fails the test, and the zeros pinch"%(3*math.log(2)))
ok("above K_c zeros approach the axis",all(z[i+1][1].imag<.6*z[i][1].imag for i in range(3)))

print("7. variable width: finite-difference Green function G(0,b), symmetric half domain, h=1/20")
def fd(b,wid,h=.05):
    xs=np.arange(-1+h,b+1-h/2,h); idx={};
    for i,x in enumerate(xs):
        for j in range(int(round(wid(x)/h))): idx[(i,j)]=len(idx)
    r,c,v=[],[],[]
    for (i,j),k in idx.items():
        r.append(k);c.append(k);v.append(4.0 if j else 2.0)
        for q,wt in (((i+1,j),1.),((i-1,j),1.),((i,j+1),1.),((i,j-1),1.)):
            if q[1]<0: continue
            wt=wt if j else (.5 if q[1]==0 else 1.)
            if j==0 and q[1]==0: wt=.5
            if q in idx: r.append(k);c.append(idx[q]);v.append(-wt)
    i0=int(round(1/h))-1; rhs=np.zeros(len(idx)); rhs[idx[(i0,0)]]=pi        # -Lap G=2 pi delta, half weight on the axis row
    s=sla.spsolve(sp.csc_matrix((v,(r,c))),rhs); return s[idx[(int(round((b+1)/h))-1,0)]]
g=fd(6,lambda x:1.0); print("  constant width 1, b=6: FD %.4e, exact %.4e"%(g,green(6,1.0)))
neck=lambda x:.3 if 1.5<x<2.5 else 1.0
G=[fd(b,neck) for b in (6,8,10)]; s=[math.log(G[i]/G[i+1])/2 for i in (0,1)]
ok("neck of width 0.3 on [1.5,2.5]: slope unchanged",abs(s[1]-pi/2)<.02,"slopes %.4f %.4f, pi/2=%.4f; G/G_noneck=%.2e"%(s[0],s[1],pi/2,G[2]/fd(10,lambda x:1.0)))
G=[fd(b,lambda x,b=b:1.0 if x<b/2 else .5) for b in (6,8,10)]; s=[math.log(G[i]/G[i+1])/2 for i in (0,1)]
ok("half of [0,b] with width 1, half with 0.5: slope = mean of pi/(2w)=2.356",abs(s[1]-.75*pi)<.04,"slopes %.4f %.4f"%tuple(s))

print("8. theta: 2D U(1) at b=0, path theta from 0 to pi (also starts at Haar measure; |charge density|<=1/2 so growth exp(n^2|theta|/2))")
def Zt(th,A):
    m=np.arange(-400,400)[:,None]; x=(m+th[None,:]/(2*pi)); return (np.sinc(x)**A).sum(0)
for n in (2,4,8):
    A=n*n; zt=newton(lambda q:Zt(q,A),pi+1j*pi/A*1.5); D=(4*np.log(Zt(np.array([pi+0j]),A))-np.log(Zt(np.array([pi+0j]),4*A))).real[0]
    print("  n=%d: D(theta=pi)=%.4f, D(theta=pi/2)=%.2e, nearest zero theta=%.4f%+.4fi, A*Im=%.3f"%(n,D,(4*np.log(Zt(np.array([pi/2+0j]),A))-np.log(Zt(np.array([pi/2+0j]),4*A))).real[0],zt.real,abs(zt.imag),A*abs(zt.imag)))
print("9. table"); C0=3*pi**2/11
for D in (1,2): print("  D=%d: angle %.2f deg, w>%.4f, length exponent<%.4f"%(D,90/(1+D/4),pi/2/(1+D/4)/C0,(1+D/4)*C0))
print("  published lowest SU(2) zeros (read off Fig. 3 of 1112.2734): 4^4: 2.197+0.151i, 6^4: 2.314+0.123i -> C0*Im = %.1f and %.1f deg; shift in Re b %.3f, log(6/4)/C0=%.3f"%(math.degrees(C0*.151),math.degrees(C0*.123),2.314-2.197,math.log(1.5)/C0))
print("RESULT failures:",FAIL,"time %.1fs"%(time.time()-T0))
