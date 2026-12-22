# Referee 1, own program. Floating point; checks of numbers and mechanisms, not proofs.
import math, time, numpy as np
from scipy.special import ive
t0=time.time(); pi=math.pi
S=[(0.,.5),(.5,0.),(.5,.5)]            # colour shifts (sigma_0,sigma_1)
def say(*a): print(*a,flush=True)
# ---- 1. continuum number of (6.4), summed over winding of the log, two routes
def bound64(S,den=4,R=12):
    s=0.
    for a,b in S:
        x=np.arange(-R,R+1)+a; y=np.arange(-R,R+1)+b; z=np.arange(-den*R,den*R+1)/den
        n=np.sqrt(x[:,None,None]**2+y[None,:,None]**2+z[None,None,:]**2)
        s+=-16*np.log1p(-np.exp(-8*pi*n)).sum()
    return s
def bound64_theta(S,den=4):
    # -log(1-e^{-A n}) = sum_k e^{-kAn}/k and e^{-c n} = int_0^inf dt c/(2 sqrt(pi) t^1.5) e^{-c^2/4t - n^2 t}
    u=np.linspace(-9,9,6001); t=np.exp(u); w=np.full(u.size,u[1]-u[0]); w[0]=w[-1]=w[0]/2
    k=np.arange(-60,61)
    th=lambda sh,sc: np.exp(-np.outer(t,((k+sh)*sc)**2)).sum(1)
    s=0.
    for a,b in S:
        T=th(a,1.)*th(b,1.)*np.exp(-np.outer(t,(np.arange(-400,401)/den)**2)).sum(1)
        for m in range(1,6):
            c=8*pi*m; s+=16/m*(w*t*c/(2*math.sqrt(pi)*t**1.5)*np.exp(-c*c/(4*t))*T).sum()
    return s
v1=bound64(S); v2=bound64_theta(S)
say(f"1  bound (6.4): direct {v1:.6e}  heat-kernel route {v2:.6e}  claimed 3.2905e-04  ok={abs(v1-3.2905e-4)<1e-8 and abs(v2-v1)<1e-9}")
bad=bound64([(0.,.5),(.5,0.),(.5,0.)]); say(f"1x planted (third colour shifted in one direction only): {bad:.6e}  caught={abs(bad-3.2905e-4)>1e-6}")
bad=bound64(S,den=1); say(f"1x planted (p_2 in Z instead of Z/4): {bad:.6e}  caught={abs(bad-3.2905e-4)>1e-6}")
# ---- 2. exact continuum value of Gamma_cont(4): windings not both even, 4L^2 sum g(wL), l=1,L=4
def gcont():
    s=0.; u=np.linspace(-12,6,9001); t=np.exp(u); du=u[1]-u[0]; k=np.arange(-40,41)
    for a,b in S:
        th=lambda sh: np.exp(-np.outer(t,(2*pi*(k+sh))**2)).sum(1)
        w=np.arange(-30,31); e=np.exp(-np.outer(1/(4*t),(4.*w)**2)); A=e.sum(1); B=e[:,(w%2)==0].sum(1)
        s+=4*16*(du*th(a)*th(b)/(4*pi*t)*(A*A-B*B)).sum()
    return s
G=gcont(); say(f"2  exact continuum limit of Gamma(l,4l): {G:.6e}  below (6.4): {0<G<v1}")
# ---- 3. lattice Gamma(l,4l) by the full 4D momentum sum of log Delta
def lapl(l,L,s):
    p=lambda n,sh:4*np.sin(pi*(np.arange(n)+sh)/n)**2
    return p(l,s[0])[:,None,None,None]+p(l,s[1])[None,:,None,None]+p(L,0)[None,None,:,None]+p(L,0)[None,None,None,:]
def gam(l,k=4): return sum(-(4*np.log(lapl(l,k*l,s)).sum(dtype=np.longdouble)-np.log(lapl(l,2*k*l,s)).sum(dtype=np.longdouble)) for s in S)
ref={2:2.9099e-3,3:9.7484e-4,4:6.2423e-4,6:4.4154e-4,8:3.8862e-4}
for l in ref: g=float(gam(l)); say(f"3  Gamma({l},{4*l})={g:.5e} document {ref[l]:.4e} ok={abs(g-ref[l])<2e-7}")
say(f"3  Gamma(8,24)={float(gam(8,3)):.3e} (ratio 3, compare 1/88={1/88:.3e})")
# ---- 4. Lemma 6.1 mechanism with a synthetic positive metric, symbol 1 + O(|p|)
prs=[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]; rng=np.random.default_rng(5)
P=[(lambda q:q@q.T/4)(rng.normal(size=(6,6))) for _ in range(4)]; Aa=[(lambda q:.10*(q-q.T))(rng.normal(size=(6,6))) for _ in range(4)]
def usum(l,L,s,H0):
    g=[2*pi*(np.arange(l)+s[0])/l,2*pi*(np.arange(l)+s[1])/l,2*pi*np.arange(L)/L,2*pi*np.arange(L)/L]; tot=0.
    a2,a3=[x.ravel() for x in np.meshgrid(g[2],g[3],indexing='ij')]
    for p0 in g[0]:
        for p1 in g[1]:
            p=np.stack([np.full(a2.size,p0),np.full(a2.size,p1),a2,a3]); q=np.exp(1j*p)-1
            H=np.tile(H0.astype(complex),(a2.size,1,1))
            for j in range(4): H+=(1-np.cos(p[j]))[:,None,None]*P[j]*.3+(np.sin(p[j]))[:,None,None]*1j*Aa[j]
            d=np.zeros((a2.size,6,4),complex)
            for f,(m,n) in enumerate(prs): d[:,f,n]+=q[m]; d[:,f,m]-=q[n]
            K=np.conj(d.transpose(0,2,1))@H@d
            e3=sum(np.linalg.det(K[:,[[i] for i in I],I]).real for I in ([0,1,2],[0,1,3],[0,2,3],[1,2,3]))
            D=(abs(q)**2).sum(0); r=e3/D**3; assert r.min()>0
            tot+=-.5*np.log(r).sum()
    return tot
for name,H0 in (("H(0)=1",np.eye(6)),("planted H(0)=diag(4,1,1,1,1,1)",np.diag([4.,1,1,1,1,1]))):
    row=[]
    for M in (4,6,8,10): row.append((M,sum(4*usum(M,4*M,s,H0)-usum(M,8*M,s,H0) for s in S)))
    say("4 ",name,"  4 sum_4 u - sum_8 u:",", ".join(f"M={m}: {x:.3e} (times M {m*x:.3e})" for m,x in row))
# ---- 5. Lemma 4.2 on random near-solutions; 6. arithmetic of Prop 6.3
def qm(a,b): return np.stack([a[0]*b[0]-(a[1:]*b[1:]).sum(0),*(a[0]*b[1:]+b[0]*a[1:]+np.cross(a[1:],b[1:],axis=0))])
n=400000; sc=10**rng.uniform(-4,-.9,n)
def near(c): x=np.array(c,float)[:,None]+sc*rng.normal(size=(4,n)); return x/np.sqrt((x*x).sum(0))
W=[near(c) for c in ([0,1,0,0],[0,0,1,0],[1,0,0,0],[-1,0,0,0])]; N=lambda x:np.sqrt((x*x).sum(0))
an=lambda a,b:N(qm(a,b)+qm(b,a)); cm=lambda a,b:N(qm(a,b)-qm(b,a))
eta=np.maximum.reduce([an(W[0],W[1])]+[cm(W[i],W[j]) for i in (0,1) for j in (2,3)]); ok=eta<=.1
say(f"5  Lemma 4.2: {ok.sum()} cases, max |w_2|/eta={(N(W[2][1:])/eta)[ok].max():.3f} (claim 1.02), max dist/eta={(N(W[2]-np.array([[1.],[0],[0],[0]]))/eta)[ok].max():.3f} (claim 1.1), min |W2W3+W3W2|={an(W[2],W[3])[ok].min():.4f}")
x=1/88; s=math.expm1(x); p4=2*x+2*s*s; s4=math.expm1(p4); say(f"6  Prop 6.3 at P=1/88: S/P={s/x:.4f}<=1.01 p4/P={p4/x:.4f}<=2.03 S4/P={s4/x:.4f}<=2.06 D(2n)/P^2={(4*s*s+2*s4*s4)/x**2:.3f}<=13; rate {math.log(1/.044)/4:.4f}")
be=200.; say(f"6  1x1 torus: exact/Gaussian at 200 = {(ive(0,be)-math.exp(-2*be))/be/((2*pi)**-.5*be**-1.5):.6f}")
say(f"time {time.time()-t0:.1f} s")
