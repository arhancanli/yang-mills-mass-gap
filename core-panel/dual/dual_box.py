"""Test G: exact box number P = 2 log Z(1;2^3) - log Z(2;2^3) of the SU(2) theory at level k=1 (K=3), from plain Z_2 gauge theory with all 64 twists.
Test H: growth of P with log b on the smallest SU(2) tori (one site in the cross-section), Monte Carlo."""
import numpy as np, itertools, math, time
t0=time.time()
S=list(itertools.product((0,1),repeat=3)); ls={(x,m):i for i,(x,m) in enumerate((x,m) for x in S for m in range(3))}
mv=lambda x,m:tuple((x[i]+(i==m))%2 for i in range(3))
def bit(l): return 1<<ls[l]
pl=[(x,m,n) for x in S for m,n in ((0,1),(0,2),(1,2))]
pmask=[bit((x,m))^bit((mv(x,m),n))^bit((mv(x,n),m))^bit((x,n)) for x,m,n in pl]
star=[sum(0,) if False else 0 for _ in S]
for i,x in enumerate(S):
    for m in range(3):
        star[i]^=bit((x,m)); y=tuple((x[j]-(j==m))%2 for j in range(3)); star[i]^=bit((y,m))
# gauge reduction: echelon basis of star vectors (rank 7); representative = clear pivot bits
piv=[]; 
for v in star:
    for p,w in piv:
        if v>>p&1: v^=w
    if v:
        p=v.bit_length()-1; piv=[(q,w^(v if w>>p&1 else 0)) for q,w in piv]+[(p,v)]
pb={p for p,_ in piv}; free=[i for i in range(24) if i not in pb]; assert len(free)==17
idx=np.arange(2**17); U=np.zeros(2**17,np.int64)
for a,f in enumerate(free): U|=((idx>>a)&1)<<f
pc8=np.array([bin(i).count('1') for i in range(4096)],np.int8); pc=lambda x:pc8[x&4095]+pc8[(x>>12)&4095]
def rep(u):
    for p,w in piv:
        if u>>p&1: u^=w
    return sum(((u>>f)&1)<<a for a,f in enumerate(free))
cen=[rep(sum(bit((x,m)) for x in S if x[m]==0)) for m in range(3)]
hist=np.zeros((2**17,25),np.int32)
for g in range(128):
    d=0
    for a,(p,w) in enumerate(piv):
        if g>>a&1: d^=w
    c=pc(U^d); hist[idx,c]+=1
neg={}
for m in itertools.product((0,1),repeat=3):       # twists of planes 01,02,12 : flip plaquettes with x_m=x_n=0
    n_=np.zeros(2**17,np.int8)
    for (x,a,b),mk in zip(pl,pmask):
        s=pc(U&mk)&1; k={(0,1):0,(0,2):1,(1,2):2}[(a,b)]
        if m[k] and x[a]==0 and x[b]==0: s=1-s
        n_+=s.astype(np.int8)
    neg[m]=n_
def wht(v):
    v=v.reshape((2,)*17).astype(float)
    for a in range(17):
        x,y=np.take(v,0,a),np.take(v,1,a); v=np.stack((x+y,x-y),a)
    return v.ravel()
def run(t):       # t = weight of a spin-1/2 sheet. weight per plaquette 1 + t s
    a,b=1+t,1-t
    k=hist@(a**(24-np.arange(25.))*b**np.arange(25.))/128/2**0
    Z1={};Z2={}
    for m in neg:
        V=a**(24.-neg[m])*b**(1.*neg[m]); F=wht(V); VV=wht(F*F)/2**17
        for c in itertools.product((0,1),repeat=3):
            s=(cen[0] if c[0] else 0)^(cen[1] if c[1] else 0)^(cen[2] if c[2] else 0)
            Z1[m,c]=V.sum()*k[s]/2**17; Z2[m,c]=(VV*k*k[idx^s]).sum()/2**34
    def pf(m,c): return (m[0]*c[2]+m[1]*c[1]+m[2]*c[0])%2
    T=list(itertools.product((0,1),repeat=3)); out=[]
    ad=lambda x,y:tuple((i+j)%2 for i,j in zip(x,y))
    def mod(Z,m,c): return sum((-1)**pf(ad(m,u),ad(c,v))*Z[u,v] for u in T for v in T)/8
    o=(0,0,0); m1,c1=(1,0,0),(0,0,1)
    A1,A2=mod(Z1,o,o),mod(Z2,o,o)
    return 2*math.log(A1)-math.log(A2), mod(Z2,m1,c1)/A2, 2*math.log(Z1[o,o])-math.log(Z2[o,o]), 2*math.log(mod(Z1,m1,o))-math.log(mod(Z2,m1,o)), A2
sd=math.sqrt(2)-1
print("G: K=3. t, P(level 1), Z(B)/Z on 2^4 for a twist with Pf odd, P(plain Z_2), P in the twisted sector (>= log 2 at self-dual)")
for t in (0.05,0.1,0.15,0.2,0.25,0.3,0.35,sd,0.45,0.5,0.6,0.7,0.8,0.9,0.999):
    r=run(t); print("%.4f  %.5f  %+.4e  %.5f  %.5f"%((t,)+r[:4]))
for t in (0.2,0.3): print("duality of P: t=%.1f %.10f  dual %.10f"%(t,run(t)[0],run((1-t)/(1+t))[0]))
print("log(8/5)=%.5f"%math.log(1.6)," time %.0f s"%(time.time()-t0))
# ------------------------------------------------ H
rng=np.random.default_rng(5)
def mul(a,b):
    return np.stack([a[0]*b[0]-a[1]*b[1]-a[2]*b[2]-a[3]*b[3],a[0]*b[1]+a[1]*b[0]+a[2]*b[3]-a[3]*b[2],a[0]*b[2]-a[1]*b[3]+a[2]*b[0]+a[3]*b[1],a[0]*b[3]+a[1]*b[2]-a[2]*b[1]+a[3]*b[0]])
con=lambda a:a*np.array([1,-1,-1,-1])[:,None]
def act(L,U,links=None):
    s=0
    for x in range(L):
        for m in range(4):
            for n in range(m+1,4):
                xm=(x+1)%L if m==0 else x
                s=s+1-mul(mul(U[x][m],U[xm][n]),con(mul(U[x][n],U[x][m] if n!=0 else U[(x+1)%L][m])))[0]
    return s
def mc(L,b,R=1500,sw=700):
    U=[[None]*4 for _ in range(L)]
    for x in range(L):
        for m in range(4):
            q=np.zeros((4,R)); q[0]=1; U[x][m]=q
    # start: random torus point
    ph=rng.uniform(0,2*np.pi,(L,4,R))
    for x in range(L):
        for m in range(4):
            f=ph[0,m] if (m or 1) else 0; U[x][m]=np.stack([np.cos(f),0*f,0*f,np.sin(f)])
    S=act(L,U); acc=[]
    for it in range(sw):
        for x in range(L):
            for m in range(4):
                e=10**rng.uniform(-0.5*math.log10(b)-0.7,0.3,R)*rng.normal(size=(3,R)); a=np.sqrt((e**2).sum(0))+1e-300
                g=np.concatenate([np.cos(a)[None],np.sin(a)/a*e]); old=U[x][m]; new=mul(g,old); new/=np.sqrt((new**2).sum(0)); U[x][m]=new
                Sn=act(L,U); ok=rng.random(R)<np.exp(np.minimum(0,-b*(Sn-S))); U[x][m]=np.where(ok,new,old); S=np.where(ok,Sn,S)
        if it>=sw//3: acc.append(S.mean())
    acc=np.array(acc); h=len(acc)//2
    return b*acc.mean(), b*abs(acc[:h].mean()-acc[h:].mean())/2
print("H: SU(2), boxes (1;1^3) and (2;1^3). b, b<sum(1-s)>_1 , _2 , slope dP/dlog b = -2x+y ; Laplace count: 3-1/log b.., 7.5-.., 1.5+..")
for b in (30.,300.,3000.):
    x,ex=mc(1,b); y,ey=mc(2,b); print("%6.0f  %.3f(%.3f)  %.3f(%.3f)  slope %.3f(%.3f)"%(b,x,ex,y,ey,-2*x+y,2*ex+ey))
print("time %.0f s"%(time.time()-t0))
