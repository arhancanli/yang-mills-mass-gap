# Referee's own tests, written without opening the author's scripts. Exact sums / exact linear algebra in double precision.
import numpy as np, itertools, math, time
from scipy.special import ive, logsumexp
t0=time.time(); L2=math.log(2); ok=[]
def chk(name,cond,want=True):
    good=(bool(cond)==want); ok.append(good); print(('PASS ' if good else 'FAIL ')+('' if want else '[planted wrong statement, must be refuted] ')+name)
rng=np.random.default_rng(7)
# ---------- 1. Theorem 2 on an exactly solvable 4D lattice theory with (Q1)-(Q3):
# monopole-free Villain U(1) in SU(2) (F=dA-2 pi n, dn=0, n in Z+z/2), Q = (1/4pi^2) F cup F
print('== 1a. charge: per-hypercube, reflection-odd after antisymmetrisation, half-integer on twisted tori')
sh=(2,4,2,4); pairs=[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]; pi=math.pi
def field(m):   # closed 2-form 2pi(m-class) + dA + 2pi dk with class m_ij on the coordinate tori
    a=rng.normal(size=(4,)+sh)*3; F={}
    for (i,j) in pairs:
        f=(np.roll(a[j],-1,i)-a[j])-(np.roll(a[i],-1,j)-a[i])
        s=[slice(None)]*4; s[i]=0; s[j]=0; f=f.copy(); f[tuple(s)]+=2*pi*m[(i,j)]; F[(i,j)]=f
    return F
def cup(F,anti):
    q=np.zeros(sh)
    for (i,j),(k,l),sg in [((0,1),(2,3),1),((0,2),(1,3),-1),((0,3),(1,2),1),((2,3),(0,1),1),((1,3),(0,2),-1),((1,2),(0,3),1)]:
        A,B=F[(i,j)],F[(k,l)]
        if anti:
            av=lambda X,p,r:(X+np.roll(X,-1,p)+np.roll(X,-1,r)+np.roll(np.roll(X,-1,p),-1,r))/4
            q+=sg*av(A,k,l)*av(B,i,j)
        else: q+=sg*A*np.roll(np.roll(B,-1,i),-1,j)
    return q/(4*pi*pi)
err=0;err2=0
for _ in range(40):
    m={p:rng.integers(-3,4)+0.5*rng.integers(0,2) for p in pairs}
    F=field(m); Q=2*(m[0,1]*m[2,3]-m[0,2]*m[1,3]+m[0,3]*m[1,2])
    err=max(err,abs(cup(F,False).sum()-Q),abs(cup(F,True).sum()-Q))
    z={p:int(round(2*m[p]))%2 for p in pairs}; h=(z[0,1]*z[2,3]+z[0,2]*z[1,3]+z[0,3]*z[1,2])/2
    err2=max(err2,abs((Q-h)-round(Q-h)))
chk(f'antisymmetrised cell sum = Q (max err {err:.1e}); Q in Z+(zz)/2 (err {err2:.1e})',err<1e-9 and err2<1e-9)
def logdet0(L):
    e=sum(np.meshgrid(*[2-2*np.cos(2*pi*np.arange(l)/l) for l in L],indexing='ij')).ravel(); return np.log(e[1:]).sum()
def flux(L,k,z,theta):
    V=np.prod(L); w={p:2*pi*pi*k*V/(L[p[0]]*L[p[1]])**2 for p in pairs}
    def tab(p,q,sg):  # sum over m_p,m_q of exp(-w m^2) exp(i theta 2 sg m_p m_q)
        R=int(6/math.sqrt(min(w[p],w[q])))+3; r=np.arange(-R,R+1)
        a=r+z[p]/2; b=r+z[q]/2
        return (np.exp(-w[p]*a*a)[:,None]*np.exp(-w[q]*b*b)[None,:]*np.exp(1j*theta*2*sg*np.outer(a,b))).sum()
    return tab((0,1),(2,3),1)*tab((0,2),(1,3),-1)*tab((0,3),(1,2),1)
def lz(L,k,z,theta):  # log of Z without the terms const*V, which cancel in every p_i and D
    V=np.prod(L); S=flux(L,k,z,theta); assert abs(S.imag)<1e-9*max(1,abs(S)); 
    return 1.5*math.log(2*pi*k)+0.5*math.log(V)-logdet0(L)+math.log(S.real) - (1.5*math.log(2*pi*k))*V  # last: bulk, irrelevant
O={p:0 for p in pairs}; Zt=lambda *ps:{p:int(p in ps) for p in pairs}
# formula check: Gram determinant of integer closed 1-cochains and det'(d1^T d1) on 2^4 and (2,2,2,4)
def dmat(L):
    V=int(np.prod(L)); idx=np.arange(V).reshape(L); d0=np.zeros((4*V,V)); 
    for i in range(4):
        n=np.roll(idx,-1,i).ravel(); r=np.arange(V)+i*V; np.add.at(d0,(r,n),1); np.add.at(d0,(r,np.arange(V)),-1)
    d1=np.zeros((6*V,4*V))
    for a,(i,j) in enumerate(pairs):
        r=np.arange(V)+a*V; x=np.arange(V); ni=np.roll(idx,-1,i).ravel(); nj=np.roll(idx,-1,j).ravel()
        np.add.at(d1,(r,ni+j*V),1);np.add.at(d1,(r,x+j*V),-1);np.add.at(d1,(r,nj+i*V),-1);np.add.at(d1,(r,x+i*V),1)
    return d0,d1,idx
e=0
for L in [(2,2,2,2),(2,2,2,4)]:
    d0,d1,idx=dmat(L); V=int(np.prod(L)); H=np.zeros((4*V,4))
    for i in range(4):
        s=[slice(None)]*4; s[i]=0; H[idx[tuple(s)].ravel()+i*V,i]=1
    B=np.hstack([d0[:,1:],H]); assert abs(d1@B).max()==0
    g=np.linalg.slogdet(B.T@B)[1]; ev=np.linalg.eigvalsh(d1.T@d1); nz=ev[ev>1e-8]
    e=max(e,abs(g-logdet0(L)-math.log(V)),abs(np.log(nz).sum()-3*logdet0(L)),abs(len(nz)-3*(V-1)))
chk(f'determinant formulas for the lattice partition function (err {e:.1e})',e<1e-8)
print('== 1b. every link of the chain in Theorem 2'); worst=1e9; bad=0; rows=[]; p0m=[]
for n in (2,4):
  for k in [.01,.02,.04,.07,.1,.15,.2,.3,.5,1,2]:
    P=[]; 
    for s in range(4):
        A=tuple([2*n]*s+[n]*(4-s)); Bb=tuple([2*n]*(s+1)+[n]*(3-s)); P.append(2*lz(A,k,O,pi)-lz(Bb,k,O,pi))
    D=8*P[0]+4*P[1]+2*P[2]+P[3]; m=Zt((1,2)); c=(n,)*4; c2=(2*n,n,n,n)
    pm=2*lz(c,k,m,pi)-lz(c2,k,m,pi); pm0=2*lz(c,k,m,0)-lz(c2,k,m,0); P00=2*lz(c,k,O,0)-lz(c2,k,O,0)
    zodd=abs(flux(c,k,Zt((1,2),(0,3)),pi))/abs(flux(c,k,m,pi))
    r2=math.exp(lz(c2,k,m,pi)-lz(c2,k,O,pi)); r1=math.exp(lz(c,k,m,pi)-lz(c,k,O,pi))
    good=min(P)>=-1e-9 and zodd<1e-9 and pm>=L2-1e-9 and r1<=1+1e-9 and r2>=2*math.exp(-P[1])-1-1e-9 and pm<=P[0]-math.log(max(1e-300,2*math.exp(-P[1])-1))+1e-9 and D>=4*math.log(4/3)
    bad+=not good; worst=min(worst,D); p0m.append(pm0); rows.append((n,k,round(D,3),round(pm,3),round(pm0,3)))
print('   (n,kappa,D_pi,p_m(pi),p_m(0)):',rows[0],rows[5],rows[10],rows[11],rows[16],rows[21])
chk(f'all steps, 22 cases; min D_pi = {worst:.4f} >= 1.1507',bad==0)
# planted: the odd sector does not vanish at theta = 2 pi (phase -1), so the anomaly step needs theta = pi exactly
c=(2,)*4; zz=Zt((1,2),(0,3)); r2pi=flux(c,.1,zz,2*pi).real/flux(c,.1,Zt((1,2)),0).real
chk(f'"the odd-twist sector vanishes also at theta = 2 pi" (ratio {r2pi:.4f})',abs(r2pi)<1e-9,False)
print(f'   note: in this massless model p_m(0) >= {min(p0m):.3f} > log 2 too; the model does not separate theta = 0 from pi there')
# gapped limit forms: theta = pi with two CP vacua, Z_z = 1+(-1)^(z01 z23+z02 z13+z03 z12); theta = 0 confining, Z_z = 1
par=lambda z:(z[0,1]*z[2,3]+z[0,2]*z[1,3]+z[0,3]*z[1,2])%2
pmpi=2*math.log(1+(-1)**par(Zt((1,2))))-math.log(1+(-1)**par(Zt((1,2)))); chk(f'two-vacuum limit: p_m(pi) = {pmpi:.4f} = log 2 (step saturated), odd sectors 0, D = {15*L2:.3f}',abs(pmpi-L2)<1e-12 and 1+(-1)**par(zz)==0)
chk('"p_m >= log 2 also at theta = 0" (confining limit: p_m = 0)',0>=L2,False)
x=np.linspace(0,L2-1e-6,200001); lp=(8*np.maximum(0,np.log(np.maximum(1e-300,4*np.exp(-x)-2)))+4*x).min(); chk(f'minimum of 8P0+4P1 on a grid {lp:.6f} = 4 log(4/3) = {4*math.log(4/3):.6f}; corollary constant {(1-.75**4*math.exp(2**-13))/2:.4f}',abs(lp-4*math.log(4/3))<1e-4)
# moment-sequence test: Z(L0) = sum lambda^L0 with real lambda, even L0 -> Hankel matrix positive
def hank(L0s,z,th,k=.1):
    v=[lz((l,2,2,2),k,z,th)+1.5*math.log(2*pi*k)*l*8 for l in L0s]; v=np.array(v); s=(v[-1]-v[0])/(L0s[-1]-L0s[0]); v=np.exp(v-v[0]-s*(np.array(L0s)-L0s[0])); q=len(v)//2+1
    M=np.array([[v[a+b] for b in range(q)] for a in range(q)]); d=np.diag(M)**.5; return np.linalg.eigvalsh(M/np.outer(d,d)).min()
hk=min(hank([2,4,6,8,10],z,th) for z in (O,Zt((1,2))) for th in (0,pi)); chk(f'Z(L0) is a power sum with nonnegative weights at theta = 0, pi (min eig {hk:.1e})',hk>-1e-10)
print('== 1c. corollary and link reflection positivity in 2D U(1), Wilson weight')
def c2d(b,th,K=60,N=4096):
    ph=(np.arange(N)+.5)/N*2*pi-pi; w=np.exp(b*(np.cos(ph)-1)); return np.array([(w*np.cos((k+th/2/pi)*ph)).mean() for k in range(-K,K+1)])
def Z2(b,th,A): return (c2d(b,th)**A).sum()
b,n=6.,8; D0=4*math.log(Z2(b,0,n*n))-math.log(Z2(b,0,4*n*n)); Dp=4*math.log(Z2(b,pi,n*n))-math.log(Z2(b,pi,4*n*n)); Po=(1-Z2(b,pi,4*n*n)/Z2(b,0,4*n*n))/2
print(f'   beta=6 n=8: D_0={D0:.4f} D_pi={Dp:.4f} P(Q odd, side 16)={Po:.3f}; author: 0.0225, 2.0794, 0.497')
chk(f'"theta = pi transfer matrix is positive (link reflection positivity)" (min eigenvalue at beta=0.5: {c2d(.5,pi).min():.4f})',c2d(.5,pi).min()>=0,False)
# ---------- 2. Theorem A
print('== 2. Theorem A')
def su2(N): q=rng.normal(size=(N,4)); return q/np.linalg.norm(q,axis=1)[:,None]
def mul(a,b): return np.stack([a[...,0]*b[...,0]-(a[...,1:]*b[...,1:]).sum(-1),*(a[...,[0]]*b[...,1:]+b[...,[0]]*a[...,1:]+np.cross(a[...,1:],b[...,1:])).T],-1)
inv=lambda a:a*np.array([1,-1,-1,-1])
def u(b,J): return np.array([ive(q+1,b)/ive(1,b) for q in range(J)])   # q=2j
b=2.0;N=2000000; lk=[su2(N) for _ in range(4)]   # square with links of the holonomy put on one edge each side
t,tp=0.7,1.1; H=[np.array([1.,0,0,0])]*3+[np.array([math.cos(t),math.sin(t),0,0])]; Hp=[np.array([1.,0,0,0])]*3+[np.array([math.cos(tp),0,math.sin(tp),0])]
s=np.zeros(N)
for i in range(4): s+=b*mul(mul(np.broadcast_to(H[i],(N,4)),lk[(i+1)%4]),mul(inv(np.broadcast_to(Hp[i],(N,4))),inv(lk[i])))[:,0]
w=np.exp(s)/(2*np.i0(b)-2*np.i0(b)+2*ive(1,b)*math.exp(b)/b)**4; J=30; q=np.arange(J)
Kex=(u(b,J)**4*np.sin((q+1)*t)/math.sin(t)*np.sin((q+1)*tp)/math.sin(tp)).sum(); print(f'   tube with four free links: Monte Carlo {w.mean():.4f} +- {w.std()/N**.5:.4f}, character sum {Kex:.4f}')
chk('tube kernel K = sum u_j^4 chi_j chi_j',abs(w.mean()-Kex)<4.5*w.std()/N**.5)
def Y(b,W,Ls,step=1,J=9):   # partition function of the 2D holonomy model, width W, lengths Ls, in the basis chi_j per site
    G=64; th=(np.arange(1,G+1))*pi/(G+1); wt=2/(G+1)*np.sin(th)**2; Q=np.arange(0,2*J,step)[:J]; JL=np.arange(0,28,step)
    ch=lambda q:np.sin((q[:,None]+1)*th)/np.sin(th); a=ch(Q); c=ch(JL); k=u(b,40)**4
    M=np.einsum('ag,bg,lg,mg,g->ablm',a,a,c,c,wt,optimize=True)*np.sqrt(k[JL])[None,None,:,None]*np.sqrt(k[JL])[None,None,None,:]
    j=len(Q); l=len(JL); M=M.reshape(j*j,l,l); sq=np.sqrt(k[Q])
    if W==2: V=np.einsum('alm,bml->ab',M,M,optimize=True)
    else:
        P=np.einsum('alm,bmk->ablk',M,M,optimize=True).reshape(j**4,l*l); P2=P.reshape(j**4,l,l).transpose(0,2,1).reshape(j**4,l*l); V=P@P2.T
    if W==2: V=V.reshape(j,j,j,j).transpose(0,2,1,3).reshape(j**2,j**2); s=np.kron(sq,sq)
    else: V=V.reshape((j,)*8).transpose(0,2,4,6,1,3,5,7).reshape(j**4,j**4); s=np.kron(np.kron(sq,sq),np.kron(sq,sq))
    ev=np.linalg.eigvalsh(s[:,None]*V*s[None,:]); return [math.log((ev**Lx).sum()) for Lx in Ls],ev
res={}
for b in (2.,4.,6.,12.):
    JJ=7; (y44,y48),ev=Y(b,4,[4,8],J=JJ); (y22,y24),_=Y(b,2,[2,4],J=12); D2=4*(4*y22-y44); p4=2*y44-y48; res[b]=(D2,p4); x=(Y(b,4,[4],J=6)[0][0]-y44)
    print(f'   b={b:4.0f}: D(2)={D2:.4f} (bound 0.35 n^2 = 1.4), p^Y(4)={p4:.4f}, truncation change {x:.1e}, min eig {ev.min():.1e}')
chk('author table p^Y(4) = 0.015, 0.343, 0.700 at b = 4, 6, 12',all(abs(res[b][1]-v)<2e-3 for b,v in ((4.,.015),(6.,.343),(12.,.700))))
chk('D(2) >= 1.4 at b = 12',res[12.][0]>=1.4)
chk('"D(n) >= 0.35 n^2 without the condition b >= b_0" (b = 2)',res[2.][0]>=1.4,False)
(y44,y48),_=Y(12.,4,[4,8],step=2,J=6); chk(f'"same p >= 0.176 with the sign of H removed (integer j only)" (p^Y(4) = {2*y44-y48:.4f})',2*y44-y48>=.176,False)
for n in (2,4):   # twists on strength-0 plaquettes
    act=lambda p,x:(p[0] in(0,1) and p[1] in(2,3) and x[p[1]]%2==0); hit=0
    for p in pairs:
        cut=[0,0,1,1]; hit+=sum(act(p,x) for x in itertools.product(range(n),repeat=4) if x[p[0]]==cut[p[0]] and x[p[1]]==cut[p[1]])
    chk(f'n={n}: the six generating twists touch {hit} active plaquettes, so all 64 ratios are 1',hit==0)
# ---------- 3. Lemma 2, exact enumeration in 4D with the quaternion group Q8 (contains the centre, nonabelian)
print('== 3. Lemma 2: 4D boxes, group Q8, weight exp((beta/2) sum tr U_p), twist -1 in plane (0,1)')
E=[];
for i in range(4):
    for s in (1,-1): v=np.zeros(4); v[i]=s; E.append(v)
E=np.array(E); mt=np.array([[int(np.argmin(np.abs(E-mul(x,y)).sum(1))) for y in E] for x in E]); iv=np.array([int(np.argmin(np.abs(E-inv(x)).sum(1))) for x in E]); re=E[:,0]
def enum(box,betas):
    S=list(itertools.product(*[range(l) for l in box])); id={x:i for i,x in enumerate(S)}; nl=4*len(S); g=np.indices((8,)*(nl-1),dtype=np.int8).reshape(nl-1,-1); g=np.vstack([np.zeros((1,g.shape[1]),np.int8),g]) if False else np.vstack([g,g[:1]*0]) 
    # last link summed separately below
    out={b:[0,0] for b in betas}
    def sh(x,i): y=list(x); y[i]=(y[i]+1)%box[i]; return tuple(y)
    for last in range(8):
        g[-1]=last; s0=np.zeros(g.shape[1]); s1=np.zeros(g.shape[1])
        for x in S:
            for (i,j) in pairs:
                r=re[mt[mt[g[4*id[x]+i],g[4*id[sh(x,i)]+j]],mt[iv[g[4*id[sh(x,j)]+i]],iv[g[4*id[x]+j]]]]]
                if (i,j)==(0,1) and x[0]==0 and x[1]==0: r=-r
                s0+=r; s1+= -r if ((i,j)==(2,3) and x[2]==0 and x[3]==0) else r
        for b in betas: out[b][0]+=np.exp(b*s0).sum(); out[b][1]+=np.exp(b*s1).sum()
    return out
viol=0;viol2=0;mx=0; bs=[.25,.5,1.,2.,3.]
for box in [(1,1,2,1),(1,1,1,2),(2,1,1,1)]:
    o=enum(box,bs); line=[]
    for b in bs:
        r=(o[b][0]-o[b][1])/(o[b][0]+o[b][1]); T=math.tanh(b*box[0]*box[1]); bd=T**max(box[2],box[3]); viol+=not(-1e-12<=r<=bd+1e-12); viol2+= r>bd*T**2; mx=max(mx,r/bd); line.append(f'{r:.4f}<={bd:.4f}')
    print('  ',box,line)
chk(f'0 <= Z_1/Z_0 <= tanh(beta l0 l1)^L (15 cases, also with 2 and 3 exchanged), largest ratio to bound {mx:.4f}',viol==0)
chk(f'"exponent L+2 instead of L" ({viol2} violations)',viol2==0,False)
# ---------- 4. Theorem T: Laplace constant and the decay of Gamma
print('== 4. Gamma(l,L)')
def ld(l,A,B):
    s=0
    for h in ((0,.5),(.5,0),(.5,.5)):
        f=lambda n,o:2-2*np.cos(2*pi*(np.arange(n)+o)/n); s+=np.log((f(l,h[0])[:,None,None,None]+f(l,h[1])[None,:,None,None]+f(A,0)[None,None,:,None]+f(B,0)[None,None,None,:])).sum()
    return s
Gam=lambda l,L:-(4*ld(l,L,L)-ld(l,2*L,2*L))
print('   Gamma(l,4l), l=2,4,8,16:',[f'{Gam(l,4*l):.2e}' for l in (2,4,8,16)],' Gamma(16,48)=%.1e'%Gam(16,48))
l=6; m=math.acosh(1+2*math.sin(pi/2/l)**2); Ls=[12,18,24,30,36,42]; g=[Gam(l,L)*math.exp(m*L) for L in Ls]
print('   l=6: Gamma e^{mL}      ',[f'{x:.3f}' for x in g]); print('        Gamma e^{mL}/L^0.5',[f'{x/L**.5:.3f}' for x,L in zip(g,Ls)])
chk('"Gamma(l,L) <= C(l) e^{-mL} for all L" (Gamma e^{mL} bounded)',all(b<=a*1.005 for a,b in zip(g,g[1:])),False)
asy=64*math.sqrt(math.sinh(m)/2/pi); print(f'        predicted limit of Gamma e^(mL)/L^0.5: 64 sqrt(sinh m/2pi) = {asy:.3f}')
print('== 5. site law of Theorem H, and convexity of D in 2D SU(2)')
g1,w1=np.polynomial.legendre.leggauss(400); th=(g1+1)*pi/2; wt=w1*pi/2*np.sin(th)**2; vv,wv=np.polynomial.legendre.leggauss(200)
def site(lam):
    tot=np.zeros(2)
    for i in range(400):
        c=np.cos(th[i])*np.cos(th)[:,None]-np.sin(th[i])*np.sin(th)[:,None]*vv[None,:]; tt=2*c
        tr4=((tt**2-2)**2-2); f=lam*(2*np.cos(4*th[i])-2+(2*np.cos(4*th)-2)[:,None]+tr4-2); W=np.exp(f)*wt[i]*wt[:,None]*wv[None,:]
        near=(abs(np.cos(th[i]))<.35)&(abs(np.cos(th))[:,None]<.35)&(abs(c)<.35); tot+=[(W*near).sum(),(W*~near).sum()]
    return tot[1]/tot.sum()
r=[site(x)*x**.5 for x in (5,20,80,320)]; print('   (mass away from O) x lambda^0.5 at lambda = 5,20,80,320:',[f'{x:.3f}' for x in r]); chk('mass away from the orbit O decays like lambda^(-1/2)',max(r[1:])/min(r[1:])<1.4)
def Dsu2(b,n=4): z=lambda A:math.log((u(b,120)**A).sum()); return 4*z(n*n)-z(4*n*n)
dd=[(b,(Dsu2(b*1.02)-2*Dsu2(b)+Dsu2(b*.98))/(b*.02)**2) for b in (1,2,4,6,8,16,32,64)]; print('   D\'\'(beta), n=4:',[(b,f'{x:.1e}') for b,x in dd])
print('RESULT',sum(ok),'of',len(ok),'as expected; seconds',round(time.time()-t0,1))
