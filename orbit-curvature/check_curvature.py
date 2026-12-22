"""Checks for CURVATURE.md. SU(2), generators T_a with [T_a,T_b]=eps_abc T_c orthonormal (group = 3-sphere of radius 2,
Ric = 1/2, -Laplacian = j(j+1)). H = (g^2/2) sum_l (-Lap_l) + (2/g^2) sum_p (2 - tr U_p). One process, about a minute."""
import numpy as np, itertools, time
from numpy.linalg import inv, eigvalsh, eigh, norm
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import minimize_scalar
rng=np.random.default_rng(7); t00=time.time(); bad=[]
def say(name,ok,txt=''):
    print(('PASS ' if ok else 'FAIL ')+name+'  '+txt); bad.extend([] if ok else [name])
eps=np.zeros((3,3,3))
for i,j,k in [(0,1,2),(1,2,0),(2,0,1)]: eps[i,j,k]=1; eps[j,i,k]=-1
ad=lambda x: np.einsum('abc,a->cb',eps,x)           # ad(x) y = x cross y
def mul(p,q): return np.concatenate([[p[0]*q[0]-p[1:]@q[1:]], p[0]*q[1:]+q[0]*p[1:]+np.cross(p[1:],q[1:])])
def ex(x):                                          # exp(x.T), half angle |x|/2
    n=norm(x); return np.array([1.,0,0,0]) if n<1e-300 else np.concatenate([[np.cos(n/2)],np.sin(n/2)*x/n])
conj=lambda q: q*np.array([1,-1,-1,-1])
def rot(q):
    return np.array([mul(mul(q,np.concatenate([[0],e])),conj(q))[1:] for e in np.eye(3)]).T
def haar(n): q=rng.normal(size=(n,4)); return q/norm(q,axis=1)[:,None]
def ops(V,links,U,frozen=()):                       # D and M on free sites
    free=[v for v in range(V) if v not in set(frozen)]; pos={v:i for i,v in enumerate(free)}
    D=np.zeros((3*len(links),3*len(free))); M=np.zeros_like(D)
    for l,(x,y) in enumerate(links):
        R=rot(U[l])
        if x in pos: D[3*l:3*l+3,3*pos[x]:3*pos[x]+3]+=np.eye(3); M[3*l:3*l+3,3*pos[x]:3*pos[x]+3]+=np.eye(3)/2
        if y in pos: D[3*l:3*l+3,3*pos[y]:3*pos[y]+3]-=R; M[3*l:3*l+3,3*pos[y]:3*pos[y]+3]+=R/2
    return D,M
def SQ(D,M,X):                                      # S(X), Q(X) from the Green function formula
    e,W=eigh(D.T@D); ok=e>1e-9; L=W[:,ok]/np.sqrt(e[ok])      # pseudo-inverse: every field on a cycle is reducible
    G=L@L.T; Pv=D@G@D.T; nl=len(X)//3; A=np.zeros((3*nl,3*nl))
    for l in range(nl): A[3*l:3*l+3,3*l:3*l+3]=ad(X[3*l:3*l+3])
    Om=L.T@M.T@A; S=(Om**2).sum(); return S,2*S-((Om@Pv)**2).sum()
def hor(D,Y): return Y-D@np.linalg.solve(D.T@D,D.T@Y)

print('--- A. cycle graphs: Q against the exact answer from the measure sin^2(theta) d theta')
for N in (1,3,4,7):
    links=[(i,(i+1)%N) for i in range(N)]; th=0.9
    U=[ex(np.array([0,0,2*th/N])) for _ in range(N)]; D,M=ops(N,links,U)
    X=np.tile([0,0,1.],N); S,Q=SQ(D,M,X); ex_=N*N/(2*np.sin(th)**2)-N/2
    say(f'A{N}',abs(Q-ex_)<1e-9,f'|X|^2={N} Q={Q:.6f} exact={ex_:.6f} S={S:.6f}')

print('--- B. Bochner: vertical part of Hess f for a gauge-invariant f, by finite differences')
def word(U,w):
    q=np.array([1.,0,0,0])
    for s in w: q=mul(q,U[s-1] if s>0 else conj(U[-s-1]))
    return 2*q[0]
def hessian(f,U,h=2e-3):
    n=3*len(U); g=lambda Z: f([mul(ex(h*Z[3*l:3*l+3]),U[l]) for l in range(len(U))]); I=np.eye(n); f0=f(U)
    d1=np.array([(8*(g(I[i])-g(-I[i]))-(g(2*I[i])-g(-2*I[i])))/(12*h) for i in range(n)])
    q=lambda Z:(16*(g(Z)+g(-Z))-(g(2*Z)+g(-2*Z))-30*f0)/(12*h*h)
    dg=[q(I[i]) for i in range(n)]; H=np.diag(dg)
    for i in range(n):
        for j in range(i): H[i,j]=H[j,i]=(q(I[i]+I[j])-dg[i]-dg[j])/2
    return d1,H
for name,V,links,words in [('one site, 3 loops',1,[(0,0)]*3,[(1,),(2,3),(1,2,-1,-2),(1,2,3),(1,-3)]),
                           ('two sites, 4 links',2,[(0,1)]*4,[(1,-2),(3,-4),(1,-3),(1,-2,3,-4),(2,-4)])]:
    U=haar(len(links)); c=rng.normal(size=len(words)); f=lambda U: sum(a*word(U,w) for a,w in zip(c,words))
    X,H=hessian(f,U); D,M=ops(V,links,U); G=inv(D.T@D); Pv=D@G@D.T; Ph=np.eye(len(X))-Pv; S,Q=SQ(D,M,X)
    Sb=((Pv@H)**2).sum(); Qb=2*((Pv@H@Ph)**2).sum()+((Pv@H@Pv)**2).sum()
    say('B '+name,abs(S-Sb)<1e-5*S and abs(Q-Qb)<1e-5*Q,f'S={S:.6f}/{Sb:.6f} Q={Q:.6f}/{Qb:.6f} |D*X|={norm(D.T@X):.1e}')

print('--- C. one site, two links: Ric_B - Hess log(orbit volume) in trace coordinates against Ric_M + Q')
A0,B0,C0=.3,-.2,1/7                                 # exact derivatives: the inverse metric is a quadratic polynomial
def gi_at(z): a,b,c=z; return np.array([[1-a*a,0,b-a*c],[0,1-b*b,a-b*c],[b-a*c,a-b*c,2*(1-c*c)]])/4
p0=np.array([A0,B0,C0]); I3=np.eye(3); gin=gi_at(p0); g=inv(gin)
d1=np.array([(gi_at(p0+I3[k])-gi_at(p0-I3[k]))/2 for k in range(3)])
d2=np.array([[(gi_at(p0+I3[k]+I3[l])-gi_at(p0+I3[k]-I3[l])-gi_at(p0-I3[k]+I3[l])+gi_at(p0-I3[k]-I3[l]))/4 for l in range(3)] for k in range(3)])
dg=np.array([-g@d1[k]@g for k in range(3)])         # dg[k][i,j]
ddg=np.array([[-dg[l]@d1[k]@g-g@d2[k,l]@g-g@d1[k]@dg[l] for l in range(3)] for k in range(3)])
low=lambda h: np.array([[[h[k][m,j]+h[j][m,k]-h[m][j,k] for k in range(3)] for j in range(3)] for m in range(3)])/2
Lw=low(dg); Ga=np.einsum('im,mjk->ijk',gin,Lw)
dGa=np.array([np.einsum('im,mjk->ijk',d1[l],Lw)+np.einsum('im,mjk->ijk',gin,low(ddg[:,l])) for l in range(3)])
Ric=np.einsum('iijk->jk',dGa)-np.einsum('kiji->jk',dGa)+np.einsum('iim,mjk->jk',Ga,Ga)-np.einsum('ikm,mji->jk',Ga,Ga)
dl=np.array([np.trace(g@d1[k]) for k in range(3)])/2
Hl=np.array([[np.trace(dg[l]@d1[k]+g@d2[k,l])/2 for l in range(3)] for k in range(3)])-np.einsum('mjk,m->jk',Ga,dl)
BE=gin@(Ric-Hl)@gin; RB=gin@Ric@gin
u=np.array([A0,0,0,np.sqrt(1-A0**2)]); vz=(A0*B0-C0)/u[3]; v=np.array([B0,np.sqrt(1-B0**2-vz**2),0,vz]); U=[u,v]
D,M=ops(1,[(0,0)]*2,U); grads=[hessian(lambda U,w=w: word(U,w)/2,U)[0] for w in [(1,),(2,),(1,2)]]
q=lambda X: X@X/2+SQ(D,M,X)[1]
form=np.array([[(q(grads[i]+grads[j])-q(grads[i]-grads[j]))/4 for j in range(3)] for i in range(3)])
say('C weighted Ricci',np.abs(form-BE).max()<1e-6,f'max diff {np.abs(form-BE).max():.1e}, size {np.abs(BE).max():.4f}')
G=inv(D.T@D);Pv=D@G@D.T;Ph=np.eye(6)-Pv
def ricB(X):
    A=np.zeros((6,6))
    for l in range(2): A[3*l:3*l+3,3*l:3*l+3]=ad(X[3*l:3*l+3])
    return ((A@Ph)**2).sum()/4+3*((np.linalg.cholesky(G).T@M.T@A@Ph)**2).sum()
fB=np.array([[(ricB(grads[i]+grads[j])-ricB(grads[i]-grads[j]))/4 for j in range(3)] for i in range(3)])
say('C plain Ricci (O\'Neill)',np.abs(fB-RB).max()<1e-6,f'max diff {np.abs(fB-RB).max():.1e}')
say('PLANTED plain Ricci used in place of the weighted one is rejected',np.abs(RB-BE).max()>1e-2,f'difference {np.abs(RB-BE).max():.3f}')

print('--- D. bounds of Theorem 1 in 3D')
def box(n,per=False):
    idx=lambda p: p[0]*n*n+p[1]*n+p[2]; L=[]
    for p in itertools.product(range(n),repeat=3):
        for m in range(3):
            r=list(p); r[m]+=1
            if r[m]<n: L.append((idx(p),idx(r)))
            elif per: r[m]=0; L.append((idx(p),idx(r)))
    fr=[] if per else [idx(p) for p in itertools.product(range(n),repeat=3) if min(p)==0 or max(p)==n-1]
    return n**3,L,fr
def lam_S(D,M,ls):
    G=inv(D.T@D); out=[]
    for l in ls:
        m=M[3*l:3*l+3]; K=m@G@m.T; e=eigvalsh(K.trace()*np.eye(3)-K); out+= [e[0],e[-1]]
    return min(out),max(out)
k=2*np.pi*(np.arange(400)+.5)/400; # Watson constant by the Bessel integral
from scipy.special import ive; from scipy.integrate import quad
G0=quad(lambda t: ive(0,2*t)**3,0,np.inf,limit=400)[0]; G1=G0-1/6; up=2*(G0+G1)/2
print(f'   G0(0)={G0:.6f} G0(1)={G1:.6f}: upper constant for S {up:.6f}, for Q {2*up:.6f}; lower constant for S 0.2')
V,L,fr=box(7); F=set(fr); inn=[l for l,(x_,y_) in enumerate(L) if x_ not in F and y_ not in F]
for name,U in [('flat',np.tile([1.,0,0,0],(len(L),1))),('Haar',haar(len(L))),('rough',[ex(0.8*rng.normal(size=3)) for _ in L])]:
    D,M=ops(V,L,U,fr); lo,hi=lam_S(D,M,range(len(L))); lo=lam_S(D,M,inn)[0]
    say('D box 7^3 frozen boundary, '+name,lo>=0.2-1e-12 and hi<=up+1e-12,f'S/|X|^2 per link in [{lo:.5f}, {hi:.5f}]')
    if name=='flat': say('PLANTED lower constant 0.4 is rejected',lo<0.4); say('PLANTED upper constant 0.2 is rejected',hi>0.2)
V,L,_=box(4,True)
for name,U in [('Haar',haar(len(L))),('weak 0.3',[ex(0.3*rng.normal(size=3)) for _ in L])]:
    D,M=ops(V,L,U); r=[]
    for _ in range(3):
        X=hor(D,rng.normal(size=3*len(L))); S,Q=SQ(D,M,X); r.append((S/(X@X),Q/(X@X),Q/S))
    r=np.array(r); say('D torus 4^3 full gauge group, '+name,(r[:,0]>=.2).all() and (r[:,2]>=1).all() and (r[:,2]<=2).all(),f'S {r[:,0].min():.4f}..{r[:,0].max():.4f}  Q {r[:,1].min():.4f}..{r[:,1].max():.4f}')
base=[ex(np.array([0,0,1.3*(m+1)/3])) for m in range(3)]; Z=rng.normal(size=(len(L),3)); X0=rng.normal(size=3*len(L)); qs=[]
for e in (.04,.02,.01):
    U=[mul(ex(e*Z[l]),base[l%3]) for l in range(len(L))]; D,M=ops(V,L,U); X=hor(D,X0); qs.append(SQ(D,M,X)[1]/(X@X))
say('D near a U(1)-reducible field Q grows like distance^-2',3.3<qs[2]/qs[1]<4.6,'Q/|X|^2 = '+' '.join(f'{z:.3f}' for z in qs))

print('--- E. flow of Theorem 3: Haar measure picks up exactly sin^2')
n=400000; qv=lambda p,q: np.concatenate([(p[:,:1]*q[:,:1]-(p[:,1:]*q[:,1:]).sum(1,keepdims=True)),p[:,:1]*q[:,1:]+q[:,:1]*p[:,1:]+np.cross(p[:,1:],q[:,1:])],1)
Us=[haar(n) for _ in range(4)]; cj=np.array([1,-1,-1,-1.])
Wp=[Us[0]]; [Wp.append(qv(Wp[-1],Us[i])) for i in (1,2,3)]
sg=rng.choice([-1.,1.],size=n); s=norm(Wp[3][:,1:],axis=1); nn=sg[:,None]*Wp[3][:,1:]/s[:,None]; th=np.arctan2(sg*s,Wp[3][:,0]); t=0.7
rotk=lambda q,k: qv(np.concatenate([np.full((n,1),np.cos(k*t/2)),np.sin(k*t/2)*nn],1),q)
W2=[rotk(Wp[i],i+1) for i in range(4)]; U2=[W2[0]]+[qv(W2[i-1]*cj,W2[i]) for i in (1,2,3)]
f=lambda u,p,n_: (1+u[1][:,0]+.5*u[0][:,1]*u[2][:,1]+u[3][:,0]**2)*(1+.6*p[:,0])*(1+.5*n_[:,2])
l_=f(U2,W2[3],nn)*W2[3][:,1:].__pow__(2).sum(1); r_=f(Us,Wp[3],nn)*np.sin(th-2*t)**2
z=(l_-r_).mean()/((l_-r_).std()/n**.5); z2=(l_-f(Us,Wp[3],nn)*np.sin(th)**2).mean()/((l_-r_).std()/n**.5)
say('E Jacobian',abs(z)<4,f'z={z:.2f}'); say('PLANTED "the flow preserves Haar measure" is rejected',abs(z2)>6,f'z={z2:.1f}')

print('--- F. one plaquette, gauge group pinned at one site: quotient = unit 3-sphere, Ric_M+Q = 2')
def solve(Vf,g2,l=0,extra=None,n=6000,k=2):
    h=np.pi/n; th=(np.arange(n)+.5)*h; d=(g2/2)*(2/h**2-1+l*(l+1)/np.sin(th)**2)+Vf(th)
    if extra is not None: d=d+extra
    d[0]+=(g2/2)/h**2; d[-1]+=(g2/2)/h**2          # u odd at both ends
    w,v=eigh_tridiagonal(d,np.full(n-1,-(g2/2)/h**2),select='i',select_range=(0,k-1)); return th,w,v
def phi_ser(g2,Vc,nmax=70,dps=60):                  # ground state in characters, high precision
    import mpmath as mp; mp.mp.dps=dps; A=mp.matrix(nmax)
    for i in range(nmax):
        j=mp.mpf(i)/2; A[i,i]=mp.mpf(g2)*2*j*(j+1)+4/mp.mpf(g2)
        if i: A[i,i-1]=A[i-1,i]=-2/mp.mpf(g2)
    E,Qm=mp.eigsy(A); return E[0],E[1],[Qm[i,0] for i in range(nmax)],mp
def Fder(c,mp,th):
    T=mp.mpf(th); s,co=mp.sin(T),mp.cos(T); m=[i+1 for i in range(len(c))]
    u=sum(ci*mp.sin(k*T) for ci,k in zip(c,m)); u1=sum(ci*k*mp.cos(k*T) for ci,k in zip(c,m)); u2=-sum(ci*k*k*mp.sin(k*T) for ci,k in zip(c,m))
    p=u1/u-co/s; dp=u2/u-(u1/u)**2+1/s**2; return float(-2*p),float(-2*dp)      # F=-2 log psi0: F', F''
rows=[]
for g2 in (8.,4.,2.,1.,.5):
    Vf=lambda th: (2/g2)*(2-2*np.cos(th)); th,w0,v0=solve(Vf,g2); _,w1,_=solve(Vf,g2,l=1,k=1)
    lam=(2/g2)*min(w0[1]-w0[0],w1[0]-w0[0]); e0,e1,cs,mp=phi_ser(g2,None)
    gr=np.linspace(1e-3,np.pi-1e-3,500); fd=np.array([Fder(cs,mp,x_) for x_ in gr]); rad=2+fd[:,1]; tan=2+fd[:,0]/np.tan(gr); kap=np.minimum(rad,tan)
    _,mu,_=solve(Vf,g2,extra=(g2/2)*np.interp(th,gr,kap),k=1); mu0=(2/g2)*(mu[0]-w0[0])
    def crit(al,sgn=1): hp,hpp=2*np.sin(gr)*al,2*np.cos(gr)*al; Lw=-(hpp+2/np.tan(gr)*hp)+fd[:,0]*hp-hp**2; return (kap+sgn*Lw).min()
    al=minimize_scalar(lambda z:-crit(z),bounds=(0,6/g2),method='bounded'); best=max(crit(al.x),crit(0)); wrong=max(crit(z,-1) for z in np.linspace(-6/g2,0,60))
    glob=np.abs(fd[:,0]).max()/4; rows.append((g2,lam,kap.min(),mu0,best,glob*g2**2))
    print(f'   g^2={g2:4.1f}  gap of L, all functions on the quotient {lam:8.4f}  pointwise inf {kap.min():10.3f}  scalar average {mu0:8.4f}  one weight {best:8.4f}  sup|grad_l phi| g^4 {glob*g2**2:.3f} (bound 8)  E0 {float(e0):.6f}/{w0[0]:.6f}')
R=np.array(rows); say('F pointwise <= average <= gap; one weight <= average',(R[:,2]<=R[:,3]+1e-6).all() and (R[:,3]<=R[:,1]+1e-3).all() and (R[:,4]<=R[:,3]+1e-3).all())
say('F the averaged criterion is positive at every coupling, the pointwise one is not',(R[:,3]>0).all() and R[-1,2]<0)
say('F gradient estimate',(R[:,5]<=8).all()); say('PLANTED "pointwise curvature is >= 0 at all couplings" is rejected',R[:,2].min()<0)

print('--- G. curvature without the potential decides nothing: V = -lam (tr U)^2, g^2 = 1')
gs=[]
for lam in (0,2,8,20):
    _,w,_=solve(lambda th: -lam*4*np.cos(th)**2,1.0); gs.append(w[1]-w[0])
print('   gap on class functions:',' '.join(f'{z:.2e}' for z in gs),'; weighted Ricci 2/sin^2 >= 2 for all, so the bound without Hess F would be 1')
say('PLANTED "gap >= (g^2/2) inf(Ric_M+Q)" is rejected for a double well',gs[-1]<1e-3 and gs[0]>1)

print('--- H. 1+1 dimensions: N-cycle, V = 0'); 
for N in (4,16):
    print(f'   N={N}: true gap of L (all class functions) {0.75*N:.2f}, curvature bound inf N/(2 sin^2) = {N/2:.2f}, with the dimension factor 3/2: {0.75*N:.2f}')

print('--- I. one-loop logarithms (lattice momentum sums, slope in log N)')
def sums(N):
    k=2*np.pi*np.arange(N)/N; s2=4*np.sin(k/2)**2; q=s2[:,None,None]+s2[None,:,None]+s2[None,None,:]; q[0,0,0]=1; w=np.sqrt(q)
    curv=3*2*(1-s2[:,None,None]/q)*np.cos(k/2)[:,None,None]**2/q/(2*w); curv[0,0,0]=0
    dw=np.sin(k)[:,None,None]/w; mov=2*2*dw**2/(8*w**3); mov[0,0,0]=0; return curv.sum()/N**3,mov.sum()/N**3
n1,n2=80,160; c1,m1=sums(n1); c2,m2=sums(n2); u_=2/(24*np.pi**2); lg=np.log(n2/n1); cc,mm=(c2-c1)/lg/u_,(m2-m1)/lg/u_
say('I gauge theory',abs(cc-12)<.15 and abs(mm-1)<.03,f'curvature {cc:.3f} (12), moving frequencies {mm:.4f} (1), difference {cc-mm:.3f} (11), unit C_A/(24 pi^2)')
o=lambda N: (1/(2*2*np.sin(np.pi*np.arange(1,N)/N))).sum()/N; so=2*(o(4096)-o(2048))/np.log(2)*2*np.pi*.5*2
say('I O(4) spins',abs(so-2)<1e-3,f'Ricci x fluctuation slope {so:.5f}, known N-2 = 2'); say('PLANTED normal-coordinate factor 1/3 is rejected',abs(cc/3-mm-11)>1 and abs(so/3-2)>1,f'{cc/3-mm:.2f} and {so/3:.2f}')
print('RESULT','OK' if not bad else 'FAILED '+str(bad),f'{time.time()-t00:.0f} s')
