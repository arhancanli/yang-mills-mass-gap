# Independent referee test of CURVATURE.md. Written from the statements only (2x2 matrices, no code shared).
import numpy as np, time
from scipy.linalg import eigh_tridiagonal, eigh
from scipy.special import ive, iv
from scipy.integrate import quad
rng=np.random.default_rng(20261222); T0=time.time(); bad=0
def say(name,ok,txt=''):
    global bad; bad+=not ok; print(('PASS ' if ok else 'FAIL ')+name+'  '+txt,flush=True)
s=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]]); T=-0.5j*s          # [T1,T2]=T3
def ex(x):
    x=np.asarray(x,float); r=np.linalg.norm(x,axis=-1)[...,None,None]; m=np.tensordot(x,T,(-1,0))
    return np.cos(r/2)*np.eye(2)+2*np.where(r>1e-14,np.sin(r/2)/np.where(r>1e-14,r,1),.5)*m
dag=lambda A:np.conj(np.swapaxes(A,-1,-2))
def co(m): return np.real(-2*np.einsum('aij,...ji->...a',T,m))                    # algebra element -> coordinates
def Ad(U): return np.stack([co(U@T[a]@dag(U)) for a in range(3)],-1)
def haar(*n): q=rng.normal(size=n+(4,)); q/=np.linalg.norm(q,axis=-1)[...,None]; return q[...,0,None,None]*np.eye(2)+1j*np.tensordot(q[...,1:],s,(-1,0))
def DM(nv,links,U,frozen=()):
    """D from finite differences of the group action, M from its definition"""
    free=[v for v in range(nv) if v not in set(frozen)]; pos={v:i for i,v in enumerate(free)}
    D=np.zeros((3*len(links),3*len(free))); M=0*D; h=1e-5
    for l,(x,y) in enumerate(links):
        R=Ad(U[l])
        for v in (x,y):
            if v not in pos: continue
            for a in range(3):
                def g(t,z): e=np.zeros(3); e[a]=t; return ex(e) if z==v else np.eye(2)
                W=[g(t,x)@U[l]@dag(g(t,y))@dag(U[l]) for t in (h,-h)]
                D[3*l:3*l+3,3*pos[v]+a]+=co(W[0]-W[1])/(2*h)
            M[3*l:3*l+3,3*pos[v]:3*pos[v]+3]+=(np.eye(3) if v==x else R)/2
    return D,M
def adb(X):                                                                        # matrix of e -> [X,e], link by link
    B=np.zeros((len(X),len(X)))
    for l in range(len(X)//3):
        a,b,c=X[3*l:3*l+3]; B[3*l:3*l+3,3*l:3*l+3]=[[0,-c,b],[c,0,-a],[-b,a,0]]
    return B
def geom(D,M,X):
    G=np.linalg.inv(D.T@D); Pv=D@G@D.T; Ph=np.eye(len(X))-Pv; C=M.T@adb(X); K=C.T@G@C   # K(e,e')=<C e,G C e'>
    S=np.trace(K); Sv=np.trace(K@Pv); return S,2*S-Sv,S-Sv,Ph,Pv
def hess(f,U,h=4e-3):
    n=3*len(U)
    E=np.eye(n); Y=[E[i] for i in range(n)]+[E[i]+E[j] for i in range(n) for j in range(i)]+[E[i]-E[j] for i in range(n) for j in range(i)]
    Y=np.array(Y).reshape(-1,len(U),3); F=[f(ex(k*h*Y)@U) for k in (-2,-1,1,2)]; f0=f(U[None])[0]
    q=(-F[0]+16*F[1]-30*f0+16*F[2]-F[3])/(12*h*h); H=np.diag(q[:n]); m=n*(n-1)//2; c=0
    for i in range(n):
        for j in range(i): H[i,j]=H[j,i]=(q[n+c]-q[n+m+c])/4; c+=1
    gr=np.array([(f(ex(-2*h*e.reshape(1,-1,3))@U)-8*f(ex(-h*e.reshape(1,-1,3))@U)+8*f(ex(h*e.reshape(1,-1,3))@U)-f(ex(2*h*e.reshape(1,-1,3))@U))[0]/(12*h) for e in E])
    return H,gr
def word(U,w):
    r=np.eye(2)
    for k in w: r=r@(U[...,k-1,:,:] if k>0 else dag(U[...,-k-1,:,:]))
    return r
tr=lambda A:np.real(np.trace(A,axis1=-2,axis2=-1))
print('--- A. Lemma 1 on two graphs')
book=(6,[(0,1),(1,2),(2,3),(3,0),(1,4),(4,5),(5,2)],[(1,2,3,4),(5,6,7,-2)],())           # two plaquettes, common link
K4=(4,[(0,1),(0,2),(0,3),(1,2),(2,3),(3,1)],[(1,4,-2),(2,5,-3),(3,6,-1)],(0,))           # complete graph, site 0 frozen
for name,(nv,lk,w,fr) in (('two plaquettes, all gauge transformations',book),('K4, one frozen site',K4)):
    U=haar(len(lk)); a=rng.normal(size=6)
    def f(U):
        A,B=(word(U,w[0]),word(U,w[1]))
        A=A if fr else word(U,(2,3,4,1))
        r=a[0]*tr(A)+a[1]*tr(B)+a[2]*tr(A)*tr(B)+a[3]*tr(A)**2+a[4]*tr(A@(B if fr else word(U,(5,6,7,-2))))
        if fr: r=r+a[5]*tr(A@T[2]@B@T[0])+tr(word(U,w[2])@T[1])                        # not a class function
        return r
    H,X=hess(f,U); D,M=DM(nv,lk,U,fr); S,Q,Sh,Ph,Pv=geom(D,M,X)
    h1=np.sum((Pv@H)**2); h2=np.sum(H**2)-np.sum((Ph@H@Ph)**2)
    say('(i) '+name,abs(S/h1-1)<1e-5 and abs(Q/h2-1)<1e-5 and np.abs(D.T@X).max()<1e-6,f'S {S:.7f}/{h1:.7f}  Q {Q:.7f}/{h2:.7f}  |D*X| {np.abs(D.T@X).max():.1e}')
    say('planted: M without the 1/2; Q=2S; Q=S',abs(4*S/h1-1)>.1 and abs(2*S/h2-1)>.01 and abs(S/h2-1)>.01,f'ratios {4*S/h1:.3f} {2*S/h2:.3f} {S/h2:.3f}')
    # orbit volume: trace of the vertical Hessian and second derivative of log v along a horizontal geodesic
    def lv(t,X): D,_=DM(nv,lk,ex(t*X.reshape(-1,3))@U,fr); return .5*np.linalg.slogdet(D.T@D)[1]
    h=2e-2; X=X/np.linalg.norm(X); say('trace of vertical Hess f = <grad log v, grad f>',abs(np.trace(Pv@H)/np.linalg.norm(hess(f,U)[1])-(lv(-2*h,X)-8*lv(-h,X)+8*lv(h,X)-lv(2*h,X))/(12*h))<1e-4)
    Z=Ph@rng.normal(size=len(X)); Z/=np.linalg.norm(Z); S,Q,Sh,Ph,Pv=geom(D,M,Z); A=adb(Z)
    ric=.25*np.sum((A@Ph)**2)+3*Sh; dd=(-lv(-2*h,Z)+16*lv(-h,Z)-30*lv(0,Z)+16*lv(h,Z)-lv(2*h,Z))/(12*h*h)
    say('(iii) - Hess log v = (ii)',abs(ric-dd-(.5+Q))<1e-4,f'{ric-dd:.6f} = {.5+Q:.6f}; plain Ricci {ric:.6f}')
    say('planted: + Hess log v; plain Ricci',abs(ric+dd-(.5+Q))>2e-3 and abs(ric-(.5+Q))>2e-3,f'errors {abs(ric+dd-.5-Q):.4f} {abs(ric-.5-Q):.4f}, against {abs(ric-dd-.5-Q):.1e} for the true statement')
print('--- B. Theorem 1')
def box(n,per):
    v=lambda x,y,z:(x%n)*n*n+(y%n)*n+z%n; L=[]
    for x in range(n):
        for y in range(n):
            for z in range(n):
                for e in ((1,0,0),(0,1,0),(0,0,1)):
                    p=(x+e[0],y+e[1],z+e[2])
                    if per or max(p)<n: L.append((v(x,y,z),v(*p)))
    fr=[] if per else [v(x,y,z) for x in range(n) for y in range(n) for z in range(n) if min(x,y,z)==0 or max(x,y,z)==n-1]
    return n**3,L,fr
def fastDM(nv,L,U,fr):
    free=sorted(set(range(nv))-set(fr)); pos={v:i for i,v in enumerate(free)}; D=np.zeros((3*len(L),3*len(free))); M=0*D
    for l,(x,y) in enumerate(L):
        R=Ad(U[l])
        if x in pos: D[3*l:3*l+3,3*pos[x]:3*pos[x]+3]+=np.eye(3); M[3*l:3*l+3,3*pos[x]:3*pos[x]+3]+=np.eye(3)/2
        if y in pos: D[3*l:3*l+3,3*pos[y]:3*pos[y]+3]-=R; M[3*l:3*l+3,3*pos[y]:3*pos[y]+3]+=R/2
    return D,M,[l for l,(x,y) in enumerate(L) if x in pos and y in pos]
def Srange(D,M,ls,tail=0):
    e,V=np.linalg.eigh(D.T@D); G=(V*(np.exp(-e*tail)/e))@V.T; ev=np.array([np.linalg.eigvalsh(M[3*l:3*l+3]@G@M[3*l:3*l+3].T) for l in ls]); return (ev[:,0]+ev[:,1]).min(),(ev[:,1]+ev[:,2]).max()
g0=quad(lambda t:ive(0,2*t)**3,0,np.inf,limit=500)[0]; g1=quad(lambda t:ive(0,2*t)**2*ive(1,2*t),0,np.inf,limit=500)[0]
say('constants',abs(g0-.252731)<1e-5 and abs(g0-g1-1/6)<1e-6 and g0+g1<.3388 and 2*(g0+g1)<.6776,f'G0 {g0:.6f} {g1:.6f} S {g0+g1:.6f} Q {2*(g0+g1):.6f}')
mx=max(ive(0,2*t)**3*(4*np.pi*t)**1.5 for t in np.linspace(1,200,4000)); tl=max(l*quad(lambda t:ive(0,2*t)**3+ive(0,2*t)**2*ive(1,2*t),l*l,np.inf,limit=500)[0] for l in (1,1.5,2,3,5))
say('(d) heat kernel factor and tail at the flat field',mx<1.31 and tl<.12,f'sup {mx:.4f}, l x tail {tl:.4f}')
res=[]
for nm,n,per,eps in (('torus 3^3 Haar',3,1,None),('torus 3^3 weak',3,1,.4),('box 6^3 Haar',6,0,None),('box 6^3 flat',6,0,0.),('box 6^3 weak',6,0,.7)):
    nv,L,fr=box(n,per); U=haar(len(L)) if eps is None else ex(eps*rng.normal(size=(len(L),3)))
    D,M,ls=fastDM(nv,L,U,fr); lo,hi=Srange(D,M,ls); res.append((lo,hi)); ok=lo>=.2-1e-9 and (per or hi<=.3388); t2=0 if per else Srange(D,M,ls,4.)[1]
    X=np.zeros(3*len(L)); X[3*ls[0]:3*ls[0]+3]=rng.normal(size=3); S,Q,_,_,_=geom(D,M,X); q=X@X
    say(nm,ok and S<=Q<=2*S and t2<=.06,f'S per link {lo:.4f}..{hi:.4f}; one link S {S/q:.4f} Q {Q/q:.4f}; tail l=2 {t2:.4f}')
def flat(n):                                                   # S on the central link, flat field, n^3 free sites, frozen boundary (sine modes)
    k=np.arange(1,n+1)*np.pi/(n+1); c=(n+1)//2; f=2/(n+1)*np.sin(k*c)**2; g=2/(n+1)*np.sin(k*c)*np.sin(k*(c+1)); f1=2/(n+1)*np.sin(k*(c+1))**2
    e=6-2*(np.cos(k)[:,None,None]+np.cos(k)[None,:,None]+np.cos(k)[None,None,:]); return np.einsum('i,j,k,ijk',f/2+f1/2+g,f,f,1/e)
fl=[flat(n) for n in (4,41,161)]; say('flat field, centre of a large box: S tends to the upper constant from below',max(fl)<g0+g1 and fl[-1]>.33,' '.join(f'{x:.4f}' for x in fl))
say('planted: lower constant 0.25; upper constant 0.33',min(r[0] for r in res)<.25 and max(fl)>.33)
# descent: can the lower constant be violated at period 3, or at period 2 (double links, outside the hypothesis)?
for n in (3,2):
    nv,L,fr=box(n,1); best=9; U=haar(len(L)); step=.8; t=time.time(); 
    while time.time()-t<9:
        V=ex(step*rng.normal(size=(len(L),3))*(rng.random((len(L),1))<.2))@U; D,M,ls=fastDM(nv,L,V,fr); c=Srange(D,M,[0])[0]
        if c<best: best,U=c,V
        else: step=max(.05,step*.995)
    print(f'   random descent, period {n}: smallest S on one link {best:.4f} (bound 0.2'+(')' if n==3 else ', hypothesis period >= 3 not met)')); 
    if n==3: say('lower constant survives descent',best>=.2)
print('--- C. Theorem 3, the flow')
nv,lk,w,_=book; N=400000; U=haar(N,7); t=.7; W=word(U,w[0])
def ax(W,sg): c=tr(W)/2; v=co(W-dag(W))/1.; nrm=np.linalg.norm(v,axis=-1)[:,None]; n=sg[:,None]*v/nrm; th=np.arccos(np.clip(c,-1,1)); return np.where(sg>0,th,-th),n
sg=rng.choice([-1,1],N); th,n0=ax(W,sg)
if tr(ex(2*th[:1,None]*n0[:1])@dag(W[:1]))[0]<1.99: print('axis sign'); 
V=U.copy(); n=n0
for k in range(4):
    V[:,k]=ex(t*n)@U[:,k]; n=np.einsum('nji,nj->ni',Ad(U[:,k]),n)
say('axis returns after one turn, angle moves by 2t',np.abs(n-n0).max()<1e-6 and np.abs(tr(word(V,w[0]))/2-np.cos(th+2*t)).max()<1e-9)
chi=lambda U,n,th:(1+tr(word(U,(2,3,4,1,5,6,7,-2)))+tr(word(U,w[1]))**2)*(1+.8*np.cos(th)+.6*np.sin(th)*n[:,0])
lhs=np.sin(th+2*t)**2*chi(V,n0,th+2*t); r1=np.sin(th-2*t)**2*chi(U,n0,th); r2=np.sin(th)**2*chi(U,n0,th)
z=lambda a,b:(a-b).mean()/((a-b).std()/N**.5)
say('Haar goes to Haar x sin^2(theta-2t)/sin^2(theta)',abs(z(lhs,r1))<4,f'z={z(lhs,r1):.2f}'); say('planted: flow preserves Haar measure',abs(z(lhs,r2))>8,f'z={z(lhs,r2):.1f}')
c=4*(.5+2*(g0+g1))*2*np.pi**2; print(f'   step (2): exact 4(1/2+Qmax)(2pi)^2/2 = {c:.3f}, printed 93.1, used 93; 8 pi^2 = {8*np.pi**2:.3f}')
r=lambda b:(2/np.pi)*(1/(4*np.sqrt(b))-np.sin(1/np.sqrt(b))/4)*b**1.5
print(f'   step (4): ball constant {min(r(b) for b in np.geomspace(1,1e5,400)):.4f} (used 0.0243); -2 log Z <= |P|({8-4*np.log(.0243):.2f} + 6 log(1/g^2)), so E_0 <= |P|({.75+8-4*np.log(.0243):.2f} + 6 log); printed 47 + 12 log')
print('--- D. one plaquette, one frozen site: quotient = unit 3-sphere')
def spec(g2,l,K=90):
    n=np.arange(l,l+K); d=n*(n+2)+8/g2**2; o=-(4/g2**2)*np.sqrt((n+1-l)*(n+l+2)/((n+1)*(n+2))); return eigh_tridiagonal(d,o[:-1])
th,wt=np.polynomial.legendre.leggauss(160); th=(th+1)*np.pi/2; wt=wt*np.pi/2; ks=np.arange(1,91)
sn=np.sin(np.outer(th,ks)); cs=np.cos(np.outer(th,ks))
# S on the horizontal space {X_l = parallel transport of u}, u radial (n) and tangential, from the Green function
cyc=(4,[(0,1),(1,2),(2,3),(3,0)]); Sr=np.zeros((160,2)); Qr=0*Sr; xs=[]
for i,a in enumerate(th):
    U=np.array([np.eye(2)]*3+[ex([0,0,2*a])]); D,M=DM(*cyc,U,(0,))
    for j,u in enumerate(([0,0,1.],[1.,0,0])):
        S,Q,_,_,_=geom(D,M,np.tile(u,4)/2); Sr[i,j],Qr[i,j]=S,Q
say('1/2+Q=2 on the quotient',np.abs(Qr-1.5).max()<1e-6,f'S radial {Sr[:,0].min():.4f}..{Sr[:,0].max():.4f}, tangential {Sr[:,1].min():.4f}..{Sr[:,1].max():.4f}')
for g2 in (8,4,2,1,.5):
    e0,v0=spec(g2,0); e1,_=spec(g2,1); lam=min(e0[1],e1[0])-e0[0]; c=v0[:,0]*np.sign(v0[0,0]); u=sn@c; du=cs@(ks*c); ddu=-sn@(ks**2*c); ct=1/np.tan(th)
    p=u/np.sin(th); a=du/u-ct; F1=-2*a; F2=-2*(ddu/u-(du/u)**2+1/np.sin(th)**2); hF=np.stack([F2,ct*F1],1); rho=u*u*wt; rho/=rho.sum()
    out=[]; 
    for B in (Qr,Sr):
        k=(.5+B+hF).min(1); Hm=np.diag(ks**2-1+8/g2**2-e0[0])-(4/g2**2)*(np.eye(90,k=1)+np.eye(90,k=-1)); Km=(2/np.pi)*(sn*(k*wt)[:,None]).T@sn; out.append(eigh(Hm+Km)[0][0]); out.append(k.min())
    # weights of my choice, different on the four links: w_l = exp(a_l h + b_l h^2), Lw/w = -(q''+2cot q'+q'^2) + F' q', q=log w
    cen=(4/(3*g2))*(g2/2*(e0[0])-8/g2); i0=np.argmin(abs(th-3.0)); g_=np.pi-2e-2; u_=np.sin(ks*g_)@c; d_=(ks*np.cos(ks*g_))@c; dd_=-(ks**2*np.sin(ks*g_))@c; near=-2*(dd_/u_-(d_/u_)**2+1/np.sin(g_)**2)
    good=th<3.1; pw=[min((.5+B+hF).min(1)[good].min(),.5+B[-1,0]+cen) for B in (Qr,Sr)]
    say(f'  Hess F at U_p=-1 is (4/3g^2)(E_0-8/g^2) and <= -16/(3g^4)',abs(near-cen)<2e-2*abs(cen)+1e-3 and cen<=-16/(3*g2**2),f'{cen:.4f}, direct {near:.4f}, bound {-16/(3*g2**2):.4f}')
    h,h1,h2=2-2*np.cos(th),2*np.sin(th),2*np.cos(th); mus=[]; pl=[]
    for tr_ in range(4000):
        al=rng.normal(size=(4,2))*rng.choice([.03,.1,.3])*min(1,2/g2) if tr_ else np.zeros((4,2)); av=0
        for A,Bb in al: q1=(A+2*Bb*h)*h1; q2=(A+2*Bb*h)*h2+2*Bb*h1**2; av=av+(-(q2+2*ct*q1+q1**2)+F1*q1)/4
        mus.append((.5+Sr+hF+av[:,None]).min()); pl.append((.5+Qr+hF-10*av[:,None]).min())
    f1=v0[:,1]; uu=sn@f1; X=((cs@(ks*f1))*u-uu*du)/u**2; m=(rho*X*X).sum()
    t2=(rho*hF[:,0]*X*X).sum()/m; thr=e0[1]-e0[0]-2
    say(f'g^2={g2}',max(mus)<=lam and out[0]<=lam+1e-9 and out[2]<=lam and t2<=thr+1e-6,f'lambda_1 {lam:.4f}; scalar form with Q {out[0]:.4f} (pointwise {pw[0]:.3f}), with S {out[2]:.4f} (pointwise {pw[1]:.3f}); my weights with S {max(mus):.4f}; Thm 2: {t2:.3f} <= {thr:.3f}')
print('--- D2. short proof of Theorem 3: links +-1 with every plaquette -1, and |E| <= 2|P|')
def eta(p,m): return (-1)**sum(p[:m])
allm=all(eta((x,y,z),m)*eta(tuple(c+(i==m) for i,c in enumerate((x,y,z))),k)*eta(tuple(c+(i==k) for i,c in enumerate((x,y,z))),m)*eta((x,y,z),k)==-1 for x in range(4) for y in range(4) for z in range(4) for m in range(3) for k in range(m))
E=lambda a,b,c:(a-1)*b*c+a*(b-1)*c+a*b*(c-1); P=lambda a,b,c:(a-1)*(b-1)*c+(a-1)*b*(c-1)+a*(b-1)*(c-1)
say('field exists, |E|<=2|P|',allm and all(E(a,b,c)<=2*P(a,b,c) for a in range(2,15) for b in range(2,15) for c in range(2,15)))
print('--- E. Theorem 4, the per-link integration by parts, by finite differences')
g2=1.; e0,v0=spec(g2,0); c=v0[:,0]*np.sign(v0[0,0]); x,wx=np.polynomial.legendre.leggauss(36); x=(x+1)*np.pi/2; wx=wx*np.pi/2
al=np.array([[.3,0],[-.2,.1],[.15,-.05],[.4,.05]]); tot=np.zeros((4,4))
ff=lambda U:(lambda t:t+.35*t**2-.1*t**3)(tr(word(U,(1,2,3,4))))
for a,wa in zip(x,wx):
    U=np.array([ex([.3,-.2,.5]),ex([1.,.4,-.7]),np.eye(2),np.eye(2)]); U[3]=dag(U[0]@U[1]@U[2])@ex([0,0,2*a]); H,X=hess(ff,U); D,M=DM(*cyc,U,(0,)); _,_,_,Ph,_=geom(D,M,X)
    k=ks; u=np.sin(k*a)@c; du=(k*np.cos(k*a))@c; ct=1/np.tan(a); F1=-2*(du/u-ct); r=u*u*wa; h=2-2*np.cos(a); h1=2*np.sin(a); h2=2*np.cos(a)
    n=np.array([0,0,1.]); base=X  # direction of grad theta: X = f'(theta) grad theta, |grad theta|=1
    fp=np.linalg.norm(X)*np.sign(X@np.concatenate([Ad(dag(word(U,range(1,l+1))) if l else np.eye(2))@n for l in range(4)])); gt=X/fp
    for l in range(4):
        A,B=al[l]; q1=(A+2*B*h)*h1; q2=(A+2*B*h)*h2+2*B*h1**2; w0=np.exp(A*h+B*h*h); Lw=-(q2+2*ct*q1+q1**2)+F1*q1; J=(Ph@H)[:,3*l:3*l+3]; Xl=X[3*l:3*l+3]
        Y=J/w0-np.outer(gt*q1,Xl)/w0; tot[l]+=r*np.array([np.sum(J**2),Lw*(Xl@Xl),w0**2*np.sum(Y**2),(Lw-2*(-(q2+2*ct*q1+q1**2)+F1*q1))*(Xl@Xl)])
for l in range(4): say(f'link {l+1}',abs(tot[l,0]-tot[l,1]-tot[l,2])<1e-4*tot[l,0] and tot[l,0]>=tot[l,1],f'int |nabla_i X_l|^2 {tot[l,0]:.6f} = int (Lw/w)|X_l|^2 {tot[l,1]:.6f} + remainder {tot[l,2]:.6f}')
say('planted: opposite sign of Lw/w breaks the identity',all(abs(tot[l,0]+tot[l,1]-tot[l,2])>1e-2*tot[l,0] for l in range(4)))
print('RESULT',('OK' if not bad else f'{bad} FAILED'),f'{time.time()-T0:.0f} s')
