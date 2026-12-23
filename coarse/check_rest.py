import numpy as np, importlib.util, sys, time
from scipy.sparse.linalg import eigsh, LinearOperator
t0=time.time(); rng=np.random.default_rng(7)
def load(n):
    s=importlib.util.spec_from_file_location(n,__file__.replace('check_rest',n)); m=importlib.util.module_from_spec(s); return s,m
def top_ratio(E,A):          # sup over r of E Var(r|z)/<r,H r>; A rows z: E[r_n|z] sqrt(nu(z))
    Eh=1/np.sqrt(E[1:]); C=A[:,1:]*Eh
    return eigsh(LinearOperator((len(Eh),)*2,matvec=lambda v:Eh*Eh*v.ravel()-(C.conj().T@(C@v.ravel())).real),k=1,which='LA',tol=1e-6,return_eigenvectors=False)[0]
print("== D1 rotor phi (coarse) with an oscillator q (fine): H = B(p-theta/2pi)^2 + w a+a + g w cos(m phi)(a+a+), B=1, w=4")
def rot(theta,g,m,Ls,w=4.,nr=12,no=36):
    n=np.arange(-nr,nr+1); a=np.diag(np.sqrt(np.arange(1,no)),1); I=np.eye(no)
    sh=np.zeros((len(n),)*2); 
    for i in range(len(n)-m): sh[i,i+m]=sh[i+m,i]=.5
    H=np.kron(np.diag((n-theta/(2*np.pi))**2),I)+np.kron(np.eye(len(n)),w*np.diag(np.arange(no)))+g*w*np.kron(sh,a+a.T)
    e,psi=np.linalg.eigh(H); E=e-e[0]; ng=64; ph=2*np.pi*np.arange(ng)/ng; F=np.exp(1j*np.outer(ph,n))/np.sqrt(ng)
    keep=E<60; psi=psi[:,keep]; E=E[keep]; X=np.einsum('gn,nok->gok',F,psi.reshape(len(n),no,-1)); out=[]
    for L in Ls:
        p=np.exp(-E*L); P=np.log(p.sum()**2/(p**2).sum()); s=0; kp=0
        for x in X:
            k=(x*p)@x.conj().T; s+=np.linalg.norm(k); f=x[:,0]; kp+=(f.conj()@k@f).real/(abs(f)**2).sum()
        Dc=2*np.log(s/np.sqrt((p**2).sum())); out.append(f"L={L}: P={P:.4f} Dc={Dc:.4f} fine={P-Dc:.4f} B={-2*np.log(kp/p.sum()):.4f}")
    return E[1],out
for th,m in ((np.pi,2),(0,2),(np.pi,1)):
    for g in (0,.3,1.):
        e1,o=rot(th,g,m,(.5,1.,2.,4.)); print(f"theta={th/np.pi:.0f}pi m={m} g={g}: gap={e1:.4f} "+" ; ".join(o))
print("== D2 two sites, H=-Lap/2+(x1-x2)^2+v(x1)+v(x2), coarse u=(x1+x2)/sqrt2, fine f: sup Var/<r,Hr> against 1/w_f = 0.5 (proved for convex v)")
def two(lam,mu,ng=44,R=None):
    R=R or (4.2 if lam else 9.); x=np.linspace(-R,R,ng); h=x[1]-x[0]; d=np.subtract.outer(np.arange(ng),np.arange(ng))
    with np.errstate(divide='ignore'): K=np.where(d==0,np.pi**2/6,(-1.)**d/np.where(d==0,1,d)**2)/h**2
    u,f=np.meshgrid(x,x,indexing='ij'); a,b=(u+f)/2**.5,(u-f)/2**.5; v=lambda t:lam*t**4+.5*mu*t*t
    H=np.kron(K,np.eye(ng))+np.kron(np.eye(ng),K)+np.diag((2*f*f+v(a)+v(b)).ravel())
    e,psi=np.linalg.eigh(H); E=e-e[0]; psi=psi[:,E<120]; E=E[E<120]; X=psi.reshape(ng,ng,-1); nu=(X[:,:,0]**2).sum(1)
    A=np.einsum('uf,ufn->un',X[:,:,0],X)/np.sqrt(np.maximum(nu,1e-300))[:,None]; r=top_ratio(E,A); out=[]
    for L in (2.,4.):
        p=np.exp(-E*L); s=sum(np.linalg.norm((X[i]*p)@X[i].T) for i in range(ng)); P=np.log(p.sum()**2/(p**2).sum()); Dc=2*np.log(s/np.sqrt((p**2).sum()))
        out.append(f"L={L:.0f} P={P:.4f} Dc={Dc:.4f} fine={P-Dc:.5f}")
    return E[1],r,out
for lam,mu in ((0,.1),(.1,.1),(1,0),(10,0),(1,-2),(1,-4),(1,-8),(1,-12)):
    e1,r,o=two(lam,mu); print(f"lambda={lam} mu={mu} {'convex' if mu>=0 else 'double well'}: gap={e1:.4f} sup={r:.4f} {'OK' if r<=.5001 else 'above 0.5'}  "+" ; ".join(o))
print("== A6 chain over scales, photons (per colour, zero mode left out): Dc at l = 2L, L, L/2, L/4, L/8 (N=2L sites)")
s,g=load('check_gauss'); src=open(s.origin).read().split('print("=== A1')[0]; ns={}; exec(src,ns)
for N in (16,32,48):
    r=[]
    for nb in (2,4,8,16):
        if N%nb==0 and N//nb>1: P,D,f=ns['photon'](nb,N//nb,N//2); r.append(f"l=2L/{nb}: Dc={D:.4f} fine={f:.4f}")
    print(f"N={N} P={P:.4f} l=2L: Dc=0 ; "+" ; ".join(r))
print("== E accuracy. 2D Ising ring N=12, L=6: K with P = 0.058; blocks of 3 and 2")
s,_=load('check_exact'); src=open(s.origin).read(); src=src[src.index('def ising'):src.index("if 'I' in")]; ns2=dict(np=np); exec(src,ns2); ising,fibres=ns2['ising'],ns2['fibres']
N,L=12,6
def model(K,extra=None,Kt=None):
    Kt=K if Kt is None else Kt
    x,V=ising(N,K); V=V*np.exp(.5*extra(x)) if extra else V
    t=np.array([[np.exp(Kt),np.exp(-Kt)],[np.exp(-Kt),np.exp(Kt)]])
    return x,V,t
def spec(K,extra=None,Kt=None,k=60):
    x,V,t=model(K,extra,Kt)
    def mv(v):
        a=(v.ravel()*V).reshape((2,)*N)
        for i in range(N): a=np.tensordot(t,a,axes=(1,N-1))
        return a.ravel()*V
    ev,psi=eigsh(LinearOperator((2**N,)*2,matvec=mv,dtype=float),k=k,which='LA',tol=1e-11,v0=np.ones(2**N)+.1*rng.random(2**N)); o=np.argsort(-ev); return x,ev[o]/ev[o[0]],psi[:,o]
def Pof(lam): p=lam**L; return np.log(p.sum()**2/(p**2).sum())
lo,hi=.2,.35
for _ in range(18):
    m=.5*(lo+hi); lo,hi=(m,hi) if Pof(spec(m)[1])<.058 else (lo,m)
K0=.5*(lo+hi); x,lam,psi=spec(K0); P0=Pof(lam); print(f"K0={K0:.5f} P={P0:.5f}")
ops={"K (all bonds)":None,"second neighbours in the slice":lambda x:(x*np.roll(x,2,1)).sum(1),"four spins in a row":lambda x:(x*np.roll(x,1,1)*np.roll(x,2,1)*np.roll(x,3,1)).sum(1)}
for nme,f in ops.items():
    h=1e-3; P1=Pof(spec(K0+h)[1]) if f is None else Pof(spec(K0,lambda x:h*f(x))[1]); dP=(P1-P0)/h; osc=2 if f is None else 1
    print(f"  bulk term '{nme}': dP/d(eps per site, sup norm)={dP/osc:.3f} ; sup-norm theorem allows 2|B2|=288 ; tolerance for a change 0.029: {0.029/abs(dP/osc):.4f} against {0.029/288:.6f}")
p=lam**L; kk=(psi*p)@psi.T
for M in (3,2):
    lab=fibres(x,M); o=np.argsort(lab,kind='stable'); st=np.r_[0,np.flatnonzero(np.diff(lab[o]))+1]
    N2=np.add.reduceat(np.add.reduceat(kk[np.ix_(o,o)]**2,st,0),st,1); rho=N2/N2.sum(); n=len(rho); kap=np.sqrt(rho)
    Dc=lambda r:2*np.log(np.sqrt(np.diag(r)).sum()/np.sqrt(r.sum())); Hs=lambda r:-2*np.log(np.linalg.eigvalsh(np.sqrt(r/r.sum()))[-1])
    A=np.add.reduceat(psi[o]*psi[o][:,:1],st,0)/np.sqrt(np.add.reduceat(psi[o][:,0]**2,st))[:,None]; S=(p**2*(1-(A**2).sum(0))).sum()/1.0
    t=(p**2).sum()-1; tL=p.sum()-1
    print(f"  M={M}: {n} coarse states, Dc={Dc(rho):.5f} fine={P0-Dc(rho):.5f} H*={Hs(rho):.6f} ; Theorem D: (1+t)^.5={np.sqrt(1+t):.6f} <= {np.exp(Hs(rho)/2)*(1+np.sqrt(2*S)):.6f}")
    blk=np.array([x[np.flatnonzero(lab==u)[0]].reshape(-1,M).sum(1) for u in range(n)])
    for eta in (.01,.1,.5,1.):
        a=np.zeros(n); 
        J=rng.normal(size=(M+1,M+1)); 
        for i in range(blk.shape[1]): a+=J[(blk[:,i]+M)//2,(blk[:,(i+1)%blk.shape[1]]+M)//2]
        a*=eta; r1=rho*np.exp(a[:,None]+a[None,:]); c=rng.normal(size=(n,n)); c=(c+c.T)/2**.5; r2=rho*np.exp(eta*c); r3=rho*np.exp(eta*(2*np.eye(n)-1))
        print(f"    eta={eta}: one-slice error, sum over block pairs, rms {np.std(a[:,None]+a[None,:]):.3f}: dDc={Dc(r1)-Dc(rho):+.5f} dH*={Hs(r1)-Hs(rho):+.6f} | random cross error rms {eta}: dDc={Dc(r2)-Dc(rho):+.5f} dH*={Hs(r2)-Hs(rho):+.6f} | worst cross sign: dDc={Dc(r3)-Dc(rho):+.5f} dH*={Hs(r3)-Hs(rho):+.6f}")
print("== E2 free fields: 4D action error. w^2 -> p^2 + eta p^4 (l = 1 block unit), scalar without zero mode, box of side T: change of P against eta")
for T in (2,4,8,16):
    q=2*np.pi*np.arange(2*T)/(2*T); h=2-2*np.cos(q); X=(h[:,None,None]+h[None,:,None]+h[None,None,:]).ravel()[1:]
    f=lambda e,z=1.:-np.log(np.tanh(np.arcsinh(np.sqrt(X*(1+e*X))/2)*T)).sum()
    print(f"  T={T}: P={f(0):.4f} dP/deta={(f(1e-4)-f(0))/1e-4:+.4f} ; sup-type count 2|B2|={32*T**4}")
print(f"time {time.time()-t0:.0f}s")
