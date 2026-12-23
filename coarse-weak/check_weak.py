# checks for WEAK.md. floating point, no proofs. usage: python -I check_weak.py [A B C D E F G]
import os
os.environ['VECLIB_MAXIMUM_THREADS']='1'; os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np, itertools, sys, time
import signal; signal.alarm(110)   # stops itself
rng=np.random.default_rng(5); t0=time.time()
sel=sys.argv[1:] or list("ABCDEFG")

def secA():
    print("A. slab variables on random transfer matrices: P<=Dc+F, Tr M(u)^2<=|M(u)|_2^2, 0<=Dc<=2log(1+t(L-2h))-log(1+t(2L))")
    bad=0; neg=0; dcbig=0; n=0
    for trial in range(400):
        d=6; nu=int(rng.integers(2,7)); L=int(rng.integers(3,7)); h=1
        x=rng.normal(size=(d,3)); c=rng.uniform(.2,2)
        T=np.exp(-c*((x[:,None]-x[None])**2).sum(-1)); w=np.exp(rng.normal(size=d)*rng.uniform(0,2)); T=T*w[:,None]*w[None]
        # reflection covariant random kernel q(u|x0,x1,x2), theta u = tau(u)
        q=rng.random((nu,d,d,d))**rng.integers(1,12); tau=np.arange(nu)
        if nu>=4: tau[[0,1]]=tau[[1,0]]
        q=q+np.transpose(q,(0,3,2,1))[tau]; q/=q.sum(0)
        K=np.einsum('uabc,ab,bc->uac',q,T,T)          # slab operator of time 2h=2
        lam,V=np.linalg.eigh(T); S=(V*lam**((L-2*h)/2))@V.T
        M=np.einsum('ab,ubc,cd->uad',S,K,S)
        assert np.allclose(M[tau],np.transpose(M,(0,2,1)))
        ZL=(lam**L).sum(); Z2=(lam**(2*L)).sum(); l1=lam[-1]
        a=np.einsum('uaa->u',M); hs=np.sqrt((M**2).sum((1,2))); b=np.einsum('uab,uba->u',M,M)
        P=2*np.log(ZL)-np.log(Z2); Dc=2*np.log(hs.sum())-np.log(Z2); F=2*np.log(a.sum()/hs.sum())
        up=2*np.log((lam**(L-2*h)).sum()*l1**(2*h))-np.log(Z2)
        assert abs(P-Dc-F)<1e-9
        n+=1; bad+= (b>hs**2*(1+1e-12)).any() or Dc<-1e-12 or Dc>up+1e-10; neg+=F<-1e-12; dcbig+=Dc>P+1e-12
    print(f"   {n} cases, violations {bad}; planted 'F>=0 for slabs' fails in {neg}, 'Dc<=P for slabs' fails in {dcbig}")

def freeF(r,M,J,layers,mass=0.0,tavg=False):
    """scalar field 3+1, lattice, block side M sites, L=r*M, slice (2L)^3; pinned block averages (J-fold box) on time layers.
       returns sum over coarse momenta of 2logZ_L(u)-logZ_2L(u,u), and P"""
    L=r*M; n=2*r; tot=0.; Pt=0.
    m1=2*np.pi*np.arange(M)/M
    ks=range(n//2+1); 
    lay=np.array(layers)
    for a in itertools.combinations_with_replacement(ks,3):
        mult=len(set(itertools.permutations(a)))
        for z in a: mult*= 1 if z in (0,n//2) else 2
        k=[2*np.pi*z/(2*L) for z in a]
        p=[ki+m1 for ki in k]
        def ww(q): 
            s=np.sin(q/2); num=np.sin(q*M/2)
            return np.where(abs(s)<1e-14,1.0,num/(M*np.where(abs(s)<1e-14,1,s)))
        w1=[ww(q)**J for q in p]
        W=(w1[0][:,None,None]*w1[1][None,:,None]*w1[2][None,None,:]).ravel()**2
        ph=[4*np.sin(q/2)**2 for q in p]
        s2=(ph[0][:,None,None]+ph[1][None,:,None]+ph[2][None,None,:]).ravel()+mass**2
        zero=s2<1e-20
        if zero.any(): s2=np.where(zero,(1e-4/L)**2,s2)
        om=2*np.arcsinh(np.sqrt(s2)/2)
        x=om*L/2; Pk=np.log(1/np.tanh(x)).sum()
        nl=len(lay)
        dt=abs(lay[:,None]-lay[None])
        e=np.exp(-om)
        def G(t,sg): # sg=+1 periodic, -1 antiperiodic with period L
            return (np.exp(-om*t)+sg*np.exp(-om*(L-t)))/(1-sg*np.exp(-om*L))/(2*np.sinh(om))
        Gp=np.zeros((nl,nl)); Ga=np.zeros((nl,nl))
        ts=range(M) if tavg else [0]
        for s in ts:
            for sp in ts:
                D=(lay[:,None]+s)-(lay[None]+sp); 
                for i in range(nl):
                    for j in range(nl):
                        t=abs(D[i,j]); Gp[i,j]+=(W*G(t,1)).sum(); Ga[i,j]+=(W*G(t,-1)).sum()
        f=Pk+.5*(np.linalg.slogdet(Ga)[1]-np.linalg.slogdet(Gp)[1])
        tot+=mult*f; Pt+=mult*Pk if not zero.any() else 0
    return tot,Pt

def secB():
    print("B. free scalar 3+1, ONE slice pinned (block averages of side l, J-fold smoothing). F^slice")
    for J in (1,2,3):
        v=[freeF(r,3,J,[0])[0] for r in (2,4,8,16,32)]
        print(f"   J={J} R0/l=2,4,8,16,32: "+" ".join(f"{x:.3e}" for x in v)+"  local exponents "+" ".join(f"{np.log2(v[i]/v[i+1]):.2f}" for i in range(4))+f"  expected {2*J+1}")
    for J in (1,2):
        print(f"   cutoff: J={J}, R0/l=4, l/a=2,3,5,9: "+" ".join(f"{freeF(4,M,J,[0])[0]:.4e}" for M in (2,3,5,9)))
    for lay in ([0,1],[0,3],[0,3,6]):
        v=[freeF(r,3,1,lay)[0] for r in (4,8,16,32)]
        print(f"   J=1, l/a=3, sharp slices at times {lay} pinned, R0/l=4,8,16,32: "+" ".join(f"{x:.2e}" for x in v)+"  exponents "+" ".join(f"{np.log2(abs(v[i]/v[i+1])):.2f}" for i in range(3)))
    kk=sorted(sum(z*z for z in a) for a in itertools.product(range(-9,10),repeat=3)); kk=np.pi*np.sqrt(np.array(kk[1:]))
    print(f"   leading coefficient for J=1, continuum: 2 zeta(3)/(2 pi)^3 sum (pi|n|)^3/sinh(pi|n|) = {2*1.2020569/(2*np.pi)**3*(kk**3/np.sinh(kk)).sum():.3f}; found (R0/l)^3 F = {32**3*freeF(32,3,1,[0])[0]:.3f} (l/a=3), {16**3*freeF(16,7,1,[0])[0]:.3f} (l/a=7, R0/l=16)")
    print(f"   box number of the unpinned field (zero mode left out) R0/l=8: {freeF(8,3,1,[0])[1]:.3f}")

def secC():
    print("C. free scalar 3+1, SLAB of n layers of 4D block averages (J=1) pinned: 2logZ_L(u)-logZ_2L(u,u); sign may alternate")
    for r,M,ns in ((8,3,(1,2,3,4,5,6)),(8,5,(1,2,3,4)),(16,2,(1,2,3,4,6,8))):
        v=[freeF(r,M,1,[M*i for i in range(n)],tavg=True)[0] for n in ns]
        print(f"   R0/l={r}, l/a={M}, n={ns}: "+" ".join(f"{x:.2e}" for x in v))

def secD():
    print("D. cubic coupling, order lambda^2, in D=ds+1: 18 sum A^2 B in units lambda^2 R0^(6-D) [expected (l/R0)^3] and 18 sum A B^2 in units lambda^2 l^(6-D) [expected (l/R0)^1]")
    def coeff(ds,r,M,nl):
        L=r*M; N=2*L; mu=0.02/L
        sh=(N,)*(ds+1)      # time axis last
        ph=4*np.sin(np.pi*np.arange(N)/N)**2
        den=mu**2+sum(ph.reshape([-1 if i==j else 1 for j in range(ds+1)]) for i in range(ds+1))
        g=np.fft.ifftn(1/den).real
        nb=2*r; blocks=list(itertools.product(range(nb),repeat=ds))
        lays=[t for t in range(nl)]; pins=[(b,t+s*L) for s in (0,1) for t in range(0,nl*M,M) for b in blocks] if nl>1 or True else None
        tav=nl>1 or SL
        # block indicator transform
        ind=np.zeros(sh); ix=tuple([slice(0,M)]*ds)+(slice(0,M) if tav else slice(0,1),)
        ind[ix]=1
        fi=np.fft.fftn(ind)
        gq=np.fft.ifftn(fi/den).real       # G Q^T for block at origin
        cols=np.stack([np.roll(gq,tuple(M*x for x in b)+(t,),axis=tuple(range(ds+1))).ravel() for b,t in pins],1)
        gqq=np.fft.ifftn(fi*np.conj(fi)/den).real
        Pm=np.array([[gqq[tuple((M*(b[i]-c[i]))%N for i in range(ds))+((t-s)%N,)] for c,s in pins] for b,t in pins])
        inv=np.linalg.inv(Pm)
        tot=np.zeros(2)
        # x in one block at origin, all times in the strip 0..L-1; weight nb^ds
        idx=np.arange(N**(ds+1)).reshape(sh)
        for xs in itertools.product(range(M),repeat=ds):
            row=cols[idx[xs][:L]]@inv            # L x pins
            for t0_ in range(0,L,16):
                ch=range(t0_,min(L,t0_+16))
                free=np.stack([np.roll(g,xs+(t,),axis=tuple(range(ds+1))).ravel() for t in ch])
                Gp=(free-row[list(ch)]@cols.T).reshape((len(ch),)+sh)
                A=Gp[...,:L]; B=Gp[...,L:]
                tot+=[(A*A*B).sum(),(A*B*B).sum()]
        D=ds+1
        return 18*nb**ds*tot/np.array([float(L)**(6-D),float(M)**(6-D)])
    for ds,M,rs in ((1,4,(4,8,16)),(1,8,(4,8,16)),(2,2,(4,8)),(2,3,(4,6))):
        SL=False
        v=np.array([coeff(ds,r,M,1) for r in rs]); lr=np.log(np.array(rs[1:])/np.array(rs[:-1]))
        ex=[-np.diff(np.log(abs(v[:,i])))/lr for i in (0,1)]
        print(f"   {ds}+1, l/a={M}, R0/l={rs}: one slice, A^2B "+" ".join(f"{x:.2e}" for x in v[:,0])+" exponents "+" ".join(f"{e:.2f}" for e in ex[0])+";  AB^2 "+" ".join(f"{x:.2e}" for x in v[:,1])+" exponents "+" ".join(f"{e:.2f}" for e in ex[1]),flush=True)
    SL=True
    w=[coeff(1,8,4,n) for n in (1,2,3,4)]
    print("   1+1, l/a=4, R0/l=8, slab of n=1,2,3,4 block layers: A^2B "+" ".join(f"{x[0]:.1e}" for x in w)+";  AB^2 "+" ".join(f"{x[1]:.1e}" for x in w))

def secE():
    print("E. gas on a ring: short labels, flags; Xi(glued) = Xi(V')Xi(V'') if no flag cluster crosses the slab")
    def Xi(flags,N,K,smax):
        # admissible families: disjoint intervals [i,i+s), each containing a flag, covering all flags; K depends on start-window content
        fl=[i for i in range(N) if flags[i]]
        if not fl: return 1.0
        def rec(rem,used):
            if not rem: return 1.0
            x=min(rem); tot=0.
            for s in range(1,smax+1):
                for i in range(x-s+1,x+1):
                    sup=frozenset((i+j)%N for j in range(s))
                    if sup&used: continue
                    D=frozenset(y for y in sup if flags[y])
                    tot+=K(tuple(flags[(i+j)%N] for j in range(s)),tuple(vals[(i+j)%N] for j in range(s)))*rec(rem-D,used|sup)
            return tot
        return rec(frozenset(fl),frozenset())
    def K(f,v): return np.sin(7.3*sum((j+1)*x for j,x in enumerate(v))+len(f))*0.7**len(f)
    L=10; slab=6; smax=3; ok=[0,0.]; cr=[0,0.]
    for _ in range(400):
        u=rng.random(slab); fu=rng.random(slab)<.4
        o1,o2=rng.random(L-slab),rng.random(L-slab); f1,f2=rng.random(L-slab)<.25,rng.random(L-slab)<.25
        v1=np.r_[u,o1]; v2=np.r_[u,o2]; F1=np.r_[fu,f1]; F2=np.r_[fu,f2]
        vg=np.r_[u,o1,u,o2]; Fg=np.r_[fu,f1,fu,f2]
        # membrane: a run of smax-1 =2 free sites is enough for labels of length <=3 if two labels can not meet: need run >= 2*(smax-1)
        run=max((sum(1 for _ in g) if not k else 0) for k,g in itertools.groupby(fu))
        if Fg.sum()>7: continue
        res=[]
        for vals_,F_,N_ in ((v1,F1,L),(v2,F2,L),(vg,Fg,2*L)):
            global vals; vals=vals_; res.append(Xi(F_,N_,K,smax))
        d=abs(res[2]-res[0]*res[1])
        if run>=2*(smax-1): ok[0]+=1; ok[1]=max(ok[1],d)
        elif run<=1: cr[0]+=1; cr[1]=max(cr[1],d)
    print(f"   with a flag-free membrane: {ok[0]} cases, largest defect {ok[1]:.1e};  planted, no membrane: {cr[0]} cases, largest defect {cr[1]:.1e}")
def secF():
    print("F. one slice: delta_n <= q(s) e^(s E_n), q(s) = |Q T^s Q| in the vacuum law; P-Dc <= -2 log(1 - q t(L-s)/(1+t(L)))")
    bad=0; planted=0; tight=[]
    for trial in range(400):
        d=8; L=int(rng.integers(3,8)); x=rng.normal(size=(d,2)); T=np.exp(-rng.uniform(.1,2)*((x[:,None]-x[None])**2).sum(-1))
        w=np.exp(rng.normal(size=d)*rng.uniform(0,1.5)); T=T*w[:,None]*w[None]
        lam,V=np.linalg.eigh(T); lam=np.maximum(lam,1e-300)/lam[-1]; T=(V*lam)@V.T; psi=abs(V[:,-1]); E=-np.log(lam)
        lab=np.r_[0,1,2,rng.integers(0,3,size=d-3)]
        Pi=np.zeros((d,d))
        for c in range(3):
            v=psi*(lab==c); Pi+=np.outer(v,v)/(v@v)
        Q=np.eye(d)-Pi; k=(V*lam**L)@V.T
        P=2*np.log((lam**L).sum())-np.log((lam**(2*L)).sum())
        Dc=2*np.log(sum(np.sqrt((k[np.ix_(lab==c,lab==c)]**2).sum()) for c in range(3)))-np.log((lam**(2*L)).sum())
        delta=np.einsum('in,ij,jn->n',V,Q,V)
        for s_ in (1,2):
            q=np.linalg.eigvalsh(Q@((V*lam**s_)@V.T)@Q)[-1]
            bad+=(delta>q*lam**(-s_)*(1+1e-9)+1e-12).any()
            t=lambda m:(lam[:-1]**m).sum()
            arg=1-q*t(L-s_)/(1+t(L))
            if arg>0:
                bad+=P-Dc>-2*np.log(arg)+1e-10; tight.append((-2*np.log(arg),P-Dc))
            planted+=(delta[:-1]>q*(1+1e-9)).any()
    tt=np.array(tight); big=tt[tt[:,0]>1e-8]; small=tt[tt[:,0]<=1e-8]; rr=big[:,1]/big[:,0]
    print(f"   {len(big)} pairs with bound > 1e-8: median (P-Dc)/bound {np.median(rr):.2f}, max {rr.max():.4f}; {len(small)} pairs below 1e-8 (rounding), largest excess {max((small[:,1]-small[:,0]).max(),0) if len(small) else 0:.1e}")
    print(f"   400 cases, s=1,2: violations {bad}; planted 'delta_n <= q(s)' fails in {planted} of 800")
def secG():
    print("G. centre twist: block link = projected average of transports root->x->x+M e->root over the block, SU(2), 2D slice 9x9, M=3")
    M=3; n=3; N=M*n; worst=[0.,0.]
    def rq(eps):
        v=rng.normal(size=4)*np.array([0,eps,eps,eps]); v[0]=1; v/=np.linalg.norm(v)
        return np.array([[v[0]+1j*v[3],v[2]+1j*v[1]],[-v[2]+1j*v[1],v[0]-1j*v[3]]])
    for trial in range(20):
        U=np.array([[[rq(.5) for y in range(N)] for x_ in range(N)] for mu in range(2)])
        W=U.copy(); c=int(rng.integers(0,N)); W[0,c]*=-1          # twist the links crossing the plane x=c
        def line(F,p,mu,k):
            g=np.eye(2,dtype=complex); p=list(p)
            for _ in range(k): g=g@F[mu,p[0]%N,p[1]%N]; p[mu]+=1
            return g,p
        def block(F,b,mu):
            tot=0
            for a in range(M):
                for c_ in range(M):
                    r=(M*b[0],M*b[1]); g1,p=line(F,r,0,a); g2,p=line(F,p,1,c_); g3,p2=line(F,p,mu,M)
                    r2=[r[0]+(M if mu==0 else 0),r[1]+(M if mu==1 else 0)]
                    h1,p=line(F,r2,0,a); h2,p=line(F,p,1,c_)
                    tot=tot+g1@g2@g3@(h1@h2).conj().T
            return tot/np.sqrt(np.linalg.det(tot).real)
        def obs(F):
            B={(mu,i,j):block(F,(i,j),mu) for mu in range(2) for i in range(n) for j in range(n)}
            w=np.trace(B[0,0,0]@B[0,1,0]@B[0,2,0]).real
            p=np.trace(B[0,0,0]@B[1,1,0]@B[0,0,1].conj().T@B[1,0,0].conj().T).real
            return w,p
        (w1,p1),(w2,p2)=obs(U),obs(W); worst[0]=max(worst[0],abs(w1+w2)); worst[1]=max(worst[1],abs(p1-p2))
    print(f"   winding line of block links changes sign (defect {worst[0]:.1e}), block plaquette does not change (defect {worst[1]:.1e}): block links see the flux sectors, contractible loops do not")
for s in sel:
    globals()["sec"+s](); print(f"   [{time.time()-t0:.1f} s]",flush=True)
