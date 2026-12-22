#!/usr/bin/env python3
"""Free-field numbers for block transformations of factor 2 in 4D (one colour, angles as variables).
Quadratic action (b/2) sum A* M A; Wilson M = |p|^2 (transverse projector).  Everything floating point (CHECKED)."""
import numpy as np, itertools, sys, time
np.set_printoptions(precision=4, suppress=True, linewidth=150)
t0=time.time()
# ---------- averaged block field (equal to nested midpoints), after n cycles and k further directions ----------
x,wx=np.polynomial.legendre.leggauss(160)
def schwinger(scale):           # nodes for int_0^inf dt exp(-t q^2)
    s=(x+1)/2; a,b=np.log(1e-7*scale),np.log(3e3*scale); t=np.exp(a+(b-a)*s); return t, wx/2*(b-a)*t
def C_avg(P,R,a):
    """covariance (diagonal in Feynman gauge) of the averaged field. P: (N,4). R: block sizes (0 = continuum limit), a: relative spacings"""
    T,W=schwinger(1.0)
    P=np.asarray(P,float); N=len(P); f=np.empty((4,N,len(T))); g=np.empty_like(f)
    for r in range(4):
        if R==0:
            l=np.arange(-40,41); q=P[:,r,None]+2*np.pi*l; D2=np.where(abs(q)<1e-12,1,np.sinc(q/2/np.pi)**2); q2=(q/a[r])**2
        else:
            m=R*a[r]; q=(P[:,r,None]+2*np.pi*np.arange(m))/m; s=np.sin(q/2)
            D2=np.where(abs(s)<1e-12,1,(np.sin(m*q/2)/np.where(abs(s)<1e-12,1,m*s))**2); q2=4*s*s*R*R
        e=np.exp(-q2[:,:,None]*T[None,None,:]); f[r]=(D2[:,:,None]*e).sum(1); g[r]=(D2[:,:,None]**2*e).sum(1)
    C=np.empty((N,4))
    for m in range(4):
        pr=np.ones((N,len(T)))
        for r in range(4): pr=pr*(g[r] if r==m else f[r])
        C[:,m]=(pr*W).sum(1)*a[m]**2/np.prod(a)
    return C
def dvec(P): return np.exp(1j*np.asarray(P))-1
def action(C,P):                # M = D - D d d* D/(d* D d), D = 1/C : gauge-invariant quadratic form
    d=dvec(P); D=1/C; n=(D*abs(d)**2).sum(-1); n=np.where(n<1e-13,1,n); v=D*d
    return D[...,:,None]*np.eye(4)-v[...,:,None]*v[...,None,:].conj()/n[...,None,None]
def wilson(P,a=(1,1,1,1)):      # (1/2) sum w_mn |F_mn|^2, w = a_s a_t/(a_m a_n)
    d=dvec(P); M=np.zeros(d.shape[:-1]+(4,4),complex); pa=np.prod(a)
    for m in range(4):
        for n in range(4):
            if n!=m:
                w=pa/(a[m]*a[n])**2; M[...,m,m]+=w*abs(d[...,n])**2; M[...,m,n]-=w*d[...,m]*d[...,n].conj()
    return M
def fluct_gap(Mfun,e,K):        # smallest eigenvalue of the form in xi (A = +xi, -xi on the two members of a pair)
    H=0; idx=[m for m in range(4) if m!=e]
    for j in (0,1):
        p=K.copy(); p[:,e]=(K[:,e]+2*np.pi*j)/2; H=H+0.5*abs(1-np.exp(-1j*p[:,e]))[:,None,None]**2*Mfun(p)[:,idx][:,:,idx]
    return np.linalg.eigvalsh(H)
g1=np.linspace(0,np.pi,5); eps=1e-4
grid=np.array(list(itertools.product(g1,repeat=4)))+eps*np.array([1,.7,.4,.2])
rng=np.random.default_rng(1); grid=np.vstack([grid,rng.uniform(-np.pi,np.pi,(400,4))])
names={0:'fixed point'}
print('A. Nested midpoints = block average. Smallest eigenvalue of the fluctuation form (units b), sub-steps in directions 1,2,3,4;')
print('   PROVED lower bounds 4, 2, 4, 8 for every number of cycles')
for R in (1,2,4,16,0):
    out=[];rat=[]
    for k in range(4):
        a=np.array([2]*k+[1]*(4-k)); 
        if R==1: Mf=lambda p,a=a: action(C_avg(p,1,a),p)
        else:    Mf=lambda p,a=a: action(C_avg(p,R,a),p)
        ev=fluct_gap(Mf,k,grid); out.append(ev[:,0].min())
        Mg=Mf(grid); Mw=wilson(grid,a); 
        # ratio action / anisotropic Wilson on the transverse space
        lo=9;hi=0
        for i in [j for j in range(len(grid)) if abs(grid[j]).max()>0.1]:
            w,U=np.linalg.eigh(Mw[i]); s=w>1e-9*w.max(); B=U[:,s]/np.sqrt(w[s]); r=np.linalg.eigvalsh(B.conj().T@Mg[i]@B); lo=min(lo,r[0]);hi=max(hi,r[-1])
        rat.append((lo,hi))
    print('  fine side per block %s: gaps'%({0:'infinite'}.get(R,R)),np.round(out,4),' action/Wilson in [%s]'%'; '.join('%.3f, %.3f'%r for r in rat))
print('  planted: bound 4.2 for the first direction at R=1 ->', 'REFUSED' if fluct_gap(lambda p:wilson(p),0,grid)[:,0].min()<4.2 else 'accepted (BAD)')
print('  %.0f s'%(time.time()-t0)); 
# decay of the fixed point action
N=16; ax=2*np.pi*np.arange(N)/N; Pg=np.stack(np.meshgrid(ax,ax,ax,ax,indexing='ij'),-1).reshape(-1,4); Pg=np.where(Pg>np.pi,Pg-2*np.pi,Pg)
def decay(C0,label):
    M=action(C0,Pg); M[0]=0; X=np.fft.ifftn(M.reshape(N,N,N,N,4,4),axes=(0,1,2,3)).real
    nrm=np.sqrt((X**2).sum((-1,-2))); 
    prof=[nrm[r,0,0,0] for r in range(0,8)]; perp=[abs(X[0,r,0,0,0,0]) for r in range(8)]
    c=np.minimum(np.arange(N),N-np.arange(N)); G=np.stack(np.meshgrid(c,c,c,c,indexing='ij'),-1).max(-1)
    shell=[abs(X).sum((-1,-2))[G==r].sum() for r in range(8)]
    print('  %-34s |M(r,0,0,0)| r=0..6:'%label,' '.join('%.1e'%v for v in prof[:7]),'\n     sum over |y|_max = r:',' '.join('%.1e'%v for v in shell[:7]),' rate r=2..5: %.2f'%(np.log(shell[2]/shell[5])/3)); return X
print('B. Decay of the isotropic fixed-point action (position space, 16^4)')
Cs=np.vstack([C_avg(Pg[i:i+4096],0,np.ones(4)) for i in range(0,len(Pg),4096)]); Cs[0]=1
decay(Cs,'hard (nested midpoints)')
best=None
for kap in (2,3,4,6,8,12):       # independent noise of variance 1/(kappa b) added to every block link at each step
    # accumulated noise covariance: sum over earlier steps of the averaged white noise
    # white noise 1/kap at level j averaged down j levels: per link variance 4^-j with short correlations; computed exactly
    Nz=np.ones((len(Pg),4))/kap; tot=Nz.copy()
    for j in (1,2,3,4):
        R=2**j; add=np.ones((len(Pg),4))/kap
        F=[];G=[]
        for r in range(4):
            q=(Pg[:,r,None]+2*np.pi*np.arange(R))/R; s=np.sin(q/2); D2=np.where(abs(s)<1e-12,1,(np.sin(R*q/2)/np.where(abs(s)<1e-12,1,R*s))**2); F.append(D2.sum(1)); G.append((D2**2).sum(1))
        for m in range(4):
            pr=R**2/R**4*np.ones(len(Pg))
            for r in range(4): pr=pr*(G[r] if r==m else F[r])
            add[:,m]*=pr
        tot+=add
    decay(Cs+tot,'soft, kappa/b = %g'%kap)
print('  %.0f s'%(time.time()-t0))

def noise(P,a,kap,levels=6):    # accumulated independent noise 1/kap per block link and cycle, seen after k further directions (a)
    N=len(P); tot=np.zeros((N,4))
    for j in range(levels):
        R=[2**j*ai for ai in a]; F=[];G=[]
        if j==0 and max(a)==1: tot+=1/kap; continue
        for r in range(4):
            q=(P[:,r,None]+2*np.pi*np.arange(R[r]))/R[r]; s=np.sin(q/2)
            D2=np.where(abs(s)<1e-12,1,(np.sin(R[r]*q/2)/np.where(abs(s)<1e-12,1,R[r]*s))**2); F.append(D2.sum(1)); G.append((D2**2).sum(1))
        for m in range(4):
            pr=np.full(N,R[m]**2/np.prod([float(v) for v in R])/kap)
            for r in range(4): pr=pr*(G[r] if r==m else F[r])
            tot[:,m]+=pr
    return tot
print('C. Soft version (independent noise 1/(kappa b) after each cycle): gaps of the four sub-steps at the fixed point, and action/Wilson')
for kap in (4,6,8,16):
    out=[]; 
    for k in range(4):
        a=np.array([2]*k+[1]*(4-k)); Mf=lambda p,a=a: action(C_avg(p,0,a)+noise(p,a,kap),p)
        out.append(fluct_gap(Mf,k,grid)[:,0].min())
        if k==0:
            G0=[j for j in range(len(grid)) if abs(grid[j]).max()>0.1]; Mg=Mf(grid); Mw=wilson(grid); lo,hi=9,0
            for i in G0:
                w,U=np.linalg.eigh(Mw[i]); s=w>1e-9*w.max(); B=U[:,s]/np.sqrt(w[s]); r=np.linalg.eigvalsh(B.conj().T@Mg[i]@B); lo=min(lo,r[0]);hi=max(hi,r[-1])
    print('  kappa/b = %2d: gaps'%kap,np.round(out,3),' action/Wilson in [%.3f, %.3f]'%(lo,hi))
print('  %.0f s'%(time.time()-t0))
