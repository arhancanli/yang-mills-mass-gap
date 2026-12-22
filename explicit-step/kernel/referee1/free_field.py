#!/usr/bin/env python3
"""Referee 1, own program. Free theory of the nested midpoint step, by exact recursion in momentum space.
S'' = sum_p |F_p|^2 (one colour). One sub-step in direction e: pair (x,x+e), A_e(x)=0, A_e(x+e)=V_e, A_m(x)=V_m+u_m, A_m(x+e)=V_m-u_m.
The new action is the Schur complement; the gap is the smallest eigenvalue of the u-u block."""
import numpy as np, time
t0=time.time(); rng=np.random.default_rng(5); pi=np.pi
def wilson(p,w=None):
    f=np.exp(1j*p)-1; S=np.zeros(p.shape[:-1]+(4,4),complex)
    for m in range(4):
        for n in range(m+1,4):
            v=np.zeros(p.shape[:-1]+(4,),complex); v[...,n]=f[...,m]; v[...,m]=-f[...,n]
            S+=(1 if w is None else w[m][n])*np.einsum('...i,...j->...ij',v.conj(),v)
    return S
def split(k,P,e,base):
    """fine action on the pair, in the variables (V_0..V_3,u_m m!=e); block momentum P"""
    p0=P.copy(); p0[...,e]=P[...,e]/2; p1=p0.copy(); p1[...,e]+=pi
    S0=action(k,p0,base); S1=action(k,p1,base); c=np.exp(1j*p0[...,e])[...,None,None]
    # A(x)=a0+a1, A(x+e)=c(a0-a1);  form = (1/2) A^+ M diag(S0,S1) M^+ A
    H=np.zeros(P.shape[:-1]+(8,8),complex)
    H[...,:4,:4]=(S0+S1)/2; H[...,4:,4:]=(S0+S1)/2
    H[...,4:,:4]=c*(S0-S1)/2; H[...,:4,4:]=np.conj(c)*(S0-S1)/2
    T=np.zeros((8,7)); ms=[m for m in range(4) if m!=e]
    T[4+e,e]=1
    for i,m in enumerate(ms): T[m,m]=1; T[4+m,m]=1; T[m,4+i]=1; T[4+m,4+i]=-1
    return np.einsum('ai,...ab,bj->...ij',T,H,T)
def action(k,P,base=wilson):
    if k==0: return base(P)
    H=split(k-1,P,(k-1)%4,base); A=H[...,:4,:4]; B=H[...,:4,4:]; D=H[...,4:,4:]
    return A-B@np.linalg.solve(D,np.conj(np.swapaxes(B,-1,-2)))
def weights(k):
    a=[1.]*4
    for j in range(k%4): a[j]=2.
    return [[np.prod(a)/(a[m]*a[n])**2 if m!=n else 0 for n in range(4)] for m in range(4)]
G=np.array(np.meshgrid(*[[0.03,pi/2,pi]]*4,indexing='ij')).reshape(4,-1).T
ok=True
print('1 gap of the fluctuation form in sub-step k+1 (min over 81 grid and random momenta); bound 4,2,4,8')
for k in range(12):
    P=np.concatenate([G,rng.uniform(-pi,pi,(60 if k>8 else 400,4)),np.array([[0,0,0,0.]])+1e-3]); e=k%4
    D=split(k,P,e,wilson)[...,4:,4:]; g=np.linalg.eigvalsh(D)[...,0]; i=g.argmin()
    low=[4,2,4,8][e]; good=g[i]>=low-1e-9; ok&=good
    # S_k >= W_a
    d=np.linalg.eigvalsh(action(k,P)-wilson(P,weights(k)))[...,0].min(); ok&=d>-1e-8
    print('  after %2d sub-steps, direction %d: gap %.4f (bound %d) at P=%s ; min eig(S_k - W_a) = %.1e %s'%(k,e+1,g[i],low,np.round(P[i],2),d,'ok' if good else 'VIOLATED'))
# planted: weighted form with a wrong weight must fail
wr=weights(1); wr=[[1.1*x for x in r] for r in wr]; d=np.linalg.eigvalsh(action(1,P)-wilson(P,wr))[...,0].min()
print('  planted S_1 >= 1.1 W_a:', 'refused' if d<-1e-3 else 'NOT REFUSED'); ok&=d<-1e-3
D=split(0,P,0,wilson)[...,4:,4:]; g=np.linalg.eigvalsh(D)[...,0].min(); print('  planted gap 4.2 at the first sub-step:','refused' if g<4.2 else 'NOT REFUSED'); ok&=g<4.2
print('2 ratio action / Wilson form on physical directions after n complete steps (min, max over momenta)')
for n in (1,2,3):
    P=np.concatenate([G,rng.uniform(-pi,pi,(150,4))]); S=action(4*n,P); W=wilson(P); lo=9e9; hi=0
    for s,w in zip(S,W):
        ev,U=np.linalg.eigh(w); U=U[:,ev>1e-6*ev.max()]; ev=ev[ev>1e-6*ev.max()]
        r=np.linalg.eigvalsh((U/np.sqrt(ev)).conj().T@s@(U/np.sqrt(ev))); lo=min(lo,r[0]); hi=max(hi,r[-1])
    print('  n=%d: %.3f .. %.3f'%(n,lo,hi))
print('3 variance of one block plaquette, one colour, times b, by the surface formula on a periodic box of 2^n x %d'%6)
def var(n,avg,B=6):
    R=2**n; L=B*R; q=2*pi*np.arange(L)/L; h=4*np.sin(q/2)**2
    with np.errstate(all='ignore'): D=np.where(h>1e-14,(np.sin(R*q/2)/np.where(h>1e-14,np.sin(q/2),1))**2,R*R)
    A=D/R**2 if avg else np.ones(L)
    x12=(D*A)[:,None]*(D*A)[None,:]; s12=(h[:,None]+h[None,:]); tot=0.
    v,c=np.unique(np.round(s12,14).ravel(),return_inverse=True); wt=np.bincount(c,(x12*s12).ravel())
    y=(h[:,None]+h[None,:]).ravel(); a34=(A[:,None]*A[None,:]).ravel()
    keep=a34>0
    v2,c2=np.unique(np.round(y,14),return_inverse=True); w2=np.bincount(c2,a34)
    for i in range(0,len(v),400):
        den=v[i:i+400,None]+v2[None,:]; tot+=(wt[i:i+400,None]*w2[None,:]/np.where(den>1e-12,den,np.inf)).sum()
    return tot/L**4
m=[var(n,True) for n in range(5)]; d=[var(n,False) for n in range(6)]
print('  midpoints : '+' '.join('%.4f'%x for x in m)+'   (claimed 0.156 after three steps, always <= 0.5)')
print('  decimation: '+' '.join('%.4f'%x for x in d)); print('  decimation, growth per step: '+' '.join('%.3f'%(d[i+1]/d[i]) for i in range(5)))
print('RESULT','OK' if ok else 'NOT OK','%.0f s'%(time.time()-t0))
