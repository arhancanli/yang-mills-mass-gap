#!/usr/bin/env python3
"""Candidates in the free theory (Wilson start, one colour). 1: growth of the plaquette variance when a step is repeated.
2: one-shot gap of the fluctuation form given the block field, orthogonal to the gauge directions.  Floating point (CHECKED)."""
import numpy as np, itertools, time
t0=time.time(); np.set_printoptions(precision=4,suppress=True,linewidth=150)
# ---- 1. recursion C'(P) = 2^-4 sum_alias |s(p)|^2 |weight_m(p)|^2 C(p), C diagonal in Feynman gauge
def grids(N): 
    ax=2*np.pi*(np.arange(N)+0.5)/N; return np.meshgrid(ax,ax,ax,ax,indexing='ij',sparse=True)   # half-integer momenta: no zero mode
def run(kind,par,J=3,Nf=8):
    N=Nf*2**J; p=grids(N); ph=[4*np.sin(q/2)**2 for q in p]; p2=sum(ph); C=[1/p2]*4 ; out=[]
    for j in range(J+1):
        p=grids(N); ph=[4*np.sin(q/2)**2 for q in p]
        F=ph[0]*C[1]+ph[1]*C[0]; out.append(float(np.mean(F)))
        if j==J: break
        p2=sum(ph)
        if kind=='smear': s2=(1-par/6*p2)**2
        elif kind=='flow': s2=np.exp(-2*par*p2)
        elif kind=='avg': s2=1.
        else: s2=1.
        new=[]
        for m in range(4):
            w=s2*4*np.cos(p[m]/2)**2
            if kind=='avg':
                for r in range(4): w=w*np.cos(p[r]/2)**2
            D=w*C[m]/16
            h=N//2; D=D.reshape(2,h,2,h,2,h,2,h).sum(axis=(0,2,4,6)); new.append(D)
        # momenta: p=(P+2 pi e)/2; with half-integer grids P = 2p mod 2pi is again the half-integer grid only for shifted indices
        C=new; N//=2
        out_grid='ok'
    return out
def runx(kind,par,J=4,Nf=6):   # exact alias handling on the grid P=2pi(n+1/2)/N -> p=(P+2pi e)/2 : recursive function evaluation
    def C(P,j):                # P: tuple of broadcast arrays
        if j==0:
            p2=sum(4*np.sin(q/2)**2 for q in P); return [1/p2]*4
        tot=[0,0,0,0]
        for e in itertools.product((0,1),repeat=4):
            p=[(P[r]+2*np.pi*e[r])/2 for r in range(4)]; p2=sum(4*np.sin(q/2)**2 for q in p); c=C(p,j-1)
            s2=(1-par/6*p2)**2 if kind=='smear' else np.exp(-2*par*p2) if kind=='flow' else 1.
            if kind=='avg':
                for r in range(4): s2=s2*np.cos(p[r]/2)**2
            for m in range(4): tot[m]=tot[m]+s2*4*np.cos(p[m]/2)**2*c[m]/16
        return tot
    out=[]
    ax=2*np.pi*(np.arange(Nf)+0.5)/Nf; P=np.meshgrid(ax,ax,ax,ax,indexing='ij')
    for j in range(J+1):
        if j>3: break
        c=C(P,j); out.append(float(np.mean(4*np.sin(P[0]/2)**2*c[1]+4*np.sin(P[1]/2)**2*c[0])))
    return out
print('1. plaquette variance (per colour, times b) after 0,1,2,3 steps of factor 2; last ratio')
for lab,k,par in [('thin-line decimation','dec',0),('block average / nested midpoints','avg',0),('smearing 0.3 + decimation','smear',.3),('smearing 0.6 + decimation','smear',.6),('smearing 0.75 + decimation','smear',.75),('smearing 0.9 + decimation','smear',.9),('flow time 0.1 + decimation','flow',.1),('flow time 0.2 + decimation','flow',.2),('flow time 0.5 + decimation','flow',.5)]:
    v=runx(k,par); print('  %-34s'%lab,' '.join('%.4f'%z for z in v),'  ratio %.3f'%(v[-1]/v[-2]))
print('  %.0f s'%(time.time()-t0),flush=True)
# ---- 2. one-shot gaps, 2^4 sites per block, momentum K of the coarse lattice
E=list(itertools.product((0,1),repeat=4)); idx={e:i for i,e in enumerate(E)}
def build(K):
    n=64; ph=lambda y: np.exp(1j*np.dot(K,y))
    def site(xc): e=tuple(c%2 for c in xc); y=[c//2 for c in xc]; return idx[e],ph(y)
    L=lambda s,m: 4*s+m
    d=np.zeros((64,16),complex)
    for e in E:
        for m in range(4):
            xp=list(e); xp[m]+=1; j,f=site(xp); d[L(idx[e],m),idx[e]]-=1; d[L(idx[e],m),j]+=f
    rows=[]
    for e in E:
        for m in range(4):
            for q in range(m+1,4):
                r=np.zeros(64,complex); r[L(idx[e],m)]+=1; r[L(idx[e],q)]-=1
                xp=list(e); xp[m]+=1; j,f=site(xp); r[L(j,q)]+=f
                xp=list(e); xp[q]+=1; j,f=site(xp); r[L(j,m)]-=f; rows.append(r)
    F=np.array(rows); M=F.conj().T@F
    def line(x0,m):          # two links from x0 in direction m
        r=np.zeros(64,complex)
        for k in (0,1):
            xp=list(x0); xp[m]+=k; j,f=site(xp); r[L(j,m)]+=f
        return r
    def contour(e):          # from 0 to e, directions in the order 0,1,2,3
        r=np.zeros(64,complex); x=[0,0,0,0]
        for m in range(4):
            if e[m]: r[L(idx[tuple(x)],m)]+=1; x[m]+=1
        return r
    dec=np.array([line((0,0,0,0),m) for m in range(4)])
    G=np.array([contour(e) for e in E])
    avg=[]
    for m in range(4):
        r=np.zeros(64,complex)
        for i,e in enumerate(E): r+= (G[i]+line(e,m)-np.exp(1j*K[m])*G[i])/16
        avg.append(r)
    # flow / smearing operators act on the transverse part as a function of M: A -> f(M) A
    w,U=np.linalg.eigh(M)
    fl=lambda t: dec@(U*np.exp(-t*w))@U.conj().T
    sm=lambda a: dec@(np.eye(64)-a/6*M)
    return M,d,dec,np.array(avg),fl,sm
def null(A):
    u,s,vh=np.linalg.svd(A); r=(s>1e-9*s.max()).sum(); return vh[r:].conj().T
def gap(M,Q,d0,soft=None):
    if soft is None: B=null(np.vstack([Q,d0.conj().T])); return np.linalg.eigvalsh(B.conj().T@M@B)[0]
    B=null(d0.conj().T); H=M+soft*Q.conj().T@Q; return np.linalg.eigvalsh(B.conj().T@H@B)[0]
Ks=[np.array(k)*np.pi/2 for k in itertools.product((0,1,2),repeat=4)]+list(np.random.default_rng(2).uniform(-np.pi,np.pi,(60,4)))
res={}
for K in Ks:
    M,d,dec,avg,fl,sm=build(K+1e-7); d0=d[:,1:]     # gauge functions that vanish at the coarse sites
    c={'decimation (hard)':gap(M,dec,d0),'block average, 16 paths (hard)':gap(M,avg,d0)}
    for k in (1,2,4,8,16): c['block average, kernel kappa/b = %d'%k]=gap(M,avg,d0,k)
    for k in (1,4,16): c['decimation, kernel kappa/b = %d'%k]=gap(M,dec,d0,k)
    for a in (.6,.75): c['smearing %.2f + decimation (hard)'%a]=gap(M,sm(a),d0)
    for t in (.1,.2,.5): c['flow time %.1f + decimation (hard)'%t]=gap(M,fl(t),d0)
    for k,v in c.items(): res[k]=min(res.get(k,99),v)
print('2. one-shot gap of the fluctuation form, minimum over %d momenta (units b, fine-link metric)'%len(Ks))
for k,v in res.items(): print('  %-40s %.4f'%(k,v))
print('  nested midpoints, four stages, same metric (xi moves two links): 2, 1, 2, 4 at the first step, 3, 1.5, 3, 6 at the fixed point')
print('  %.0f s'%(time.time()-t0))
