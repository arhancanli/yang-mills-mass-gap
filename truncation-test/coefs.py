"""Coefficients of the lists from block.c runs (two-ends/remainder), least squares on the force.
F_b.out: one hard sub-step, exact force (REG).  C_b.out: complete hard step, Schwinger-Dyson (SD), which is the same least squares problem.
python -I coefs.py <workdir> <dir of this file>    writes k_<F|C><b>_<n>.txt and jk_*.npy (jackknife copies)"""
import sys,os,numpy as np; W,D=sys.argv[1:3]; sys.dont_write_bytecode=True; sys.path.insert(0,D+'/../two-ends/remainder')
from fit import *
def fit(m,idx,kind): return reg(m,idx)[0] if kind=='F' else sd(m,idx)
def merged1(m,kind,p):            # one coupling for all plaquettes
    M=m['M'][np.ix_(p,p)].sum(); d=((m['A']+m['B'])/2 if kind=='F' else -m['L'])[p].sum(); return d/M
def expl(m,idx,kind):
    d=((m['A']+m['B'])/2 if kind=='F' else -m['L'])[idx]; return d@fit(m,idx,kind)
for kind in 'FC':
  for b in ('2.1','2.3','2.5'):
    fn=f'{W}/out/{kind}_{b}.txt'
    if not os.path.exists(fn): continue
    r=read(fn); N=r.names; m=means(r); nb=len(r.bins); p=[N.index('plaq^1:-'),N.index('plaq^1:a')]
    idx=list(p)
    while len(idx)<16: idx.append(max((expl(m,idx+[c],kind),c) for c in range(r.n) if c not in idx)[1])
    full=expl(m,list(range(r.n)),kind); q=m['q'][0] if kind=='F' else full
    o,oe=jack(r,lambda m:m['O']); print(f'== {kind} b={b} bins {nb}  force^2 {q:.2f} seen by 43 {full:.2f};  block plaquettes M {o[p[0]]/3:.5f}({oe[p[0]]/3:.5f}) E {o[p[1]]/3:.5f}({oe[p[1]]/3:.5f})  L2sp {jack(r,lambda m:m["P"][1:].mean())}')
    np.save(f'{W}/ox_{kind}{b}.npy',np.array([o,oe]))
    for n in (1,2,4,8,16,43):
        if n==1: k=np.array([merged1(m,kind,p)]*2); J=np.array([[merged1(means(r,i),kind,p)]*2 for i in range(nb)]); ix=p; ex=k[0]*(((m['A']+m['B'])/2 if kind=='F' else -m['L'])[p].sum())
        else:
            ix=idx[:n] if n<43 else list(range(43)); k=fit(m,ix,kind); J=np.array([fit(means(r,i),ix,kind) for i in range(nb)]); ex=expl(m,ix,kind)
        e=np.sqrt((nb-1)*J.var(0)); o_=np.argsort(ix); ix_=[ix[i] for i in o_]
        open(f'{W}/k_{kind}{b}_{n}.txt','w').write(''.join('%s %.8f\n'%(N[i],k[j]) for i,j in zip(ix_,o_))); np.save(f'{W}/jk_{kind}{b}_{n}.npy',J[:,o_])
        print(f' n={n:2d} phi={np.sqrt(max(0,1-ex/q)):.4f} ',' '.join('%s=%.3f(%.3f)'%(N[i],a,c) for i,a,c in list(zip(ix,k,e))[:8]))
