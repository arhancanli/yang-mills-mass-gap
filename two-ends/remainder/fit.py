"""Reads output of block.c (modes F, C, H) and fits  log(block density) = sum k_i O_i + R  by least squares on link gradients.
REG: against the exact gradient G (independent halves A, B): residual  <|G - sum k grad O|^2> is unbiased.  SD: k = -M^-1 Lap (Schwinger-Dyson)."""
import numpy as np
class Run: pass
def read(fn):
    r=Run(); r.bins=[]; r.done=False; cur=None; nxt=False
    for ln in open(fn):
        if nxt: r.names=ln.split(); nxt=False; continue
        k=ln.split(' ',1)[0].strip()
        if k=='RUN': r.cmd=ln.split()[1:]
        elif k=='NT': r.n=int(ln.split()[1]); nxt=True
        elif k=='BIN': cur={}; r.bins.append(cur)
        elif k=='RESULT': r.done=True; r.tail=ln.strip()
        elif k in 'MLABqOPX' and cur is not None:
            v=np.array(ln.split()[1:],float)
            if k=='M': m=np.zeros((r.n,r.n)); m[np.tril_indices(r.n)]=v; v=m+np.tril(m,-1).T
            cur[k]=v
    r.bins=[b for b in r.bins if 'X' in b]
    return r
def means(r,skip=None):
    B=[b for i,b in enumerate(r.bins) if i!=skip]; return {k:np.mean([b[k] for b in B],0) for k in B[0]}
def solve(M,d,idx):
    m=M[np.ix_(idx,idx)]; s=1/np.sqrt(np.diag(m)); return s*np.linalg.solve(m*np.outer(s,s)+1e-12*np.eye(len(idx)),s*d[idx])
def reg(m,idx):
    k=solve(m['M'],(m['A']+m['B'])/2,idx); q=m['q'][0]; return k,q-k@(m['A']+m['B'])[idx]+k@m['M'][np.ix_(idx,idx)]@k
def sd(m,idx): return solve(m['M'],-m['L'],idx)
def res_of(m,idx,k): return m['q'][0]-k@(m['A']+m['B'])[idx]+k@m['M'][np.ix_(idx,idx)]@k
def jack(r,f):
    n=len(r.bins); x=np.array([f(means(r,i)) for i in range(n)]); return f(means(r)),np.sqrt((n-1)*np.mean((x-x.mean(0))**2,0))
def greedy(m,start,cand,nmax,forced=()):
    idx=list(start); path=[]
    while len(idx)<nmax:
        best=min((reg(m,idx+[c])[1],c) for c in cand if c not in idx); idx.append(best[1]); path.append((best[1],best[0]))
        if len(idx)==len(set(cand)|set(start)): break
    return idx,path
