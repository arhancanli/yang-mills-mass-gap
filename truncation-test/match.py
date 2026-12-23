"""Couplings of a short list chosen so that its own expectations on the box B2 agree with the exact block theory (Newton).
python -I match.py <workdir> <dir> <F|C> <b> <tag> term[+term] ...   terms joined by + share one coupling.  Writes k_<kind><b>_<tag>.txt"""
import sys,subprocess; sys.dont_write_bytecode=True; sys.path.insert(0,sys.argv[2]); sys.path.insert(0,sys.argv[2]+'/../two-ends/remainder')
from fit import read,jack; import numpy as np, an
W,D,kind,b,tag=sys.argv[1:6]; G=[t.split('+') for t in sys.argv[6:]]; X=read(f'{W}/out/{"X" if kind=="F" else "C"}_{b}.txt'); N=X.names
f=lambda m:np.array([sum(m['O'][N.index(t)] for t in g) for g in G]); o,oe=jack(X,f)
ls={a:float(z) for a,z in (l.split() for l in open(f'{W}/k_{kind}{b}_4.txt'))}
k=np.array([np.mean([ls.get(t,0.) for t in g]) or 1e-4 for g in G]); flat=[t for g in G for t in g]
for it in range(7):
    last=it==6; open(f'{W}/k_{kind}{b}_{tag}.txt','w').write(''.join(f'{t} {k[i]:.8f}\n' for i,g in enumerate(G) for t in g))
    r=subprocess.run(['nice','-n','15',f'{W}/pbox2',f'{W}/terms.tab',f'{W}/k_{kind}{b}_{tag}.txt','4','4','4','4','0','1','1','200','8' if last else '3','50',str(4000+it),'cov'],capture_output=True,text=True).stdout
    open(f'{W}/m.tmp{kind}{b}{tag}','w').write(r); h=an.rd(f'{W}/m.tmp{kind}{b}{tag}'); act=[n for n in N if n in flat]; na=len(act); C=np.zeros((na,na)); C[np.tril_indices(na)]=h['cov']; C=C+np.tril(C,-1).T
    A=np.array([[float(t in g) for t in act] for g in G]); y=A@[h['O'][t][0] for t in act]; ye=np.sqrt(A@[h['O'][t][1]**2 for t in act]); M=A@C@A.T; d=np.linalg.solve(M,o-y)
    if last: break
    k=k+d*min(1,0.6/np.abs(d).max())
print(kind,b,tag,'k',k.round(4),'+-',np.sqrt(np.diag(np.linalg.solve(M,np.diag(oe**2+ye**2))@np.linalg.inv(M).T)).round(4),'mismatch',(y-o).round(5),'+-',np.hypot(oe,ye).round(5))
