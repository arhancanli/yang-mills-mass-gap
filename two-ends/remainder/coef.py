"""Least-squares coefficients of the greedy lists with 2, 4, 8, 16 terms, written for mode H.   python -I coef.py <dir> <run file> <tag>"""
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); sys.dont_write_bytecode=True
from fit import *
W=sys.argv.pop(1).rstrip('/')+'/'
f,tag=sys.argv[1:3]; r=read(W+f); m=means(r); N=r.names; p=[N.index('plaq^1:-'),N.index('plaq^1:a')]; idx,_=greedy(m,p,range(r.n),17)
for n in (2,4,8,16):
    k=reg(m,idx[:n])[0]; open(W+f'k_{tag}_{n}.txt','w').write(''.join('%s %.8f\n'%(N[i],x) for i,x in zip(idx[:n],k)))
    print(tag,n,'phi %.4f'%np.sqrt(reg(m,idx[:n])[1]/m['q'][0]),' '.join('%s=%.3f'%(N[i],x) for i,x in zip(idx[:n],k)))
