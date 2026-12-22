"""Coefficients of a short list chosen so that the listed expectations agree with the exact block measure (Newton, 3 rounds), then a longer run.
python -I matched.py <dir> <h23|n23> <n> <0|8>"""
import sys,os,subprocess; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); sys.dont_write_bytecode=True
from fit import *
W=sys.argv.pop(1).rstrip('/')+'/'
t,n,kr=sys.argv[1],int(sys.argv[2]),sys.argv[3]; X=read(W+f'X_2.3_{kr}.out'); N=X.names; ox,_=jack(X,lambda m:m['O'])
K={a:float(b) for a,b in (l.split() for l in open(W+f'k_{t}_{n}.txt'))}; idx=sorted(N.index(a) for a in K); k=np.array([K[N[i]] for i in idx]); V=256
for it,nt in enumerate((400,500,600,1400)):
    fn=W+f'm_{t}_{n}_{it}'; open(fn+'.txt','w').write(''.join('%s %.8f\n'%(N[i],x) for i,x in zip(idx,k)))
    subprocess.run([W+'block','H',W+'terms.tab','4','4','4','4',fn+'.txt','100' if it<3 else '150',str(nt),'9','0.07','20',str(77+it)],stdout=open(fn+'.out','w'),cwd=W)
    T=np.array([l.split()[1:] for l in open(fn+'.out') if l.startswith('T ')],float)[:,1:]
    if it==3: break
    C=np.cov(T.T)*V+1e-6*np.eye(len(idx)); d=np.linalg.solve(C,ox[idx]-T.mean(0)); s=min(1,0.5/np.abs(d).max()*max(1,np.abs(k).max()*0.5)); k=k+s*d
print('MLE',t,n,' '.join('%s=%.3f'%(N[i],x) for i,x in zip(idx,k)),'mismatch O',(T.mean(0)-ox[idx]).round(4))
