import sys; sys.path.insert(0,'./coarse-mc')
from analyse import *
import analyse
np.linalg.eigvals = lambda M: np.zeros(1)      # eigenvalue lists are not needed here
D=load(sorted(glob.glob(sys.argv[1]))); print('outer',len(D['H']),'inner',D['nin'],flush=True); st=standard(D)
for k in ('every site, contractible: plaquettes','every site, contractible: all operators','every site, winding: all levels','block 2, contractible: averages and block links','block 2, winding: averages and block links','block 4, contractible: averages, all levels','block 4, winding: averages, all levels','every site, contractible: all + bent loops','every site, winding: all levels + detours'):
    t,e,_=trace(D,*st[k],nb=9); print('%-52s T %.5f +- %.5f'%(k,t,e),flush=True)
