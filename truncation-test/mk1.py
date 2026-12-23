import sys; sys.path.insert(0,sys.argv[1])
from an import nodes
x,_=nodes(5); J=[]
for t,c in (('d1','d1.txt'),('d2','d2.txt')):
    for i,s in enumerate(x): J.append(f'V2d{t}_g{i} pbox 2d.tab {c} 4 4 1 1 0 {s:.10f} 1 100 6 50 {100+i}')
for b in (1.75,1.9):
    open(f'{sys.argv[2]}/w{b}.txt','w').write(f'plaq^1:- {b}\nplaq^1:a {b}\n')
    for i,s in enumerate(x): J.append(f'VW2_{b}_g{i} pbox terms.tab w{b}.txt 4 4 4 4 0 {s:.10f} 1 300 10 50 {110+i}')
    for s in (0,1): J.append(f'VW2_{b}_s{s} pbox terms.tab w{b}.txt 4 4 4 4 0 {s} 1 300 15 50 {120+s}')
for b in (2.1,2.3,2.5): J+= [f'F_{b} block F terms.tab 8 8 8 8 {b} 0 200 40 5 40 10 20 {int(b*1000)+1}',f'C_{b} block C terms.tab 8 8 8 8 {b} 0 100 1500 3 4 0 20 {int(b*1000)+7}']
open(sys.argv[2]+'/j1.txt','w').write('\n'.join(J)+'\n')
