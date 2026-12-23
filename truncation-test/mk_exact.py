"""Job list for the exact side: Wilson action on the FINE boxes.  python -I mk_exact.py <workdir> <dir> > jobfile"""
import sys; sys.dont_write_bytecode=True; sys.path.insert(0,sys.argv[2])
from an import nodes
W=sys.argv[1]; x,_=nodes(5); J=[]; seed=[1000]
def coef(b): open(f'{W}/w{b}.txt','w').write(f'plaq^1:- {b}\nplaq^1:a {b}\n'); return f'w{b}.txt'
def side(tag,box,td,b,sec):
    for s in (0,1): seed[0]+=1; J.append(f'{tag}_{b}_s{s} pbox terms.tab {coef(b)} {box} {td} {s} 1 400 {sec} 50 {seed[0]}')
def gl(tag,box,td,b,sec):
    for i,s in enumerate(x): seed[0]+=1; J.append(f'{tag}_{b}_g{i} pbox terms.tab {coef(b)} {box} {td} {s:.10f} 1 400 {sec} 50 {seed[0]}')
for b in (1.8,1.85): side('VW2','4 4 4 4',0,b,15)
for b in (2.1,2.3,2.5): gl('I','8 4 4 4',0,b,12)          # one sub-step, time = blocked direction: boxes 4x4^3 and 8x4^3
for b in (1.9,2.0,2.1,2.2,2.3,2.4,2.5,2.6): side('I','8 4 4 4',0,b,20)
for b in (2.1,2.3,2.5): gl('II','8 4 4 4',1,b,12)         # time = unblocked direction: boxes 2x8x4x4 and 4x8x4x4
for b in (1.7,1.8,1.9,2.0,2.1,2.2,2.3,2.4,2.5): side('II','8 4 4 4',1,b,15)
for b in (2.3,2.2,2.25,2.15,2.1,2.35,2.4,2.45,2.5,2.0,2.55): side('C','8 8 8 8',0,b,40)   # complete step: 4x8^3 and 8^4
print('\n'.join(J))
