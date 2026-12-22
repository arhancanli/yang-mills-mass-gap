#!/usr/bin/env python3
"""Changing the order of the directions from step to step, for a class that forgets the irrelevant terms (KERNEL.md, oneloop.log: shift by plane
depends on the positions of its two directions in the order).  Smallest list of orders after which all six planes have the same sum."""
import itertools
val={(0,1):-1.0029,(0,2):-1.0577,(0,3):-1.0577,(1,2):-.9749,(1,3):-.9749,(2,3):-.9062}; six=sorted(val)
P=list(itertools.permutations(range(4))); T=[[val[tuple(sorted((p.index(a),p.index(b))))] for a,b in six] for p in P]
def spread(c): s=[sum(T[i][k] for i in c) for k in range(6)]; return max(s)-min(s)
for n in range(1,7):
    best=min(itertools.combinations(range(24),n),key=spread) if n>1 else (0,); print('%d orders: smallest spread of the sum %.4f'%(n,spread(best)),[P[i] for i in best])
print('one fixed order: %.4f per step, so %.1f after 100 steps'%(spread((0,)),100*spread((0,))))
A4=[i for i,p in enumerate(P) if sum(p[a]>p[b] for a in range(4) for b in range(a+1,4))%2==0]; print('the 12 even orders: spread of the sum %.1e, mean per step %.4f'%(spread(A4),sum(T[i][0] for i in A4)/12))
