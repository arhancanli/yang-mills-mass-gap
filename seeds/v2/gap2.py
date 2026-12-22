# gap on all periodic slices with sides >= 4 from P(2;b) <= e (Theorem 1 of ../SEEDS.md, iteration of ../threshold.py)
import os, sys; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from threshold import run
from flint import arb
for e in ('0.0217', '0.0444', '0.0445', '0.0446'):
    ok, g = run(arb(e), 2); print('P(2;b) <=', e, ':', 'gap >= '+g.lower().str(4, radius=False) if ok else 'rejected')
