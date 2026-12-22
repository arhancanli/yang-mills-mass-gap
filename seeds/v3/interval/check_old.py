# The 21 refereed cells of (0, 0.85] evaluated again by the second program of version 2 (../../v2/check2.py, own list check included).
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..', '..', 'v2')); sys.argv = ['x']; import check2 as K
c = K.cells('cover2.log')
try: w = K.cover(c, '0.85', '0.0445', False)
except (ValueError, AssertionError) as e: print('REJECTED: old cells,', e); sys.exit(1)
print('RESULT old cells, second program of version 2: %d cells, every b in (0, 0.85], P(2;b) <= %.7f < 0.0445' % (len(c), float(w.b)+5e-8))
