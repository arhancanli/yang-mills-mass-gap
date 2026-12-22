# Referee: the cells of cover2_080.log (P <= 0.02157 on (0, 0.8]) in both programs, as they stand and with own bounds for deformed strings and staircases.
import sys, os, re
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..')); sys.path.insert(0, HERE)
import cert2 as c, check2 as c2
from flint import arb as A
from mpmath import iv
s = open(os.path.join(HERE, 'series_gap.py')).read(); g = {'__file__': os.path.join(HERE, 'series_gap.py'), '__name__': 'x'}; exec(s[:s.index("def P(b)")], g); TL, ns = g['TL'], g['ns']; ns['TT'] = TL; up2 = ns['upper']
src2 = open(os.path.join(HERE, '..', 'check2.py')).read(); bb = src2[src2.index('def upper('):src2.index('@lru_cache(None)\ndef ising')]
bc = bb.replace("sq(16*u**4*w['LL'])+32*u**10*g['LL']", "sq(16*u**4*TW)+32*u**10*TG*pre").replace("w['DD']+w['LL']))+16*u**10*(g['cr']+g['DD']+g['LL'])", "w['DD']+TW))+16*u**10*(g['cr']+g['DD']+TG*pre)"); assert bc.count('TW') == 2
cells = [re.findall(r'[\d.]+', l)[:2] for l in open(os.path.join(HERE, '..', 'cover2_080.log')) if l.startswith('[')]; m = [0]*4; prev = '0.0000'; n = [0, 0]
for l, h in cells:
    assert l == prev; prev = h; a, b = A(l), A(h); lo = c.cubes(a) if float(l) else A(0); p1 = 2*c.upper(b)-lo; p2 = 2*up2(b)-lo
    n2 = dict(vars(c2)); n2['TW'] = iv.mpf(c.hi(TL(c.Corr(b))).str(12, radius=False))+iv.mpf('1e-9'); n2['TG'] = iv.mpf(c.hi(TL(c.Corr(2*b))).str(12, radius=False))+iv.mpf('1e-9'); exec(bc, n2)
    lo2 = c2.lower(iv.mpf(l)) if float(l) else 0; q1 = 2*c2.upper(iv.mpf(h))-lo2; q2 = 2*n2['upper'](iv.mpf(h))-lo2; v = [float(p1.upper()), float(p2.upper()), float(iv.mpf(q1).b), float(iv.mpf(q2).b)]; m = [max(x, y) for x, y in zip(m, v)]; n[0] += v[2] > .0217; n[1] += v[3] > .0217
assert prev == '0.8000'; print('%d cells up to 0.8, largest value: first program %.7f, with own bounds %.7f; second program %.7f, with own bounds %.7f; cells of the second program above 0.0217: %d, %d' % (len(cells), *m, *n))
for e in ('0.0218', '0.0219', '0.022'): print('gap for P <= %s:' % e, end=' '); from threshold import run; k, x = run(A(e), 2); print(x.lower().str(5, radius=False) if k else 'rejected')
print('RESULT cells080: done')
