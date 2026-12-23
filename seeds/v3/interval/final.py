# The certificate: P(2;b) < threshold on every cell of a list; the list is checked for gaps and joined to the refereed cells of (0, 0.85] of ../../v2.
# usage: final.py A dir thr node ...    cert3.py and boxes3.py (balls) with the sums of islice.py, iboxes.py: files sums_, corr_, z442_
#        final.py B dir thr node ...    verify3.py (mpmath intervals) with the sums of second.py, second_rings.py: files second_, s2/corr_, s2/z442_
#        final.py B1 dir thr node ...   verify3.py with the sums of islice.py, iboxes.py
#        last argument "gap": the cell in the middle of the list is left out (must be rejected)
import sys, os, json, re
from fractions import Fraction as Q
HERE = os.path.dirname(os.path.abspath(__file__)); V3 = os.path.join(HERE, '..'); V2 = os.path.join(HERE, '..', '..', 'v2'); sys.path.insert(0, V3); sys.path.insert(0, V2); two = lambda b: ('%.6f' % (2*float(b))).rstrip('0').replace('.', '.0' if 2*float(b) == int(2*float(b)) else '.')
def reject(m): print('REJECTED:', m, flush=True); sys.exit(1)
def chain(cells, h, start, end):
    """cells = integers (i, j), meaning [i/h, j/h]; they must follow each other without a gap from start to end (exact decimals)"""
    x = Q(start)*h
    for i, j in cells:
        if i != x or j <= i: reject('cells: gap at b = %.6f' % float(x/h))
        x = Q(j)
    if x != Q(end)*h: reject('cells end at %s, not at %s' % (x/h, end))
def old_range():
    c = [(round(float(a)*10000), round(float(b)*10000), float(p)) for a, b, p in re.findall(r'^\[([\d.]+), ([\d.]+)\] P <= ([\d.]+)', open(os.path.join(V2, 'cover2.log')).read(), re.M)]; chain([x[:2] for x in c], 10000, '0', '0.85')
    if not max(x[2] for x in c) < .0445: reject('old cells')
    return len(c)
def make(nodes, h, gap):
    out = [(i, i+1) for i in range(round(float(nodes[0])*h), round(float(nodes[-1])*h))]
    if gap: del out[len(out)//2]
    chain(out, h, '0.85', nodes[-1]); return out
def between(nodes, j, h): k = next(k for k in range(len(nodes)-1) if round(float(nodes[k+1])*h) >= j); return nodes[k:k+2]
def runA(d, thr, nodes, gap):
    _a = sys.argv; sys.argv = ['x']; import cert3 as T, boxes3 as B; sys.argv = _a; A, U, hi = T.A, T.U, T.hi; h = 20000; cells = make(nodes, h, gap); zt = B.z442_table(d); lc = lambda x: U(x)[1].log(); N = {}; worst = {}
    for b in nodes: N[b] = hi(T.upper(d, b, False, T.corr_file(d, b))); print('  b = %s: log Z(2,4,4,4) <= %.7f, P <= %s' % (b, T.fl(N[b]), hi(2*N[b]-B.low(A(b), 4, zt)).str(6, radius=False)), flush=True)
    for i, j in cells:
        x = A(i)/h; b1, b2 = between(nodes, j, h); x1, x2 = A(b1), A(b2); f1, f2 = N[b1]+768*lc(x1), N[b2]+768*lc(x2); s = (f2-f1)/(x2-x1); p = hi(2*((f1*(x2-x)+f2*(x-x1))/(x2-x1)-768*lc(x)+T.cert2.pos(s-768*U(x)[0][1])/h)-B.low(x, 4, zt))
        if not p < A(thr): reject('cell [%d, %d]/%d: P <= %s is not below %s' % (i, j, h, p.str(6, radius=False), thr))
        worst[b1, b2] = max(worst.get((b1, b2), 0.), float(p.upper()))
    return cells, h, worst
def runB(d, thr, nodes, gap, own):
    src = open(os.path.join(V3, 'verify3.py')).read(); assert src.rstrip().endswith('\nmain()'); G = {'__name__': 'verify3', '__file__': os.path.join(V3, 'verify3.py')}; exec(compile(src.rstrip()[:-len('main()')], 'verify3.py', 'exec'), G); iv, I, c1, K = G['iv'], G['I'], G['c1'], G['K']; h = 10000; cells = make(nodes, h, gap); n1, dc = ('second_', d+'/s2') if own else ('sums_', d); F = {}; T = iv.mpf(thr)
    zs = sorted((float(j['b']), j['b'], j['val']+j['err']) for j in (json.load(open(os.path.join(dc, f))) for f in os.listdir(dc) if f.startswith('z442_'))); z = lambda y: next((G['ball'](v, 0) for t, s, v in zs if iv.mpf(s).a >= y.b), I(100)); lc = lambda x: iv.log(c1.ser(x)[1]); worst = {}
    for b in nodes:
        R, R2 = (json.load(open('%s/%s%s.json' % (d, n1, t))) for t in (b, two(b))); x = iv.mpf(b); F[b] = G['upper'](R, R2, x, json.load(open('%s/corr_%s.json' % (dc, b)))['R1']); print('  b = %s: log Z(2,4,4,4) <= %s, P <= %s' % (b, iv.nstr(iv.mpf(F[b].b).b, 8), iv.nstr((2*F[b]-G['shifted'](x, z)).b, 6)), flush=True)
    for i, j in cells:
        x = I(i)/h; b1, b2 = between(nodes, j, h); x1, x2 = iv.mpf(b1), iv.mpf(b2); f1, f2 = F[b1]+768*lc(x1), F[b2]+768*lc(x2); s = (f2-f1)/(x2-x1); p = 2*(f1+s*(x-x1)-768*lc(x)+K.nn(s-768*c1.ser(x)[0][1])/h)-G['shifted'](x, z)
        if not p.b < T.a: reject('cell [%d, %d]/%d: P <= %s is not below %s' % (i, j, h, iv.nstr(p.b, 6), thr))
        worst[b1, b2] = max(worst.get((b1, b2), 0.), float(p.b))
    return cells, h, worst
if __name__ == '__main__':
    kind, d, thr = sys.argv[1:4]; nodes = [a for a in sys.argv[4:] if a != 'gap']; gap = 'gap' in sys.argv; n0 = old_range()
    try: cells, h, w = runA(d, thr, nodes, gap) if kind == 'A' else runB(d, thr, nodes, gap, kind == 'B')
    except AssertionError as e: reject('data refused: %s' % (str(e) or 'assertion of cert3.py, line %d' % e.__traceback__.tb_next.tb_next.tb_next.tb_lineno if e.__traceback__.tb_next and e.__traceback__.tb_next.tb_next and e.__traceback__.tb_next.tb_next.tb_next else 'assertion'))
    for k, v in w.items(): print('  [%s, %s] P <= %.7f' % (*k, v))
    print('RESULT %s: %d cells [i/%d, (i+1)/%d] cover [0.85, %s] without a gap, P(2;b) <= %.6f < %s; with the %d refereed cells of (0, 0.85]: every b in (0, %s]' % (kind, len(cells), h, h, nodes[-1], max(w.values())+5e-7, thr, n0, nodes[-1]))
