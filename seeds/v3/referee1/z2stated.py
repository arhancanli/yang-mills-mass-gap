# Referee: how sharp is the author's Z_2 test?  In test3.py the sums over the layer shells E >= 6 (s6) are replaced by the constant 4 x 64.
# The factor d_p = prod (p_x + 1) is 4 for the patterns px, py, pd in SU(2) but 1 in Z_2 (all representations have dimension 1); test3.py leaves it at 4.
# Column sums of slice3.py (Z_2 build) against exact numbers, with that constant and with the true Z_2 value.   usage: z2stated.py v3-folder layer_Z2-program tmp
import sys, os, itertools, numpy as np
V, ex, out = sys.argv[1:4]; sys.path[:0] = [V]; import slice3 as S3; from flint import arb
fl = lambda x: float(x.mid()); b = '0.3'; t = np.tanh(.3); src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'z2ref3.py')).read(); ns = {}; so = sys.stdout
sys.stdout = open(os.devnull, 'w'); exec(src[:src.index("bd = lambda m")], ns); sys.stdout = so; S, E, perm, P = ns['S'], ns['E'], ns['perm'], ns['P']
def make(sh, dp1):
    keep = S3.cert2.U, S3.cert2.tail, S3.cert2.shell; tt = lambda x: x.tanh(); sys.stdout = open(os.devnull, 'w')
    S3.cert2.U = lambda x: ([arb(1), tt(x)]+[arb(10)**(-30-3*k) for k in range(50)], 1/(1+tt(x)**2).sqrt() if fl(x) < .5 else arb(1)); S3.cert2.tail = lambda *a, **k: arb(0); S3.cert2.shell = lambda *a: arb(sh)
    try: s = S3.Slice(b, ex, out, 1, [p for p in S3.PAT if p[0] != 'p2'])
    finally: S3.cert2.U, S3.cert2.tail, S3.cert2.shell = keep; sys.stdout = so
    s.un = np.array([1., t]+[1e-300]*10); s.du = np.array([0., 1-t*t]+[0.]*10); s.ddu = np.array([0., -2*t*(1-t*t)]+[0.]*10)
    for L in s.L.values():
        c = s.c; L.KK = s.K(L.lab[L.pI])*s.K(c.lab[L.pJ]); L.dKK = s.dK(L.lab[L.pI])*s.K(c.lab[L.pJ])+s.K(L.lab[L.pI])*s.dK(c.lab[L.pJ]); L.Ka = s.K(L.lab)
        if dp1: L.dp = 1.
    return s
for name, sh, dp1 in (('as in test3.py: 64 per shell, d_p = 4', 64., False), ('true shells, d_p = 4', (4*t**6+t**8)/4, False), ('64 per shell, d_p = 1', 64., True), ('true shells, d_p = 1', (4*t**6+t**8)/4, True)):
    s = make(sh, dp1); col = s.column(8); r = {}
    for m in itertools.product((0, 1), repeat=3):
        f = np.zeros(len(S)); f[0] = 1.
        for (mask, i, st), pr in zip(P, perm): f = f+(-1. if m[i] and st else 1.)*t*f[pr]
        for e in (4, 6, 8): k = E == e; x = t**e*(f[k]**2).sum(); c = col[m, e]; q = abs(x**.5-c[0]**.5); r.setdefault(e, []).append((q/(c[4]**.5+1e-12), q, c[4]**.5))
    print(name, ' s6 = %.3g' % s.s6); [print('   E = %d: largest error %.1e, stated %.1e, error/stated %.2g' % (e, max(v[1] for v in w), max(v[2] for v in w), max(v[0] for v in w))) for e, w in r.items()]
# blocks (all sectors and twists) and derivative columns, with the true shells and both values of d_p
gen = [sum(1 << b for b in (0, 1)), sum(1 << b for b in (4, 6)), (1 << 16) | (1 << 20)]                    # straight strings in x, y, z: links x(0,0,0) x(1,0,0); y(0,0,0) y(0,1,0); z(0,0,0) z(0,0,1)
st = {fl3: np.concatenate([S]) ^ (fl3[0]*gen[0]) ^ (fl3[1]*gen[1]) ^ (fl3[2]*gen[2]) for fl3 in itertools.product((0, 1), repeat=3)}; pc = np.vectorize(lambda x: bin(int(x)).count('1')); EE = {k: pc(v) for k, v in st.items()}
SEC = [((0, 0, 0), ((4, 4), (4, 6)))]+[(f, ((2, 2), (2, 4), (2, 6), (2, 8), (4, 4), (4, 6))) for f in ((1, 0, 0), (0, 1, 0), (0, 0, 1))]+[(f, ((4, 4), (4, 6))) for f in ((1, 1, 0), (1, 0, 1), (0, 1, 1))]
for dp1 in (False, True):
    s = make((4*t**6+t**8)/4, dp1); s.diag, s.str = {}, {}; col = s.column(8); D = s.blocks(); wb = wd = 0.; worst = ''
    for m in itertools.product((0, 1), repeat=3):
        f = np.zeros(len(S)); f[0] = 1.; g = np.zeros(len(S))
        for (mask, i, x), pr in zip(P, perm): sg = -1. if m[i] and x else 1.; f, g = f+sg*t*f[pr], g+sg*t*g[pr]+sg*(1-t*t)*f[pr]
        DW = 2*(g+24*t*f)
        for e in (4, 6, 8): k = E == e; x = t**e*(DW[k]**2).sum(); c = col[m, e]; wd = max(wd, abs(x**.5-c[2]**.5)/(c[5]**.5+1e-12))
        for fl3, pairs in SEC:
            for a, c in pairs:
                sa, sc = st[fl3][EE[fl3] == a], st[fl3][EE[fl3] == c]; v = sum((f[np.searchsorted(S, x ^ sc)]**2).sum() for x in sa)*t**(a+c); r = S3.total(D, m, a, c, fl3); assert int(r[2]) == len(sa)*len(sc); q = abs(v**.5-r[0]**.5)/(r[1]**.5+1e-12)
                if q > wb: wb, worst = q, 'twists %s sector %s energies %s' % (m, fl3, (a, c))
    print('true shells, d_p = %d: derivative columns error/stated %.2g; blocks error/stated %.2g (%s)' % (1 if dp1 else 4, wd, wb, worst))
