# Referee: the tail bound of SEEDS3, section 3, for SU(2), state by state: W_0t with a small cut against W_0t with the author's larger cut, all pairs (a, b).
# slice3.py is executed with its three size constants lowered together (products to 6, closed states to 8, sup bound above 6), so that every bound stays a valid instance of the text.
# Also: constants of the derivative bounds.   usage: tailref3.py v3-folder layer-program tmp b
import sys, os, itertools
import numpy as np
V, exe, tmp, b = sys.argv[1:5]; sys.path[:0] = [V, os.path.join(V, '..', 'v2')]; src = open(os.path.join(V, 'slice3.py')).read()
for x, y in (("s.fuse(J, J, z, 8, 8, 10,", "s.fuse(J, J, z, 6, 6, 8,"), ("np.where(L.E+r <= 8, N,", "np.where(L.E+r <= 6, N,")): assert src.count(x) == 1; src = src.replace(x, y)
sys.argv = ['x']; S3 = {'__name__': 'slice3', '__file__': os.path.join(V, 'slice3.py')}; exec(compile(src, 'slice3', 'exec'), S3); so = sys.stdout; bad = 0
def ok(n, c, i=''):
    global bad; bad += not c; print(('ok    ' if c else 'WRONG ')+n, i, flush=True)
def quiet(f): sys.stdout = open(os.devnull, 'w'); r = f(); sys.stdout = so; return r
z = (0, 0, 0, 0); s = quiet(lambda: S3['Slice'](b, exe, tmp, 8, [('c', z, 1, 8, 8), ('px', (1, 1, 0, 0), 4, 7, 7)]))
def low(name, J, EM, e): L = S3['Lay'](name, J, 1, EM, e, b, 8, exe, tmp); s.prepare(L); return L
u = s.u; print('b = %s, u = %.4f, s6 = %.3g' % (b, u, s.s6))
for name, J, EM, e in (('c', z, 8, 4), ('c', z, 8, 6), ('px', (1, 1, 0, 0), 5, 3), ('px', (1, 1, 0, 0), 5, 5), ('p2', (2, 0, 0, 0), 6, 4), ('pd', (1, 0, 0, 1), 6, 4)):
    L = quiet(lambda: low(name, J, EM, e)); R = s.L.get(name) or quiet(lambda: low(name, J, 6, 6)); n = L.n; assert (R.lab[:n] == L.lab).all(); r = 0.; r0 = 0.; pl = 0; vn = 0; nod = 0
    for tw in (0, 1):
        for zz in range(4):
            f = lambda M: M.dp**.5*(M.X[tw][:, :n].T @ ((M.eps[zz]*M.KK)[:, None]*M.X[tw][:, :n])); d = abs(f(L)-f(R)); g = lambda M, q: M.dp**.5*np.sqrt(q[:n, None]*q[None, :n]); B, B2 = g(L, L.tau[tw]), g(R, R.tau[tw]); x = d/(B+B2+1e-13); r = max(r, x.max()); vn += (x > 1).sum(); pl += (d > u*u*B+B2+1e-13).sum(); nod += (d > B/L.dp+B2+1e-13).sum()
    ok('tail %s, cut %d against %d, %d x %d pairs, 8 twists' % (name, e, R.e, n, n), vn == 0, 'largest error/bound %.2f; planted exponent e + 4: %d violations; planted factor d_p^(-1/2): %d' % (r, pl, nod))
import cert2; from flint import arb
for bb in (float(b), 2*float(b)):
    q, r = cert2.U(arb(bb))[0], cert2.U(arb(1.2*bb))[0]; mn = min(float((r[n]/q[n]).log())/n for n in range(1, 25)); ok('E K_I(b) <= 6.2 K_I(1.2 b) at b = %.2f' % bb, 1/(np.e*mn) <= 6.2, 'needs %.2f' % (1/(np.e*mn)))
    s6 = lambda x: (lambda x: float((sum(cert2.shell('shells2.json', x, None, E, 1) for E in (6, 8, 10, 12))+cert2.tail(x, ('t', 2), 14, 1)).upper()))(arb(x)); print('      s6(1.2b)/s6(b) = %.2f, constant e_f = %.1f (r + 2 <= 8 in place of 6 in the case "I open, both large" needs %.1f)' % (s6(1.2*bb)/s6(bb), max(10, 6+6.2*s6(1.2*bb)/s6(bb)), 8+s6(1.2*bb)/s6(bb)/(np.e*mn)))
ends = [(x+2*y, (x+1) % 2+2*y) for y in (0, 1) for x in (0, 1)]+[(x+2*y, x+2*((y+1) % 2)) for y in (0, 1) for x in (0, 1)]; rho = 0
for l in {tuple(x) for x in s.c.lab[s.c.E == 4]}:                                                       # disjoint simple loops: product of chi_1^2 <= 4 each; else prod (k+1) for every unit state
    m = int((s.c.lab == l).all(1).sum()); val = [sum(k for k, e in zip(l, ends) if v in e) for v in range(4)]; comp = {v: v for v in range(4)}
    for k, (a, c) in zip(l, ends):
        if k: r = comp[a]; comp = {v: comp[c] if comp[v] == r else comp[v] for v in comp}
    rho += 4**len({comp[v] for v in range(4) if val[v]}) if max(l) == 1 and max(val) == 2 else np.prod(np.array(l)+1)*m
ok('sup of the sum over the 30 closed states with E = 4 at most 260', rho <= 260, str(int(rho))); print('RESULT tailref3: %s' % ('all ok' if not bad else '%d WRONG' % bad))
