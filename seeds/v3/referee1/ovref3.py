# Referee: single overlaps of the author's program (slice3.py, small tables) against own Monte Carlo (mcref3), against own strong coupling orders,
# and the same class sums read along different axes.  usage: ovref3.py v3-folder layer-program tmp mc-log [plant]
import sys, os, itertools, re
import numpy as np
V, exe, tmp, mc = sys.argv[1:5]; plant = 'plant' in sys.argv; sys.path[:0] = [V]; import slice3 as S3
f0 = S3.Lay.fuse
def fuse(s, J1, J2, J3, ES, EB, ED, *a): return f0(s, J1, J2, J3, min(ES, 6), EB, min(ED, 8), *a) if (ES, EB, ED) == (8, 8, 10) else f0(s, J1, J2, J3, ES, EB, ED, *a)     # smaller tables: values are used here, not the tail bounds of the open patterns
S3.Lay.fuse = fuse; big = '--px7' in sys.argv; E = 7 if big else 5     # with --px7: the author's cut 7 for neighbouring ends, only the Monte Carlo part
PAT = [('c', (0, 0, 0, 0), 1, 8, 8), ('px', (1, 1, 0, 0), 4, E, E), ('py', (1, 0, 1, 0), 4, 5, 5), ('pd', (1, 0, 0, 1), 4, 6, 6), ('p2', (2, 0, 0, 0), 8, 6, 6)]
if big: PAT = PAT[:2]          # the allowance 4e-4 below covers the smaller cut 5 of this test; with --px7 it is 1e-5
so = sys.stdout; bad = 0
def ok(n, c, i=''):
    global bad; bad += not c; print(('ok    ' if c else 'WRONG ')+n, i, flush=True)
def make(b): sys.stdout = open(os.devnull, 'w'); s = S3.Slice(b, exe, tmp, 7, PAT); s.diag, s.str = {}, {}; sys.stdout = so; return s
lab = lambda *l: tuple(np.bincount(l, minlength=8)) if l else (0,)*8                             # link numbers: x-links 0..3 at (0,0),(1,0),(0,1),(1,1); y-links 4..7
def idx(L, l): r = [i for i in range(L.n) if tuple(L.lab[i]) == l]; assert len(r) == 1, (l, len(r)); return r[0]
def w0(s, name, a, b, tw=0, z=0):
    L = s.L[name]; i, j = idx(L, a), idx(L, b); return (L.dp**.5 if not plant else L.dp)*float((L.X[tw][:, i]*L.eps[z]*L.KK) @ L.X[tw][:, j])
def wst(s, name, i1, i2, a, b):
    """int W phi_i1 phi_i2 (a, b; p): products with the layer functions first"""
    L = s.L[name]; n, A, B, D, v = L.F; r = []
    for i, st in ((i1, a), (i2, b)): i = idx(s.c, i); st = idx(L, st); q = (B == i) & (A == st); r.append(L.X[0][:, D[q]] @ v[q])
    return (L.dp**.5 if not plant else L.dp)*float((r[0]*L.KK) @ r[1])
O, p, L0, L1 = lab(), lab(0, 2, 4, 5), lab(0, 1), lab(2, 3)
def values(s):
    v = {'plaquette': w0(s, 'c', p, O), 'plaquette, vertical': w0(s, 'px', lab(0), lab(0)), 'bent hexagon': w0(s, 'px', lab(5, 2, 4), lab(0)), 'string x deformed in z (one string of the pair)': wst(s, 'px', L0, O, lab(1), lab(0)), 'straight string squared': 1+w0(s, 'c', lab(0, 0, 1, 1), O)/w0(s, 'c', O, O), 'adjacent strings': w0(s, 'c', L0, L0)}
    if not big: v.update({'corner hexagon': w0(s, 'pd', lab(0, 5), lab(4, 2)), 'strings joined by a label 2 link': w0(s, 'p2', L0, L0)})
    return v
s = make('0.9'); z3 = s.Z((0, 0, 0))[0]; v = values(s); m = {}
for l in open(mc):
    r = re.match(r'(.*?)\s+(-?[\d.]+) ([\d.]+)$', l)
    if r: m[r[1].strip()] = (float(r[2]), float(r[3]))
m['plaquette, vertical'] = m['plaquette']; print('b = 0.9, Z_3 = %.6f' % z3)
for n, (x, e) in m.items():
    if n not in v: continue
    y = abs(v[n])/(z3 if n != 'straight string squared' else 1); ok('Monte Carlo: '+n, abs(y-abs(x)) < 4*e+(1e-5 if big else 4e-4 if n in ('plaquette, vertical', 'string x deformed in z (one string of the pair)', 'bent hexagon') else 3e-5), 'program %.6f, sampled %.6f(%.6f), %.1f standard errors' % (y, abs(x), e, (y-abs(x))/e))
if not plant and not big:
    R = s.column(6); col = s.col; worst = 0.; npairs = 0; states = 0
    for m0 in itertools.product((0, 1), repeat=3):                                                  # the same class of states read with another axis as the vertical one
        for e in [(x, y, E-x-y) for E in (4, 6) for x in range(0, E+1, 2) for y in range(0, E-x+1, 2)]:
            r = []
            for d in range(3):
                e1, m1 = S3.permute(e, m0, d)
                if e1[2] <= 2: r.append(col.get((*m1, *e1), np.zeros(6)))
            for x, y in itertools.combinations(r, 2): assert x[3] == y[3]; npairs += 1; states += x[3]; worst = max(worst, abs(x[0]**.5-y[0]**.5), abs(x[2]**.5-y[2]**.5)/20)
    ok('same class sums along different axes, 8 twists', worst < 1e-4, '%d comparisons, %d states, largest difference of the roots %.1e' % (npairs, states, worst))
    # int W Y = sum of W_0p over the 24 plaquettes with signs, against 2(a' + 24 u a); int W Y^2 needs W_pq
    for m0 in ((0, 0, 0), (1, 0, 0), (1, 1, 0), (1, 1, 1)):
        z = s.Z(m0); u = s.un[1]; c4 = sum(col.get((*S3.canon(e, m0)[1], *S3.canon(e, m0)[0]), np.zeros(6))[0:1] for e in ((2, 2, 0),)); S1 = 2*(z[2]+24*u*z[0]); pl = 0.
        for d, (a, bb) in enumerate(((0, 1), (0, 2), (1, 2))):                                        # plane by plane, seen as the plane of the layer; one plaquette of four has the opposite sign in a twisted plane
            oth = ({0, 1, 2}-{a, bb}).pop(); mm = S3.permute((0, 0, 0), m0, oth)[1]; L = s.c; T = [sum(1 << 0 for _ in ())]; pq = [lab(0, 2, 4, 5), lab(1, 3, 5, 4), lab(2, 0, 6, 7), lab(3, 1, 7, 6)]; w = [float((L.X[mm[0]][:, idx(L, q)]*L.eps[mm[1]+2*mm[2]]*L.KK) @ L.X[mm[0]][:, 0]) for q in pq]; pl += 2*sum(abs(x) for x in w)
        ok('int W Y from derivatives, twists %d%d%d' % m0, abs(pl-S1) < 1e-5*24, '%.6f against %.6f' % (S1, pl))
    SC = (('plaquette', 2, 1, .5), ('plaquette, vertical', 2, 1, .5), ('bent hexagon', 2, 2, 3), ('corner hexagon', 4, 3, 3), ('strings joined by a label 2 link', 3**.5, 2, 0), ('adjacent strings', 2, 2, 0)); q = {}
    for b in ('0.05', '0.1'):
        s = make(b); v = values(s); u = s.un[1]
        for n, c, k, c2 in SC: q.setdefault(n, []).append((abs(v[n])/u**k-c-c2*u*u)/u**4)
    for n, c, k, c2 in SC: x, y = q[n]; ok('strong coupling: %s = %.4g u^%d + %.4g u^%d + O(u^%d) (own count of surfaces)' % (n, c, k, c2, k+2, k+4), abs(x-y) < .1*abs(y)+.5, 'rest/u^%d = %.2f at b = 0.05, %.2f at 0.1: the rest scales with the right power' % (k+4, x, y))
print('RESULT ovref3%s: %s' % (' planted (d_p in place of its root)' if plant else '', 'all ok' if not bad else '%d WRONG' % bad))
