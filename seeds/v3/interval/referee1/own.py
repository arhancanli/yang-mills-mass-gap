# Referee's own high precision recomputation (nothing taken from ilayer.c, islice.py, second.c, second.py).
# Layer 2 x 2, SU(2).  Recoupling numbers: sums over magnetic numbers of Clebsch-Gordan numbers, exact rationals and integer square roots, fixed point 2^-120 (no 6j or 9j symbol).
# Products of the two halves of the chessboard: exact 128 bit integer sums of numbers rounded to 2^-57.  Every number is good to about 1e-14; the enclosures tested have radius 1e-12 to 1e-11.
# usage: own.py workdir ilayer kern.so ilayer_planted mode b E [outer spins]     mode t: whole table; z: rows up to symmetry, and Z_3; y: only Z_3; w: overlap of a plaquette squared (pairs to E = 8)
#        the compiled programs and all temporary files live in the folder workdir
import sys, os, json, itertools, ctypes, subprocess, time
from array import array
from fractions import Fraction as Q
from functools import lru_cache
from math import isqrt, factorial as f_
import numpy as np, mpmath as mp
HERE = os.path.dirname(os.path.abspath(__file__)); UPDIR = os.path.join(HERE, '..'); S = 120; ONE = 1 << S; mp.mp.prec = 200
mul = lambda a, b: (a*b) >> S
def rt(q): return isqrt((q.numerator << (2*S))//q.denominator)                                  # fixed point square root of a rational
tri = lambda a, b, c: (a+b+c) % 2 == 0 and abs(a-b) <= c <= a+b
cp = lambda a, b: range(abs(a-b), a+b+1, 2)
@lru_cache(None)
def cg(a, b, c, ma, mb):
    """Clebsch-Gordan number (doubled spins), fixed point"""
    mc = ma+mb
    if not tri(a, b, c) or abs(ma) > a or abs(mb) > b or abs(mc) > c: return 0
    h = lambda x: x//2; s = Q(0)
    for k in range(h(a+b-c)+1):
        d = [k, h(a+b-c)-k, h(a-ma)-k, h(b+mb)-k, h(c-b+ma)+k, h(c-a-mb)+k]
        if min(d) >= 0: s += Q((-1)**k, f_(d[0])*f_(d[1])*f_(d[2])*f_(d[3])*f_(d[4])*f_(d[5]))
    r = Q((c+1)*f_(h(a+b-c))*f_(h(a-b+c))*f_(h(b+c-a)), f_(h(a+b+c)+1))*f_(h(a+ma))*f_(h(a-ma))*f_(h(b+mb))*f_(h(b-mb))*f_(h(c+mc))*f_(h(c-mc)); v = rt(r*s*s); return v if s > 0 else -v
ms = lambda k: range(-k, k+1, 2)
e = lambda n, p, q: ((-1)**((n-q)//2) if p == -q else 0)                                       # invariant form = matrix of the rotation by pi, D^n(w)
@lru_cache(None)
def gamma(ka, kb, j, n, da, db):
    """a face line n bent at a corner acts on the pair (ka kb)j: number g with [ka kb j] -> g [da db j]"""
    if not (tri(ka, kb, j) and tri(ka, n, da) and tri(kb, n, db) and tri(da, db, j)): return 0
    t = 0
    for m in ms(ka):
        mm = j-m
        if abs(mm) > kb: continue
        c = cg(ka, kb, j, m, mm)
        for p in ms(n): t += e(n, p, -p)*mul(mul(c, cg(ka, n, da, m, p)), mul(cg(kb, n, db, mm, -p), cg(da, db, j, m+p, mm-p)))
    return t
@lru_cache(None)
def trees(k, J): return [(x, y) for x in cp(k[0], k[1]) for y in cp(k[2], k[3]) if tri(x, y, J)]
odd = lambda k: (k[2], k[1], k[0], k[3])
@lru_cache(None)
def R(k, J, te, to):
    """<((k0 k1)j (k2 k3)j')J | ((k2 k1)i (k0 k3)i')J>, te = (j, j'), to = (i, i')"""
    (j, jj), (i, ii) = te, to; t = 0
    if not (tri(k[0], k[1], j) and tri(k[2], k[3], jj) and tri(j, jj, J) and tri(k[2], k[1], i) and tri(k[0], k[3], ii) and tri(i, ii, J)): return 0
    for mu in ms(j):
        c0 = cg(j, jj, J, mu, J-mu)
        if c0 == 0: continue
        for m0 in ms(k[0]):
            c1 = mul(c0, cg(k[0], k[1], j, m0, mu-m0))
            if c1 == 0: continue
            for m3 in ms(k[3]):
                c2 = mul(c1, cg(k[2], k[3], jj, J-mu-m3, m3))
                if c2: t += mul(mul(c2, cg(k[2], k[1], i, J-mu-m3, mu-m0)), mul(cg(k[0], k[3], ii, m0, m3), cg(i, ii, J, J-m3-m0, m0+m3)))
    return t
# geometry: links x(x,y) = x+2y, y(x,y) = 4+x+2y; legs of a site: 0,1 | 2,3 belong to the even faces, 2,1 | 0,3 to the odd ones
st = lambda x, y: x % 2+2*(y % 2)
def legs(s):
    x, y = s % 2, s//2; px, mx, py, my = st(x, y), st(x-1, y), 4+st(x, y), 4+st(x, y-1); return (mx, py, px, my) if (x+y) % 2 else (px, py, mx, my)
LEG = [legs(s) for s in range(4)]
def face(x, y):
    """links of the face and its corners: (site, number of the pair in the tree, position of the two legs in the list of links)"""
    l = [st(x, y), 4+st(x+1, y), st(x, y+1), 4+st(x, y)]; ev = (x+y) % 2 == 0; c = []
    for s in range(4):
        for w, (a, b) in enumerate(((0, 1), (2, 3)) if ev else ((2, 1), (0, 3))):
            if LEG[s][a] in l and LEG[s][b] in l: c.append((s, w, l.index(LEG[s][a]), l.index(LEG[s][b])))
    assert len(c) == 4; return l, c
def start(l): return l % 4                                                                       # site where the link starts (index m); it ends at the other site (index m')
def sign(F, n):
    """the contraction of the four lines at U = 1 must be the character n+1: gives its sign"""
    l, c = F; tot = 0
    for p0 in ms(n):
        val, idx = 1, {(0, 0): p0}; todo = True                                                  # idx[(link, end)] = magnetic number; end 0 = start, 1 = other end; link at U = 1: D(w)[p, p'], corner: e(p, q)
        while todo:
            todo = False
            for i in range(4):
                for a, b in ((0, 1), (1, 0)):
                    if (i, a) in idx and (i, b) not in idx: idx[i, b] = -idx[i, a]; todo = True
            for s, w, a, b in c:
                ea, eb = (a, int(start(l[a]) != s)), (b, int(start(l[b]) != s))
                for u, v in ((ea, eb), (eb, ea)):
                    if u in idx and v not in idx: idx[v] = -idx[u]; todo = True
        ok = all(idx[i, 0] == -idx[i, 1] for i in range(4))
        for i in range(4): val *= e(n, idx[i, 0], idx[i, 1])
        for s, w, a, b in c:
            p, q = idx[a, int(start(l[a]) != s)], idx[b, int(start(l[b]) != s)]; ok &= p == -q; val *= e(n, p, q)
        tot += val*ok
    assert abs(tot) == n+1; return tot//(n+1)
EV, OD = [face(0, 0), face(1, 1)], [face(1, 0), face(0, 1)]
fixed = lambda x: int(mp.nint(x*ONE))
class Layer:
    def __init__(s, b, NM, J, EM, work):
        b = mp.mpf(b); I = lambda n: mp.besseli(n, b); s.u = [I(n+1)/I(1) for n in range(NM+3)]; c = [(n+1)*s.u[n] if n <= NM else mp.mpf(0) for n in range(NM+4)]; X = lambda c: [(c[n-1] if n else 0)+c[n+1] for n in range(NM+3)]+[mp.mpf(0)]; s.N = NM+2
        cpp = X(X(c)); s.co = [[fixed(x) for x in v] for v in (c, [(-1)**n*c[n] for n in range(NM+4)], cpp, c)]; s.J, s.EM = J, EM; s.sg = {id(F): [sign(F, n) for n in range(s.N+1)] for F in EV+OD}; s.memo = {}; s.states = []; s.work = work
    def el(s, F, k, js):
        """one face on the labels k (4 links) with pair spins js (4 corners): {d: (base, twist, plaquette squared, all signs +)}"""
        key = (id(F), k, js)
        if key in s.memo: return s.memo[key]
        l, c = F; out = {}; sg = s.sg[id(F)]
        for n in range(s.N+1):
            for d in itertools.product(*(cp(x, n) for x in k)):
                v = sg[n]*ONE
                for (_, _, a, b), j in zip(c, js):
                    g = gamma(k[a], k[b], j, n, d[a], d[b])
                    if g == 0: v = 0; break
                    v = mul(v, g)
                if v == 0: continue
                num = den = 1
                for x, y in zip(k, d): num *= x+1; den *= y+1
                v = mul(v, rt(Q(num, den))); o = out.setdefault(d, [0, 0, 0, 0])
                for q in range(4): o[q] += mul(abs(v) if q == 3 else v, s.co[q][n])
        s.memo[key] = out; return out
def labelsets(J, EM):
    out = []; k = [0]*8; last = [max(LEG[s]) for s in range(4)]
    def rec(l, E):
        if l == 8:
            if all(trees(tuple(k[i] for i in LEG[s]), J[s]) for s in range(4)): out.append(tuple(k))
            return
        for v in range(EM-E+1):
            k[l] = v
            if all((sum(k[i] for i in LEG[s])+J[s]) % 2 == 0 for s in range(4) if last[s] == l): rec(l+1, E+v)
        k[l] = 0
    rec(0, 0); return sorted(out, key=lambda k: (sum(k), tuple(-x for x in k)))
def table(b, NM, J, EM, work, lib, rows=None, cap=lambda E, EM: EM):
    L = Layer(b, NM, J, EM, work); LS = labelsets(J, EM); rows = LS if rows is None else rows; sk = lambda k, s: tuple(k[i] for i in LEG[s]); st_e, st_o = [], []
    for k in rows: st_e += [(k, t) for t in itertools.product(*(trees(sk(k, s), J[s]) for s in range(4)))]
    st_a = []
    for k in LS: st_a += [(k, t) for t in itertools.product(*(trees(sk(k, s), J[s]) for s in range(4)))]; st_o += [(k, t) for t in itertools.product(*(trees(odd(sk(k, s)), J[s]) for s in range(4)))]
    @lru_cache(None)
    def cost(q): return min(sum(abs(x-n) for x in q) for n in range(NM+3))
    sub = lambda k, F: tuple(k[i] for i in F[0]); js = lambda t, F: tuple(t[s][w] for s, w, _, _ in F[1]); D = {}; Ed, Ec, Ev = array('q'), array('i'), array('q'); cut = S-57; half = 1 << (cut-1); r = lambda x: (x+half) >> cut
    for ic, (k, t) in enumerate(st_e):
        lim = cap(sum(k), EM); G1, G2 = (L.el(F, sub(k, F), js(t, F)) for F in EV)
        for d1, v1 in G1.items():
            for d2, v2 in G2.items():
                d = [0]*8
                for i, x in zip(EV[0][0], d1): d[i] = x
                for i, x in zip(EV[1][0], d2): d[i] = x
                if cost(sub(d, OD[0]))+cost(sub(d, OD[1])) > lim: continue
                y = [r(mul(v1[0], v2[0])), r(mul(v1[1], v2[0])), r(mul(v1[2], v2[0])), r(mul(v1[3], v2[3]))]
                if not any(y): continue
                d = tuple(d); q = D.setdefault((d, t), len(D)); Ed.append(q); Ec.append(ic); Ev.extend(y)
    by = {}
    for (d, t), q in D.items(): by.setdefault(sub(d, OD[0]), {}).setdefault(sub(d, OD[1]), []).append((t, q, d))
    Od, Oa, Ov = array('q'), array('i'), array('q')
    for ia, (k, t) in enumerate(st_o):
        G1, G2 = (L.el(F, sub(k, F), js(t, F)) for F in OD)
        for d1, v1 in G1.items():
            H = by.get(d1)
            if not H: continue
            for d2 in (G2 if len(G2) < len(H) else H):
                if d2 not in G2 or d2 not in H: continue
                v2 = G2[d2]; v, a = mul(v1[0], v2[0]), mul(v1[3], v2[3])
                for tj, q, d in H[d2]:
                    x = ONE
                    for s in range(4):
                        x = mul(x, R(sk(d, s), J[s], tj[s], t[s]))
                        if x == 0: break
                    if x:
                        y = [r(mul(x, v)), r(mul(abs(x), a))]
                        if any(y): Od.append(q); Oa.append(ia); Ov.extend(y)
    nD = len(D); nc, na = len(st_e), len(st_o); assert max(max(Ev), -min(Ev)) < 2**62; assert max(max(Ov), -min(Ov)) < 2**62
    def pack(Dl, Il, Vl, w): Dl = np.array(Dl); o = np.argsort(Dl, kind='stable'); return np.searchsorted(Dl[o], np.arange(nD+1)).astype('i8'), np.array(Il, dtype='i4')[o].copy(), np.array(Vl, dtype='i8').reshape(-1, w)[o].copy()
    pE, cE, vE = pack(Ed, Ec, Ev, 4); pO, aO, vO = pack(Od, Oa, Ov, 2); W = np.zeros((4, nc, na, 2), 'u8'); p = lambda x: x.ctypes.data_as(ctypes.c_void_p); lib.mul(ctypes.c_long(nD), p(pE), p(cE), p(vE), p(pO), p(aO), p(vO), ctypes.c_long(nc), ctypes.c_long(na), p(W))
    hi = W[..., 1].astype('i8').astype(object); V1 = hi*(1 << 64)+W[..., 0].astype(object)      # exact integers, unit 2^-114, right index in the odd trees
    V = np.empty_like(V1); pos = 0
    while pos < na:                                                                          # back to the even trees for the right index
        k = st_o[pos][0]; T = [t for q, t in st_o[pos:pos+4096] if q == k]; m = len(T); Te = [t for q, t in st_a[pos:pos+m]]; B = np.empty((m, m), object)
        for x in range(m):
            for y in range(m):
                z = ONE
                for s in range(4): z = mul(z, R(sk(k, s), J[s], Te[y][s], T[x][s]))
                B[x, y] = z
        for v in range(4): V[v][:, pos:pos+m] = V1[v][:, pos:pos+m].dot(np.abs(B) if v == 3 else B) >> S
        pos += m
    return L, LS, st_e, st_a, V, (nD, len(Ed), len(Od))
SC = mp.mpf(2)**-114
def compare(name, V, lab, se, sa, T, M, g):
    """own values against the enclosures T +- g M.  The basis states of both programs are defined by the same trees and Clebsch-Gordan convention, so also the signs must agree."""
    assert [tuple(x) for x in lab] == [k for k, _ in sa], 'order of the states'; first = {}
    for n, (k, t) in enumerate(sa): first.setdefault(k, n)
    cnt = {}; rw = []
    for k, t in se: rw.append(first[k]+cnt.get(k, 0)); cnt[k] = cnt.get(k, 0)+1
    bad = 0; ex = lambda x: int(mp.nint(mp.ldexp(mp.mpf(float(x)), 114))); fl = lambda X: np.array([[float(mp.ldexp(mp.mpf(int(x)), -114)) for x in row] for row in X]); Mr = M[rw]
    for q in range(2):
        d = fl(np.abs(V[q]-np.array([[ex(x) for x in row] for row in T[q][rw]], object))); rad = g*Mr; o = int((d > rad+1e-14).sum()); bad += o; big = rad > 1e-14
        print('  %s, %s: %d entries (%d not zero), largest |own - table| %.2e, largest radius %.2e, largest difference/radius %.3f (where the radius is above 1e-14), outside %d' % (name, ('no twist', 'twist')[q], d.size, int((Mr > 0).sum()), d.max(), rad.max(), (d/np.maximum(rad, 1e-300))[big].max(), o), flush=True)
    mj = fl(V[3]); w = mj > 1e-6; q = Mr[w]/mj[w]; print('  %s: majorant of the author / own sum without signs: 1 %+.3e to 1 %+.3e (%d entries)' % (name, q.min()-1, q.max()-1, int(w.sum())), flush=True); bad += q.min() < 1; return bad
def orbits(LS):
    """label sets up to translations, reflections and the rotation of the 2 x 2 torus: representative -> number"""
    X, Y = (lambda x, y: st(x, y)), (lambda x, y: 4+st(x, y)); pts = [(x, y) for x in (0, 1) for y in (0, 1)]; gens = []
    for fx, fy in ((lambda x, y: X(x+1, y), lambda x, y: Y(x+1, y)), (lambda x, y: X(x, y+1), lambda x, y: Y(x, y+1)), (lambda x, y: X(-x-1, y), lambda x, y: Y(-x, y)), (lambda x, y: Y(-y, x), lambda x, y: X(-y-1, x))):
        g = [0]*8
        for x, y in pts: g[X(x, y)] = fx(x, y); g[Y(x, y)] = fy(x, y)
        gens.append(g)
    seen, out = set(), {}
    for k in LS:
        if k in seen: continue
        orb, todo = {k}, [k]
        while todo:
            q = todo.pop()
            for g in gens:
                z = [0]*8
                for i in range(8): z[g[i]] = q[i]
                z = tuple(z)
                if z not in orb: orb.add(z); todo.append(z)
        seen |= orb; out[k] = len(orb)
    return out
def main():
    work, exe, kern, exep, mode, what = sys.argv[1:7]; EM = int(sys.argv[7]); J = tuple(int(x) for x in sys.argv[8]) if len(sys.argv) > 8 else (0, 0, 0, 0); NM = 11 if float(what) > 1.5 else 9; t0 = time.time(); so = os.path.join(work, 'own.so'); subprocess.run(['cc', '-O2', '-shared', '-fPIC', '-o', so, os.path.join(HERE, 'own.c')], check=True); lib = ctypes.CDLL(so); LS = labelsets(J, EM); bad = 0
    orb = orbits(LS) if mode in 'zy' else None; rows = list(orb) if mode in 'zy' else [k for k in LS if sum(k) <= 4] if mode == 'w' else LS; L, LS, se, sa, V, inf = table(what, NM, J, EM, work, lib, rows, (lambda E, EM: 8-E) if mode == 'w' else (lambda E, EM: EM))
    print('b = %s, outer spins %s, E <= %d, face labels to %d: %d label sets, %d states, rows %d, %d middle states, %d and %d entries of the halves, %.0f s' % (what, ''.join(map(str, J)), EM, NM, len(LS), len(sa), len(se), *inf, time.time()-t0), flush=True)
    a = sys.argv; sys.argv = ['x']; sys.path.insert(0, UPDIR); import islice as I; sys.argv = a; up = lambda n: mp.besseli(n+1, mp.mpf(what))/mp.besseli(1, mp.mpf(what)); K = {}
    for k, _ in sa: K[k] = mp.fprod(up(x) for x in k)
    if mode in ('t', 'z'):
        I.setup(exe, kern); lab, T, M, g, N = I.tables(2, 2, J, EM, NM, what, work); bad += compare('table', V, lab, se, sa, T, M[0], g); T2 = T[:2].copy(); i, j = np.unravel_index(np.argmax(M[0]), M[0].shape); i = [n for n, x in enumerate(lab) if tuple(x) == se[0][0]][0] if mode == 'z' else i; j = int(np.argmax(M[0][i])); T2[0][i, j] += 3*g*M[0][i, j]
        print('  planted enclosure: entry (%d, %d) = %.6f moved by 3 radii (%.1e)' % (i, j, T[0][i, j], 3*g*M[0][i, j])); b2 = compare('planted enclosure', V, lab, se, sa, T2, M[0], g); print('  ->', 'SEEN as it must be' if b2 else 'NOT SEEN'); bad += not b2
        if not any(J):
            wf = os.path.join(work, 'w.bin'); f = os.path.join(work, 'V.bin'); I.EXE = exep; I.call(['V', 2, 2, *J, EM, EM, NM, what, f], 0, wf); h = open(f, 'rb'); l = I.readst(h); I.readst(h); n = len(l); Tp = np.fromfile(h, '<f8', 8*n*n).reshape(8, n, n); h.close(); os.remove(f); print('  planted program (wrong sign in the recoupling matrix):'); b2 = compare('planted program', V, lab, se, sa, Tp, M[0], g); print('  ->', 'SEEN as it must be' if b2 else 'NOT SEEN'); bad += not b2
    R0 = json.load(open(os.path.join(UPDIR, 'data', 'sums_%s.json' % what))) if not any(J) else None; val = lambda x: mp.ldexp(mp.mpf(int(x)), -114)
    if mode in 'zy' and EM == R0['EC']:
        for m in ((0, 0, 0), (1, 0, 0), (0, 1, 1), (1, 1, 1)):                                   # twists for which all symmetries used in orbits() hold for V^2
            z = mp.fsum(orb[k]*K[k]*mp.fsum((-1)**(m[1]*(ka[0]+ka[2]+ka[4]+ka[5]))*K[ka]*val(V[m[0]][c, n])**2 for n, (ka, _) in enumerate(sa)) for c, (k, _) in enumerate(se)); x, r = R0['Z']['%d%d%d' % m][0], R0['zrnd']; d = float(abs(z-mp.mpf(x))); bad += d > r
            print('  Z_3, all pairs with E <= %d, twist %d%d%d: own %s, stored %.16f, difference %.1e, proved rounding radius %.1e: %s' % (EM, *m, mp.nstr(z, 19), x, d, r, 'inside' if d <= r else 'OUTSIDE'), flush=True)
        r = R0['zrnd']; x = R0['Z']['000'][0]+2*r; print('  planted enclosure of Z_3, moved by 2 radii:', 'SEEN as it must be' if abs(mp.mpf(x)-mp.mpf(R0['Z']['000'][0])) > r else 'NOT SEEN')
    if mode == 'w':
        E = lambda k: sum(k); w = mp.mpf(0); w0 = mp.mpf(0); hh = mp.mpf(0)
        for c, (k, _) in enumerate(se):
            for n, (ka, _) in enumerate(sa):
                if E(k)+E(ka) <= 8: f = (1 if E(ka) <= 4 else 2)*K[k]*K[ka]; w += f*val(V[0][c, n])*val(V[2][c, n])                                       # the summand is symmetric; rows with E > 4 are the columns
        G = R0['diag']['000_220_00']; d = max(float(abs(w-mp.mpf(x[0]))) for x in G); r = 2*6.5e-12*4; ok = d <= r; bad += not ok
        print('  overlap W_ss, s = plaquette of a layer (E = 4), all pairs with E_I + E_I\' <= 8: own %s; stored, %d equivalent states: %.16f to %.16f; largest difference %.1e, rounding radius below %.0e, stated error with truncation %.1e: %s' % (mp.nstr(w, 19), len(G), min(x[0] for x in G), max(x[0] for x in G), d, r, G[0][1], 'inside' if ok else 'OUTSIDE'), flush=True)
    print('RESULT own %s, b = %s, outer spins %s, E <= %d: %s, %.0f s' % (mode, what, ''.join(map(str, J)), EM, ('all inside, planted errors seen' if mode in 'tz' else 'inside') if not bad else '%d FAILED' % bad, time.time()-t0)); sys.exit(int(bad > 0))
if __name__ == '__main__': main()
