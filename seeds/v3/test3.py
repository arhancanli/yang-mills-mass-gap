# Tests of layer.c and slice3.py on cases with known answers.  usage (through guard.sh): test3.py outdir layer layer_Z2 layer_planted
# 1 exact 2D integrals (character formulas of cert2.Flat).  2 strong coupling: Z_3 = 1 + 6u^4 + 32u^6 + O(u^8), plaquette 2u.  3 Z_2 gauge theory: all sums against exact numbers
# (W_0t for all 2^24 link sets; W_st = W_0,s+t).  4 SU(2) at b = 0.85: the refereed bounds and the Monte Carlo values of SEEDS2.  5 planted errors: wrong 6j sign, a dropped class of states.
import sys, os, itertools, json, subprocess, re
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import slice3 as S3, cert2
from flint import arb
out, exe, exz, exp_ = sys.argv[1:5]; os.makedirs(out, exist_ok=True); bad = 0; fl = lambda x: float(x.mid())
def ok(name, c, info=''):
    global bad; bad += not c; print(('ok    ' if c else 'WRONG ')+name, info, flush=True)
def flat_test(ex, b='0.95'):
    L = S3.Lay('c', (0, 0, 0, 0), 1, 6, 6, b, 9, ex, out); F = [cert2.Flat(arb(b), t) for t in (0, 1)]; H = [cert2.Flat(2*arb(b), t) for t in (0, 1)]; X = [i for i in range(L.n) if L.E[i] == 2 and L.ex[i] == 2]
    lab = lambda *l: next(i for i in range(L.n) if tuple(L.lab[i]) == tuple(np.bincount(l, minlength=8))); p = lab(0, 2, 4, 5); two = next(i for i in range(L.n) if tuple(L.lab[i]) == (2, 2, 0, 0, 0, 0, 0, 0)); d = 0.; two_s = []
    for t in (0, 1):
        for q, f in ((t, F[t]), (6+t, H[t])):
            V = L.V[q]; v = [(V[0, 0], f.one()), (V[X[0], X[0]], f.one(loop=(2, 0))), (V[0, p], f.one(1)), (V[p, p], f.one(2)), (V[0, two], f.one(loop=(0, 1))), (V[two, two], f.one(loop=(0, 2)))]+([(V[X[0], X[1]], f.two((1, 0), (1, 0)))] if t == 0 else [])
            d = max([d]+[abs(abs(x)-fl(y)) for x, y in v]); two_s.append(abs(V[p, p]))
    h = 1e-3; f = lambda x: fl(cert2.Flat(arb(x)).one(1)); return d, abs(L.V[2][0, p]-(f(.95+h)-f(.95-h))/(2*h)*np.sign(L.V[0][0, p])), max(abs(L.V[q]-L.V[q].T).max() for q in range(8)), abs(L.V[4][0, p]-(f(.95+h)+f(.95-h)-2*f(.95))/h**2*np.sign(L.V[0][0, p]))
r = flat_test(exe); ok('exact 2D integrals, plain and twisted, b and 2b', r[0] < 1e-6, 'largest difference %.1e (cut of the face labels at 2b included)' % r[0]); ok('first and second derivative against differences', r[1] < 1e-5 and r[3] < 1e-4, '%.1e %.1e' % (r[1], r[3])); ok('symmetry of the tables', r[2] < 1e-13, '%.1e' % r[2])
r = flat_test(exp_); ok('planted wrong 6j sign is seen (exact integrals or symmetry)', max(r[0], r[2]) > 1e-4, 'difference %.1e, asymmetry %.1e' % (r[0], r[2]))
sm = S3.Slice('0.1', exe, out, 8, [('c', (0, 0, 0, 0), 1, 8, 8)]); u = sm.un[1]; z = sm.Z((0, 0, 0)); ok('strong coupling, Z_3', abs((z[0]-1-6*u**4-32*u**6)/u**8) < 200, 'rest/u^8 = %.1f' % ((z[0]-1-6*u**4-32*u**6)/u**8)); del sm
# ---------------- Z_2
def z2():
    b = '0.3'; t = np.tanh(.3); q0 = S3.cert2.U; NL = 24; idx = lambda x, y, z, k: (x % 2)+2*(y % 2)+4*(z % 2)+8*k
    P = []; pl = []
    for o, (a, c) in enumerate(((0, 1), (0, 2), (1, 2))):
        for v in itertools.product((0, 1), repeat=3): w = list(v); w[a] += 1; y = list(v); y[c] += 1; P.append(1 << idx(*v, a) | 1 << idx(*w, c) | 1 << idx(*y, a) | 1 << idx(*v, c)); pl.append((o, v[a] == 0 and v[c] == 0))
    ar = np.arange(1 << 24, dtype=np.uint32); pc = np.zeros(1 << 24, np.uint8)
    for l in range(24): pc += ((ar >> l) & 1).astype(np.uint8)
    par = lambda m: sum(((ar >> l) & 1) for l in range(24) if m >> l & 1) % 2
    fx, fy, fz = (par(sum(1 << idx(0, y, z, 0) for y in (0, 1) for z in (0, 1))), par(sum(1 << idx(x, 0, z, 1) for x in (0, 1) for z in (0, 1))), par(sum(1 << idx(x, y, 0, 2) for x in (0, 1) for y in (0, 1))))
    cyc = np.ones(1 << 24, bool)
    for v in itertools.product((0, 1), repeat=3): m = 0; [m := m | 1 << idx(*w, k) for k in range(3) for w in (v, tuple(v[i]-(i == k) for i in range(3)))]; cyc &= par(m) == 0
    st = np.nonzero(cyc)[0]; E = pc[st]; fl3 = np.stack([fx[st], fy[st], fz[st]], 1); del fx, fy, fz, pc
    # the program: weights of Z_2 put in place of those of SU(2)
    class Q(S3.Slice): pass
    keep = S3.cert2.U, S3.cert2.tail, S3.cert2.shell; tt = lambda x: x.tanh()
    S3.cert2.U = lambda x: ([arb(1), tt(x)]+[arb(10)**(-30-3*k) for k in range(50)], 1/(1+tt(x)**2).sqrt() if fl(x) < .5 else arb(1)); S3.cert2.tail = lambda *a, **k: arb(0); S3.cert2.shell = lambda *a: arb(64)
    try: s = Q(b, exz, out, 1, [p for p in S3.PAT if p[0] != 'p2'])
    finally: S3.cert2.U, S3.cert2.tail, S3.cert2.shell = keep
    s.un = np.array([1., t]+[0.]*10); s.un[2:] = 1e-300; s.du = np.array([0., 1-t*t]+[0.]*10); s.ddu = np.array([0., -2*t*(1-t*t)]+[0.]*10); s.diag, s.str = {}, {}
    for L in s.L.values():                                                                     # K and x again with the exact weights
        c = s.c; L.KK = s.K(L.lab[L.pI])*s.K(c.lab[L.pJ]); L.dKK = s.dK(L.lab[L.pI])*s.K(c.lab[L.pJ])+s.K(L.lab[L.pI])*s.dK(c.lab[L.pJ]); L.Ka = s.K(L.lab)
    col = s.column(8); D = s.blocks(); wz = wc = wd = wb = 0.; cnt = True; worst = 0.; pre = (1+t*t)**24
    for m in itertools.product((0, 1), repeat=3):
        f = np.zeros(1 << 24); f[0] = 1; g = np.zeros(1 << 24)                                  # W_0t and its derivative
        for mask, (o, tw) in zip(P, pl): sg = -1. if tw and m[o] else 1.; fp, gp = f[ar ^ mask], g[ar ^ mask]; g = g+sg*t*gp+sg*(1-t*t)*fp; f = f+sg*t*fp
        W0, W1 = f[st], g[st]; z = s.Z(m); wz = max(wz, abs(z[0]-W0[0])/z[1], abs(z[2]-W1[0])/z[3]); worst = max(worst, abs(z[0]-W0[0])); n0 = (fl3.sum(1) == 0); DW = 2*(W1+24*t*W0)
        # in the program W' = 2 (d/db + 24 u) W with u = tanh b here
        for e in (4, 6, 8):
            k = n0 & (E == e); K = t**e; ex = np.array([K*(W0[k]**2).sum(), K*(W0[k]*DW[k]).sum(), K*(DW[k]**2).sum()]); r = col[m, e]; cnt &= int(k.sum()) == int(r[3]); wc = max(wc, abs(ex[0]**.5-r[0]**.5)/(r[4]**.5+1e-12)); wd = max(wd, abs(ex[2]**.5-r[2]**.5)/(r[5]**.5+1e-12))
        for fx3, pairs in (((0, 0, 0), ((4, 4), (4, 6))), ((1, 0, 0), ((2, 2), (2, 4), (2, 6), (2, 8), (4, 4), (4, 6))), ((0, 0, 1), ((2, 4), (2, 6), (4, 6))), ((1, 1, 0), ((4, 4), (4, 6))), ((0, 1, 1), ((4, 4), (4, 6)))):
            sec = (fl3 == np.array(fx3)).all(1)
            for a, c in pairs:
                sa, sc = st[sec & (E == a)], st[sec & (E == c)]; v = sum((f[x ^ sc]**2).sum() for x in sa)*t**(a+c); r = S3.total(D, m, a, c, fx3); cnt &= len(sa)*len(sc) == int(r[2]); wb = max(wb, abs(v**.5-r[0]**.5)/(r[1]**.5+1e-12))
    ok('Z_2: Z_3 and derivative, 8 twists, within the stated error', wz <= 1, 'largest error/bound %.2g, largest error %.1e' % (wz, worst)); ok('Z_2: numbers of states and of pairs', cnt)
    ok('Z_2: column sums E = 4, 6, 8 within the stated error', wc <= 1, 'largest error/bound %.2g' % wc); ok('Z_2: derivative column', wd <= 1, '%.2g' % wd); ok('Z_2: blocks (2,4,6,8), all sectors and twists', wb <= 1, '%.2g' % wb)
z2()
def su2():
    s = S3.Slice('0.85', exe, out, 9); s.diag, s.str = {}, {}; c = s.column(8); D = s.blocks(); C = cert2.Slab(arb('0.85')); lo_, up_ = C.Z(0, 0); z = s.Z((0, 0, 0)); ok('SU(2) b = 0.85: Z_3 inside the refereed interval', fl(lo_) <= z[0] <= fl(up_), '%.6f in [%.6f, %.6f]' % (z[0], fl(lo_), fl(up_)))
    mc = {}
    for l in open(os.path.join(HERE, '..', 'v2', 'mc2.log')):
        m = re.match(r'(\S+)\s+MC max\|\.\| ([\d.]+)\(([\d.]+)\)', l)
        if m: mc[m[1]] = (float(m[2]), float(m[3]))
    st = np.array([x[0] for x in s.str[0, 0, 0]]).reshape(4, 4); row = sorted(abs(st[0]), reverse=True); pp = [w for w, _, _ in s.diag[(0, 0, 0), (2, 2, 0), (0, 0)]]; tw = sorted(abs(np.array([x[0] for x in s.str[0, 1, 0]]).reshape(4, 4)[0]))
    four = sorted(set(round(w, 6) for w, _, _ in s.diag[(0, 0, 0), (4, 0, 0), (0, 0)])); u = s.un[1]; w0p = (c[(0, 0, 0), 4][1]/c[(0, 0, 0), 4][0])
    for n, v in (('LL', row[0]), ('adj_xz', row[1]), ('dia', row[3]), ('pp', max(pp)), ('aa', None), ('XX', None)):
        if v is not None: ok('SU(2) against Monte Carlo: '+n, abs(v-mc[n][0]) < 4*mc[n][1]+1e-4, '%.5f, sampled %.4f(%.4f)' % (v, *mc[n]))
    print('      adjacent strings, twisted plane: %.2e; diagonal elements of string pairs and label 2: %s (sampled aa %.4f, DD %.4f, XX %.4f)' % (tw[0], four, mc['aa'][0], mc['DD'][0], mc['XX'][0]))
    er = max(c[m, 6][4] for m in itertools.product((0, 1), repeat=3))**.5; t = lambda k: [c[m, 6][0] for m in itertools.product((0, 1), repeat=3) if sum(m) == k]; ok('SU(2): equivalent twists agree (column E = 6)', max(max(t(k))**.5-min(t(k))**.5 for k in range(4)) <= 2*er, 'difference of the roots %.1e, stated error %.1e' % (max(max(t(k))**.5-min(t(k))**.5 for k in range(4)), er))
    d = S3.Slice.__new__(S3.Slice); d.__dict__.update(s.__dict__); d.L = {k: v for k, v in s.L.items() if k != 'p2'}; ok('dropped class of states is seen by the counts', int(d.column(8)[(0, 0, 0), 8][3]) != 6423, '%d in place of 6423' % d.column(8)[(0, 0, 0), 8][3])
su2(); print('RESULT tests: %s' % ('all ok' if not bad else '%d WRONG' % bad))
