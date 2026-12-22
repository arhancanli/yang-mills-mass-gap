# Referee: log Z of all boxes (box.c) against the bounds of cert2.py at b = 0.80 and 0.85; signs of the explicit terms of W_0p; planted wrong formulas, each must be detected.
import sys, os, glob, math
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..'))
import cert2 as c
from flint import arb as A, ctx
f = lambda x: float(x.mid()); bad = 0
def ok(n, t, m=''):
    global bad; bad += not t; print('ok  ' if t else 'FAIL', n, m)
full = open(os.path.join(HERE, '..', 'cert2.py')).read(); i0, i1 = full.index('def upper('), full.index('def cubes('); i2 = full.index('def cover(')
def variant(*rep):
    """module cert2 with replaced text; collects z_k"""
    s = full[:full.index("if __name__ ==")].replace('z = [o[0] for o in out]', 'z = [o[0] for o in out]; CAP.append(z)')
    for a, b in rep: assert s.count(a) == 1, (a, s.count(a)); s = s.replace(a, b)
    ns = {'__file__': os.path.join(HERE, '..', 'cert2.py'), '__name__': 'variant', 'CAP': []}; exec(compile(s, 'variant', 'exec'), ns); return ns
base = variant()
def logs(ns, b): r = ns['upper'](A(b)); z = ns['CAP'][-1]; y = [(z[j]**2+2*z[j+1]**2+z[j+2]**2)/4 for j in (0, 1)]; return [f(x.log()) for x in z], [f(x.log()) for x in y], f(r)
mc = {}
for fn in sorted(glob.glob(os.path.join(HERE, 'box*.log'))):
    for l in open(fn): a, r = l.split('|'); a = a.split(); D = int(a[0]); mc[tuple(map(int, a[1:D+1])), int(a[D+1]), int(a[D+2]), a[D+3]] = tuple(map(float, r.split()[:2]))
B4 = {0: 0, 4: 1, 20: 2, 52: 3}; keep = {}
for b in ('0.85', '0.80'):
    z, y, r = logs(base, b); lo = f(c.cubes(A(b))); keep[b] = (z, y, r, lo); P = {}
    for (sides, op, tw, bb), (v, e) in sorted(mc.items()):
        if float(bb) != float(b): continue
        if sides == (2, 2, 2): t = [tw & 1, tw >> 1 & 1, tw >> 2 & 1]; l, h = c.Slab(A(b), t[0]).Z(t[1], t[2]); l, h, n = f(l.log()), f(h.log()), 'Z_3, twists %d' % sum(t)
        elif sides == (4, 2, 2, 2): l, h, n = -9, z[B4[tw]], 'Z(4,2,2,2), k = %d' % B4[tw]
        elif sides == (4, 4, 2, 2): l, h, n = -9, y[tw > 0], 'Z(4,4,2,2), m_yz = %d' % (tw > 0)
        elif sides == (2, 4, 4, 4): l, h, n = -9, r, 'Z(2,4,4,4)'; P[2] = v, e
        elif sides == (4, 4, 4, 4): l, h, n = lo, 9, 'Z(4,4,4,4)'; P[4] = v, e
        else: continue
        ok('b = %s log %s' % (b, n), l-3.5*e <= v <= h+3.5*e, ('%.5f <= ' % l if l > -9 else '')+'%.5f(%.5f)' % (v, e)+(' <= %.5f' % h if h < 9 else ''))
    if len(P) == 2: print('    P(2;%s): sampled %.3f(%.3f), bound %.4f' % (b, 2*P[2][0]-P[4][0], math.hypot(2*P[2][1], P[4][1]), 2*r-lo))
# the open pieces at 0.85 (printed by cert2.py): I^4 lower bound, the others upper bounds
q, cc = c.U(A('0.85')); print('open pieces at 0.85: ', ' '.join('%s open %d: %.6f(%.6f);' % (s, o, *mc[s, o, 0, '0.85']) for s, o in (((2, 2, 2, 2), 15), ((4, 2, 2), 6), ((4, 4, 2), 4), ((4, 4, 4), 0))), 'bounds I^4 >= 0.002485, ring 0.001238, layer <= 0.004970, 4^3 <= 0.020168 (cert2.log)')
# ---- signs of the explicit terms in W_0p: with the twisted plaquette outside p, every product (V_p)_ij V_ij is >= 0 (needed for the lower bound of W_0p)
mn = 9
for n in range(1, 47):
    F = c.Flat(A(n)/50, 0); N = 12; u = [f(x) for x in F.f[0][:N+2]]; f1, f2 = [[f(x) for x in F.f[k][:N+2]] for k in (1, 2)]; N1, N2 = c.W(1), c.W(0, 1); L = c.W(2); g = lambda M, i, j: M.get((i, j), 0)
    sg = lambda n: (-1)**n; S = lambda h: sum(h(n) for n in range(N)); D = lambda h: sum(h(n, m) for n in range(N) for m in (n-1, n+1) if 0 <= m < N)
    pr = [S(lambda n: sg(n)*u[n]**3*f1[n])*S(lambda n: sg(n)*u[n]**4), S(lambda n: sg(n)*u[n]**3*f2[n])*S(lambda n: sg(n)*u[n]**3*f1[n]), S(lambda n: sg(n)*u[n]**3*f1[n]*g(L, n, n))*S(lambda n: sg(n)*u[n]**4*g(L, n, n)), S(lambda n: sg(n)*u[n]**3*f1[n]*g(N2, n, n))*S(lambda n: sg(n)*u[n]**4*g(N2, n, n)),
          S(lambda n: sg(n)*u[n]**2*f1[n]**2)*S(lambda n: sg(n)*u[n]**3*f1[n]),
          D(lambda n, m: sg(m)*f1[n]*u[m]**3)*D(lambda n, m: sg(m)*u[n]*u[m]**3), D(lambda n, m: sg(n)*u[n]*u[m]**2*f1[m])*D(lambda n, m: sg(n)*u[n]*u[m]**3), D(lambda n, m: sg(m)*u[n]*u[m]**2*f1[m])*D(lambda n, m: sg(m)*u[n]*u[m]**3)]
    mn = min(mn, *(x/abs(u[1])**k for x, k in zip(pr, (1, 1, 1, 8, 2, 2, 2, 2))))
ok('signs in W_0p for b = 0.02 to 0.92, twisted plaquette outside p', mn > 0, 'smallest product, divided by its power of u: %.3f' % mn)
# ---- planted errors
z, y, r, lo = keep['0.85']; M = lambda s, t=0, o=0: mc[s, o, t, '0.85']; det = lambda v, e, lim: v-lim > 4*e
v, e = M((4, 2, 2, 2), 0); ok('planted: signs of the twists reversed (k -> 3-k)', det(v, e, z[3]), '%.4f(%.4f) > %.4f' % (v, e, z[3]))
v, e = M((2, 4, 4, 4)); w = (y[0]+y[1]); print('NOT separable by sampling: product of the two classes in place of the average of squares, %.4f against %.4f, sampled %.4f(%.4f); decided by the proof of Lemma 1 only' % (w, r, v, e)); ok('planted: only the class k = 3', det(v, e, 4*z[3]))
v, e = M((4, 4, 4, 4)); lay = .00497015204; tor = .0201679998; ring = .00123813629
for n, x in (('256 log Z(I^3) replaced by 128', 128*3.09019899e-4), ('64 log Z(4 x I^2) by 32', 32*ring), ('16 log Z(4^2 x I) by 8', 8*lay), ('4 log Z(4^3) by 2', 2*tor)): ok('planted: open blocks, '+n, lo+x-v > 3*e, '%.4f against %.4f(%.4f)' % (lo+x, v, e))
ov = {}
for l in open(os.path.join(HERE, 'ov2_0.85.log')): m, k, q, v, e = l.split(); ov[int(m), int(k), q] = float(v), float(e)
v, e = ov[0, 0, 'ad']; ok('planted: adjacent strings in a plain plane without the term 2 u^2', det(v, e, .0097), '%.4f(%.4f) > 0.0097' % (v, e)); v, e = ov[0, 0, 'bent']; ok('planted: hexagon with half of the vacuum term', det(v, e, .0989-.5*2*.20638**2*1.09), '%.4f(%.4f)' % (v, e))
v, e = ov[7, 0, 'plaq']; l = f(c.Slab(A('0.85'), 0).plaq(0, 0)[0]); ok('planted: untwisted plaquette used in the class k = 3', l/.9914-v > 4*e, '%.4f against %.4f(%.4f)' % (l/.9914, v, e))
loss = 4*(2+32/9+128/81); pp = (3, -1, -1, 3); tr = [12+144+24*(16/81-.5)+192*(3-2*k)+32*pp[k]+loss for k in range(4)]
def dev(ns):
    ctx.prec = 300; ns['EPS'] = A(0, '1e-60'); ns['_c'].clear(); b = A('0.01'); u = ns['U'](b)[0][1]; ns['upper'](b); t = [f((q.log()-8*(3-2*k)*u**4-512*u**6)/u**8) for k, q in enumerate(ns['CAP'][-1])]; ctx.prec = 128; return max(abs(a-b) for a, b in zip(t, tr))
print('order u^8 of log z_k, largest deviation from the own count: correct formulas %.2f' % dev(variant()))
for n, rep in (('sign of the staircase term in Z_3', ('q = (-1)**(al+be)\n', 'q = -(-1)**(al+be)\n')), ('8 k u^6 in place of 16 k u^6 in Z_3', ('2*k*u**4*(s.L2**2+s.Ia**2)+16*k*u**6*s.Lt**2', '2*k*u**4*(s.L2**2+s.Ia**2)+8*k*u**6*s.Lt**2')),
               ('adjacent strings counted as 2 per plane', ('u**4*(4*(3-k)*W3.ad**2+4*k*W3.at**2', 'u**4*(2*(3-k)*W3.ad**2+2*k*W3.at**2')), ('twisted plane treated as plain', ('u**4*(4*(3-k)*W3.ad**2+4*k*W3.at**2', 'u**4*(4*3*W3.ad**2+0*W3.at**2'))):
    d = dev(variant(rep)); ok('planted: '+n, d > 5, 'deviation %.1f' % d)
print('RESULT planted:', 'all ok' if not bad else '%d failures' % bad)
