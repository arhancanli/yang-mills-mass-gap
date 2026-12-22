# Referee: (1) strong-coupling series against the bounds of cert2.py; (2) the bound with own estimates of the deformed strings and staircases (gap in the text);
# (3) gap constants by an own iteration. cert2.py is only the object under test.
import sys, os, re, itertools
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..'))
import cert2 as c
from flint import arb as A, ctx
f = lambda x: float(x.mid()); bad = 0
def ok(n, t, m=''):
    global bad; bad += not t; print('ok  ' if t else 'FAIL', n, m)
# ---- (2) patched copy of cert2.upper: W_tt and int W^2 t^2 of deformed strings / staircases by A = t^2, B = 1: mean I(L^2), square int V^2 L^4 (annulus of area 4)
src = open(os.path.join(HERE, '..', 'cert2.py')).read(); a, z = src.index('def upper('), src.index('def cubes('); body = src[a:z]
body2 = body.replace("(16*u**4*W3.LL)**2+32*u**10*g['LL']", "(16*u**4*TT(W3))**2+32*u**10*hi(pre*TT(D))").replace('8*(W3.cr+W3.DD+W3.LL)', '8*(W3.cr+W3.DD+TT(W3))').replace("8*(g['cr']+g['DD']+g['LL'])", "8*(g['cr']+g['DD']+hi(pre*TT(D)))"); assert body2.count('TT(') == 4
ns = dict(vars(c)); TT = lambda C: c.mx(*(x.Y(x.L2, x.g1(loop=(4, 0))) for x in C.S)); ns['TT'] = TT; exec(body2, ns); up2 = ns['upper']
def TL(C):
    '''t^2 (deformed string) and st^2 (staircase) with the explicit terms: annulus values for 1 and the 4 plaquettes; Cauchy-Schwarz and the disc bound D(4) for the others (see REPORT.md, item 1)'''
    r = []
    for x in C.S:
        o, t = x.I.one, x.I.two; u, v = x.u, x.v; d4 = x.I.disc(4); m = o(loop=(2, 0)); pl = o(1, loop=(2, 0)); y = t((2, 0), (2, 0), areas=(1, 3)); yy = d4*A(2).sqrt(); one = x.data(c.ONE); g = x.g1(loop=(4, 0)); key = lambda z: -f(z)
        for l4, lx, l2 in (([pl]*4+[y, d4], [c.mx(y, m)]*2+[yy]*2, [y]*4+[d4]*4), ([pl]*4+[d4, d4], [yy]*4, [d4]*8)):
            z = m*one[0]
            for w, a, b in ((2*u**4, l4, [q for k, q in one[1] if k == 0]), (2*v**2, lx, [q for k, q in one[1] if k == 1]), (u**4, l2, one[2])): z += w*sum(c.hi(p)*c.hi(q) for p, q in zip(sorted(a, key=key), sorted(b, key=key)))
            r.append(z+((34*u**6+x.sig4)*g*one[3]).sqrt())
    return c.mx(*r)
C = c.Corr(A('0.85')); D = c.Corr(A('1.7')); print('b = 0.85: bound of W_tt: straight string %.5f, own %.5f; at 2b: %.4f, own %.4f' % (f(C.LL), f(TT(C)), f(D.LL), f(TT(D))))
def P(b): return c.hi(2*up2(A(b))-c.cubes(A(b)))
for b in ('0.80', '0.85', '0.856'): print('b = %s: P <= %s with the change, %s in the document' % (b, P(b).str(6, radius=False), c.hi(2*c.upper(A(b))-c.cubes(A(b))).str(6, radius=False)))
cells = [re.findall(r'[\d.]+', l)[:2] for l in open(os.path.join(HERE, '..', 'cover2.log')) if l.startswith('[')]
mar = [(f(X.LL-TL(X)), h, k) for l, h in cells for k in (1, 2) for X in (c.Corr(k*A(h)),)]
ok('W_tt, W_stst <= the number used for straight strings at every b2 of the 21 cells (margin %.2e)' % min(m for m, h, k in mar if k == 1), min(m for m, h, k in mar if k == 1) > 0)
print('    the same for int W^2 t^2 at 2 b2: margins from %.2e to %.2e, so the number used there is NOT covered near the end; at 0.85: %.5f against %.5f, at 1.70: %.4f against %.4f' % (min(m for m, h, k in mar if k == 2), max(m for m, h, k in mar if k == 2), f(TL(C)), f(C.LL), f(TL(D)), f(D.LL)))
import check2 as c2; from mpmath import iv                                       # the second program with the same two changes, on the four cells with the largest values
src2 = open(os.path.join(HERE, '..', 'check2.py')).read(); i, j = src2.index('def upper('), src2.index('@lru_cache(None)\ndef ising'); bb = src2[i:j]
bc = bb.replace("sq(16*u**4*w['LL'])+32*u**10*g['LL']", "sq(16*u**4*TW)+32*u**10*TG*pre").replace("w['DD']+w['LL']))+16*u**10*(g['cr']+g['DD']+g['LL'])", "w['DD']+TW))+16*u**10*(g['cr']+g['DD']+TG*pre)"); assert bc.count('TW') == 2 and bc.count('TG') == 2
for name, T_ in (('mean and square only', TT), ('with explicit terms', TL)):
    ns['TT'] = T_; w = A(0); prev = '0.0000'; good = True; w2 = 0
    for l, h in cells: good &= l == prev; prev = h; p = c.hi(2*up2(A(h))-(c.cubes(A(l)) if float(l) else 0)); w = c.mx(w, p); good &= bool(p < A('0.0445'))
    ok('first program, own bounds of W_tt (%s): all %d cells, joined up from 0 to %s' % (name, len(cells), prev), good and prev == '0.8500', 'largest %s' % w.str(6, radius=False))
    for l, h in (('0.8421', '0.8448'), ('0.8448', '0.8466'), ('0.8478', '0.8489'), ('0.8489', '0.8497')):
        n2 = dict(vars(c2)); n2['TW'] = iv.mpf(c.hi(T_(c.Corr(A(h)))).str(12, radius=False))+iv.mpf('1e-9'); n2['TG'] = iv.mpf(c.hi(T_(c.Corr(2*A(h)))).str(12, radius=False))+iv.mpf('1e-9'); exec(bc, n2); v = float((2*n2['upper'](iv.mpf(h))-c2.lower(iv.mpf(l))).b); w2 = max(w2, v)
    print('    second program (%s), largest of the four worst cells: %.7f %s' % (name, w2, '< 0.0445' if w2 < .0445 else '>= 0.0445: these cells would have to be shortened'))
# ---- (1) series at small b, 300 bits, truncation error made negligible
ctx.prec = 300; EP = c.EPS; c.EPS = A(0, '1e-60'); c._c.clear()
rows = []
for bs in ('0.04', '0.08', '0.16', '0.32'):
    b = A(bs); q, _ = c.U(b); u = q[1]; import io, contextlib; s = io.StringIO()
    lo = c.cubes(b); hi_ = c.upper(b); rows.append((bs, f((lo-4096*u**6)/u**10), f((hi_-2048*u**6)/u**8), f((2*hi_-lo)/u**8)))
    print('b = %s: [log Z(4^4) bound - 4096 u^6]/u^10 = %.1f (true series 36864); [log Z(2,4,4,4) bound - 2048 u^6]/u^8 = %.1f (true series 240); P bound/u^8 = %.1f (true 480)' % rows[-1])
ok('series: 4^4 bound below, 2 x 4^3 bound above', all(r[1] < 36864 and r[2] > 240 for r in rows)); ok('coefficient 18432 of u^10', abs(rows[0][1]-18432) < 40)
# twist classes. Own count of the order u^8 of log z_k on the box (4;2,2,2), sg = 3-2k, pp = 3,-1,-1,3 (sum of products of two twist signs):
# flat tori 8 sg u^4; cubes 128 x 4 u^6; u^8: flat tori over the long side 12, tubes around plaquettes 3 x 48, label 2 and squares of the 24 short tori 24 (16/81 - 1/2),
# loops of length 4 with one flux 64 sg, a cube on a flat torus 24 x 16 / 3 = 128 sg, staircases 16 pp, crossing pairs (second invariant) 16 pp.
# The bound may exceed this only by the Cauchy-Schwarz replacements in Z_3 (four times 2 + 8 x 4/9 + 8 x 16/81).
cap = []; ns2 = dict(vars(c)); b3 = body.replace('z = [o[0] for o in out]', 'z = [o[0] for o in out]; CAP.append(z)'); ns2['CAP'] = cap; exec(b3, ns2); loss = 4*(2+32/9+128/81); pp = (3, -1, -1, 3)
tr = [12+144+24*(16/81-.5)+192*(3-2*k)+32*pp[k] for k in range(4)]
for bs in ('0.01', '0.02'):
    b = A(bs); u = c.U(b)[0][1]; ns2['upper'](b); t = [f((zz.log()-8*(3-2*k)*u**4-512*u**6)/u**8) for k, zz in enumerate(cap[-1])]
    ok('b = %s: order u^8 of the bound of log z_k' % bs, all(abs(x-y-loss) < .5 for x, y in zip(t, tr)), ' '.join('%.2f' % x for x in t)+' ; own count + %.2f:' % loss+' '.join(' %.2f' % (y+loss) for y in tr))
    S = c.Slab(b, 0); S1 = c.Slab(b, 1); Z3 = [S.Z(0, 0), S.Z(1, 0), S.Z(1, 1), S1.Z(1, 1)]; r3 = [tuple(f((x-1-2*(3-2*k)*u**4)/u**6) for x in Z3[k]) for k in range(4)]; ok('    Z_3: [bounds - 1 - 2(3-2k)u^4]/u^6 -> 32', all(abs(x-32) < .1 for y in r3 for x in y), ' '.join('%.3f/%.3f' % y for y in r3))
c.EPS = EP; ctx.prec = 1600; c._c.clear()
# ---- (3) gap constants: own iteration in ball arithmetic (bisection in r, three transverse steps, one time step; closing beyond N as in SEEDS.md, section 2)
d = lambda r: 2*(1+r).log()-(1+r*r).log()
def dinv(y):                                                     # upper bound of the inverse of d on (0, 1/4]
    y = c.hi(y); assert y < d(A(1)/4); g = y.exp(); w = g-1                         # d(r) = y  <=>  w r^2 - 2 r + w = 0
    r = w/(1+(1-w*w).sqrt()); return c.hi(r)
def gap(e, s=2, N=400):
    r = dinv(A(e)); best = None
    for n in range(s, N):
        g = -r.log()/n; best = g if best is None else c.A(min(best.lower(), g.lower(), key=float)); q = 1+A(1)/n
        try:
            for _ in range(3): r = dinv(2*q*(1+r).log()-(1+r**(2*q)).log())
        except AssertionError: return None
        r = c.hi(r**q)
    B = lambda r: (1+r)/(1-r)*((1+r*r)*(1+r).log()/r-r*r.log()); t = A(0); U = r
    for _ in range(3): x = B(U); t += x; U = U*(x/N).exp()
    x = -r.log()-t*N/(N-1); return None if not x > 0 else A(min(best.lower(), (x/N).lower(), key=float))
G = {e: gap(e) for e in ('0.02157', '0.0217', '0.0444', '0.0445', '0.0446')}; print('gap:', {k: (None if v is None else round(float(v.lower()), 6)) for k, v in G.items()})
ok('gap constants 0.0123 and 0.519, 0.0446 rejected', G['0.0444'] > A('0.0123') and G['0.0217'] > A('0.519') and G['0.0446'] is None)
print('RESULT series_gap:', 'all ok' if not bad else '%d failures' % bad)
