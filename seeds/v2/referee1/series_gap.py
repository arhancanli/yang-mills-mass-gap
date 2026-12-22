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
C = c.Corr(A('0.85')); D = c.Corr(A('1.7')); print('b = 0.85: bound of W_tt: straight string %.5f, own %.5f; at 2b: %.4f, own %.4f' % (f(C.LL), f(TT(C)), f(D.LL), f(TT(D))))
def P(b): return c.hi(2*up2(A(b))-c.cubes(A(b)))
for b in ('0.80', '0.85', '0.856'): print('b = %s: P <= %s with the change, %s in the document' % (b, P(b).str(6, radius=False), c.hi(2*c.upper(A(b))-c.cubes(A(b))).str(6, radius=False)))
cells = [re.findall(r'[\d.]+', l)[:2] for l in open(os.path.join(HERE, '..', 'cover2.log')) if l.startswith('[')]; w = A(0); prev = '0.0000'; good = True
for l, h in cells: good &= l == prev; prev = h; p = c.hi(2*up2(A(h))-(c.cubes(A(l)) if float(l) else 0)); w = c.mx(w, p); good &= bool(p < A('0.0445'))
ok('all %d cells with the change, joined up from 0 to %s' % (len(cells), prev), good and prev == '0.8500', 'largest %s' % w.str(6, radius=False))
# ---- (1) series at small b, 300 bits, truncation error made negligible
ctx.prec = 300; EP = c.EPS; c.EPS = A(0, '1e-60'); c._c.clear(); c.shell.__globals__['_tab'].clear() if False else None
for fn in ('W',): pass
rows = []
for bs in ('0.04', '0.08', '0.16', '0.32'):
    b = A(bs); q, _ = c.U(b); u = q[1]; import io, contextlib; s = io.StringIO()
    lo = c.cubes(b); hi_ = c.upper(b); rows.append((bs, f((lo-4096*u**6)/u**10), f((hi_-2048*u**6)/u**8), f((2*hi_-lo)/u**8)))
    print('b = %s: [log Z(4^4) bound - 4096 u^6]/u^10 = %.1f (true series 36864); [log Z(2,4,4,4) bound - 2048 u^6]/u^8 = %.1f (true series 240); P bound/u^8 = %.1f (true 480)' % rows[-1])
ok('series: 4^4 bound below, 2 x 4^3 bound above', all(r[1] < 36864 and r[2] > 240 for r in rows)); ok('coefficient 18432 of u^10', abs(rows[0][1]-18432) < 40)
# twist classes: log z_k = 8(3-2k) u^4 + 512 u^6 + O(u^8), and Z_3 = 1 + (12 - 8k) u^4 ... : counted here by hand: flat 2-tori over two short sides (8 per plane), 128 cubes
cap = []; ns2 = dict(vars(c)); b3 = body.replace('z = [o[0] for o in out]', 'z = [o[0] for o in out]; CAP.append(z)'); ns2['CAP'] = cap; exec(b3, ns2)
for bs in ('0.04', '0.08', '0.16'):
    b = A(bs); u = c.U(b)[0][1]; ns2['upper'](b); t = [f((zz.log()-8*(3-2*k)*u**4-512*u**6)/u**8) for k, zz in enumerate(cap[-1])]; print('b = %s: [log z_k bound - 8(3-2k)u^4 - 512u^6]/u^8 =' % bs, ' '.join('%.1f' % x for x in t))
    S = c.Slab(b, 0); S1 = c.Slab(b, 1); Z3 = [S.Z(0, 0), S.Z(1, 0), S.Z(1, 1), S1.Z(1, 1)]; print('    [Z_3 - 1 - 4(3-2k)u^4 - 32u^6... ]/u^6, lower and upper:', ' '.join('%.2f/%.2f' % tuple(f((x-1-4*(3-2*k)*u**4)/u**6) for x in Z3[k]) for k in range(4)))
c.EPS = EP; ctx.prec = 128; c._c.clear()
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
