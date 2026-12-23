# Referee: small checks of the data that enter the rounding bound, and the size of one gap in the text (the face label cut in the tail bound).
# usage: checks.py workdir ilayer kern.so
import sys, os, json, shutil, time, math
import numpy as np, mpmath as mp
HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.join(HERE, '..'); sys.path.insert(0, UP); a = sys.argv; sys.argv = ['x']; import islice as I; import cert3 as T, boxes3 as B; from flint import arb; sys.argv = a
work, exe, so = sys.argv[1:4]; I.setup(exe, so); mp.mp.dps = 50; N1 = ['0.85', '0.865', '0.88', '0.89', '0.9', '0.905', '0.91', '0.92']; two = T.two; u53 = 2.**-53
# 1. weights: own Bessel values (mpmath) against the doubles written to the file; relative radius of the balls
worst = 0.; rad = 0.
for b in N1+[two(x) for x in N1]:
    x = mp.mpf(b); f = lambda n, y: mp.besseli(n+1, y)/mp.besseli(1, y); w = os.path.join(work, 'wt.bin'); NM = 11 if float(b) > 1.5 else 9; I.wfile(arb(b), NM, w); W = np.fromfile(w).reshape(4, NM+1); os.remove(w); balls = I.weights(arb(b))
    for q in range(3):
        for n in range(NM+1):
            r = balls[q][n]; m = abs(float(r.mid())); rad = max(rad, float(r.rad())/m if m else 0.); t = (n+1)*(f(n, x) if q == 0 else mp.diff(lambda y: f(n, y), x, q)); e = abs(mp.mpf(float(W[q, n]))-t); worst = max(worst, float(e/abs(t))/u53 if t else (0. if W[q, n] == 0 else 9e9))
    for n in range(NM+1): t = (n+1)*f(n, 2*x); worst = max(worst, float(abs(mp.mpf(float(W[3, n]))-t)/t)/u53)
print('weights, 16 couplings, value, two derivatives, value at 2b: largest relative error %.3f x 2^-53 (own Bessel values); largest relative radius of a ball %.1e' % (worst, rad), flush=True)
# 2. stored couplings: file for 2b belongs to exactly twice b
print('files at 2b: ', all(json.load(open('%s/data/sums_%s.json' % (UP, two(b))))['b'] == two(b) and mp.mpf(two(b)) == 2*mp.mpf(b) for b in N1), flush=True)
# 3. radii of all tables used at the doubled coupling and in the rings
for LX, LY, J, EM, NM, b in ((2, 2, (0,)*4, 8, 11, '1.82'), (4, 2, (0,)*8, 6, 7, '0.91'), (2, 2, (0,)*4, 8, 9, '0.91')):
    lab, V, M, g, N = I.tables(LX, LY, J, EM, NM, b, work); print('layer %d x %d, E <= %d, b = %s: N = %d, gamma %.2e, largest proved radius: value %.1e, first derivative %.1e, second %.1e, at 2b %.1e' % (LX, LY, EM, b, N, g, *(g*M[q].max() for q in range(4))), flush=True); del V, M
# 4. face labels cut at NM: is V'(b)^2 <= pre V'(2b) (1-x_2)^-n ?  (n faces; ratio per face, grid of 4001 angles)
for b, NM in (('0.91', 9), ('0.85', 9), ('1.82', 11)):
    x = mp.mpf(b); co = [[(n+1)*mp.besseli(n+1, y)/mp.besseli(1, y) for n in range(40)] for y in (x, 2*x)]; c0 = [2*mp.besseli(1, y)/y for y in (x, 2*x)]; eta = [mp.fsum((n+1)*c[n] for n in range(NM+1, 40)) for c in co]; wm = [mp.exp(-y)/c for y, c in zip((x, 2*x), c0)]; xx = [e/w for e, w in zip(eta, wm)]; rho = c0[1]/c0[0]**2; best = mp.mpf(-1)
    for k in range(4001):
        th = mp.pi*k/4000; ch = [mp.sin((n+1)*th)/mp.sin(th) if 0 < k < 4000 else (n+1)*(1 if k == 0 else (-1)**n) for n in range(NM+1)]; w1, w2 = (mp.fsum(c[n]*ch[n] for n in range(NM+1)) for c in co); r = w1**2/(rho*w2)*(1-xx[1]); best = max(best, r-1)
    print('b = %s, cut %d: x(b) = %.2e, x(2b) = %.2e; largest V\'(b)^2 / (rho V\'(2b)) x (1 - x(2b)) - 1 per face on the grid: %.2e (must be <= 0; the missing factor would be (1+x(b))^2 = 1 + %.1e)' % (b, NM, xx[0], xx[1], best, 2*xx[0]), flush=True)
# 5. effect of the factor (1 + ncut) on all tail parts of the stored numbers: all stated errors multiplied by 1 + 1e-6
d1 = os.path.join(work, 'pert'); os.makedirs(d1, exist_ok=True); b = '0.91'; t0 = time.time()
for f in ('sums_0.91.json', 'sums_1.82.json'):
    R = json.load(open('%s/data/%s' % (UP, f))); z = 1+1e-6
    for v in R['Z'].values(): v[1] *= z; v[3] *= z; v[5] *= z
    for v in R['col'].values(): v[4] *= z; v[5] *= z
    for v in R.get('blk', {}).values(): v[1] *= z
    for v in R['diag'].values():
        for y in v: y[1] *= z
    for v in R['str'].values():
        for y in v: y[1] *= z
    json.dump(R, open(os.path.join(d1, f), 'w'))
shutil.copy('%s/data/corr_0.91.json' % UP, d1); zt = B.z442_table(UP+'/data'); low = B.low(T.A(b), 4, zt); p = [T.hi(2*T.upper(d, b, False, T.corr_file(d, b))-low) for d in (UP+'/data', d1)]; print('P(2;0.91) <= %.9f with the stored errors, %.9f with all errors times 1 + 1e-6, %.0f s' % (float(p[0].upper()), float(p[1].upper()), time.time()-t0), flush=True)
# 6. the three cases of tailtest.log that are counted as failed: sizes derived from the printed numbers
for n, q, diff, st in (('vertical plaquette, cut 5', .4655, 6.6e-5, 4.8e-4), ('bent hexagon, cut 6', .2879, 7.2e-6, 1.6e-4), ('two strings with a link of spin 1, cut 6', .4236, 1.1e-5, 1.1e-4)):
    M = (q*st-diff)/(1-q); print('tail test, b = 0.91, %s: explicit missing terms about %.1e, true remainder above the largest cut about %.1e, proved allowance for it %.1e; error/bound %.4f <= 1' % (n, M, diff, st, q))
import numpy; c = numpy.show_config(mode='dicts')['Build Dependencies']['blas']; print('numpy matrix products call: %s %s' % (c.get('name'), c.get('version')))
# 7. the two programs of the author compared after the deliberate rounding up by 1e-9 is taken out of the first one (compare.py allows 2.1e-9)
w = {'Z_3 and derivatives': 0., 'column': 0., 'blocks': 0., 'diagonal sums': 0.}; cnt = True
for b in N1+[two(x) for x in N1]:
    p, q = (json.load(open('%s/data/%s_%s.json' % (UP, n, b))) for n in ('sums', 'second'))
    for m in p['Z']: w['Z_3 and derivatives'] = max(w['Z_3 and derivatives'], *(abs(p['Z'][m][k]-q['Z'][m][k])/max(1, abs(p['Z'][m][k])) for k in (0, 2, 4)))
    for k, v in p['col'].items(): x = q['col'][k]; r0, r2 = v[0]/(1+1e-9), v[2]/(1+1e-9); r1 = v[1]-1e-9*(r0*r2)**.5; w['column'] = max(w['column'], abs(r0-x[0]), abs(r1-x[1]), abs(r2-x[2])); cnt &= v[3] == x[3]
    for k, v in p.get('blk', {}).items(): w['blocks'] = max(w['blocks'], abs(v[0]/(1+1e-9)-q['blk'][k][0])); cnt &= v[2] == q['blk'][k][2]
    for k, v in p['diag'].items(): w['diagonal sums'] = max(w['diagonal sums'], abs(sum(y[0] for y in v)-q['diagsum'][k]))
print('author\'s two programs without the rounding up, 16 couplings, largest absolute difference:', ', '.join('%s %.1e' % x for x in w.items()), '; counts equal:', cnt)
