# Referee: the bounds and the "exact 2D integrals" of cert2.py (imported, only as the object under test) against own sampling (ov2.c, layer.c).
import sys, os
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..'))
import cert2 as c
from flint import arb as A
f = lambda x: float(x.mid()); S1, S2, O, X = (1, 0), (2, 0), (0, 0), (0, 1); bad = 0; soft = 0
# ---- 1. exact 2D integrals
b = A('0.85'); rows = {l.split()[0]: list(map(float, l.split()[1:])) for l in open(os.path.join(HERE, 'layer_0.85.log'))}
def table(F):
    o, t = F.one, F.two; d = F.disc
    return dict([('1', o()), ('p', o(1)), ('pp', o(2)), ('pq', o(1, 1)), ('LL', o(loop=S2)), ('X', o(loop=X)), ('p_LL', o(1, loop=S2)), ('p_X', o(1, loop=X)), ('XLL', o(loop=(2, 1))), ('XX', o(loop=(0, 2))),
        ('a', t(S1, S1)), ('Lt', t(S1, S1, areas=(1, 3))), ('a_p', t(S1, S1, (1,))), ('Lt_p1', t(S1, S1, (1,), areas=(1, 3))), ('Lt_p3', t(S1, S1, (1,), areas=(3, 1))), ('aa', t(S2, S2)), ('Xa', t((1, 1), S1)), ('X0X1', t(X, X)),
        ('L3L1', t((3, 0), S1)), ('LLX1', t(S2, X)), ('a_pp', t(S1, S1, (2,))), ('a_pq1', t(S1, S1, (1, 1))), ('a_pq2', t(S1, S1, (1,), (1,))), ('L4', o(loop=(4, 0))), ('tt', o(loop=S2)), ('stst', o(loop=S2)), ('ttLL', t(S2, S2, areas=(1, 3))), ('tt4', o(loop=(4, 0))), ('st4', o(loop=(4, 0)))])
F = [c.Flat(b, 0), c.Flat(b, 1), c.Flat(2*b, 0), c.Flat(2*b, 1)]; r4 = f((c.U(2*b)[1]/c.U(b)[1]**2)**4); T = [table(x) for x in F]; w = 0; n = 0; big = []
for k in T[0]:
    for j in range(4):
        v = f(T[j][k])*(r4 if j > 1 else 1); m, e = rows[k][2*j:2*j+2]; n += 1; z = abs(abs(m)-v)/max(e, 1e-9); w = max(w, z)
        if z > 4: bad += 1; big.append((k, j, v, m, e))
print('2D integrals: %d values (V, V twisted, V^2, V^2 twisted), largest deviation %.1f standard errors, failures' % (n, w), big)
# signs: (V_p)_ij V_ij >= 0 for all explicit terms, twisted plaquette outside p
prs = [('p', '1'), ('pp', 'p'), ('p_LL', 'LL'), ('p_X', 'X'), ('a_p', 'a'), ('Lt_p1', 'Lt')]; print('signed products with p, plain / twisted:', ' '.join('%s*%s %+.4f/%+.4f' % (x, y, rows[x][0]*rows[y][0], rows[x][2]*rows[y][2]) for x, y in prs))
D = [f(x.disc(4)) for x in F]
for k, lim in (('cross', 1), ('rho', 2)):
    for j in range(4): m, e = rows[k][2*j:2*j+2]; v = lim*D[j]*(r4 if j > 1 else 1); bad += m > v+4*e; print('%s %d: %.4f(%.4f) <= %.4f' % (k, j, m, e, v), end='; ')
print()
print('deformed string squared against the entries used for the straight one: (V_tt) with L0L1 %.4f [straight %.4f], with L0^2 %.4f [%.4f or %.4f], with Ly0Ly1 %.4f, Ly0^2 %.4f [%.4f]; staircase: L0L1 %.4f, L0^2 %.4f' % (rows['tt_a'][0], rows['L3L1'][0], rows['tt_LL'][0], rows['L4'][0], rows['aa'][0], rows['tt_b'][0], rows['tt_YY'][0], rows['cross'][0], rows['st_a'][0], rows['st_LL'][0]))
# ---- 2. three-dimensional overlaps
def load(name):
    r = {}
    for l in open(os.path.join(HERE, name)): m, k, q, v, e = l.split(); r[int(m), int(k), q] = (float(v), float(e))
    return r
def hexa(b, C):
    q, _ = c.U(b); u, v = q[1], q[2]; ww, wp = [], []
    for x in C.S:
        s4 = u**4*(x.rn+x.row4)+4*v**2*x.g1(loop=(0, 2))+x.dens(6, 10, 1)+c.shell('shells2.json', b, None, 12, 1)*x.G1+c.tail(b, ('t', 2), 14, 1)*x.G1
        rest = u**4*c.pos(2*x.G1-2*x.I1**2-x.Ip**2/2)+u**4*(x.L2**2+x.Ia**2+2*x.Lt**2)+16*u**6*x.G1+8*u**6*x.GL+2*u**4*s4; ww.append(u**2*(2*x.I1**2+x.Ip**2/2)+rest); wp.append(2*u**2*x.I1*x.Ip+rest)
    sk = sum(q[k]**2 for k in range(1, c.NM)); sn = sum((n+1)*q[n]**2 for n in range(1, c.NM))
    WD = c.mx(*((A(3).sqrt()*u**2+4/A(3).sqrt()*sk*sn)*x.I1+(x.R(A(0), c.mn(A(16)/3*x.G1, x.r4*x.H.disc(2)**2))*x.R1).sqrt() for x in C.S))
    WE = c.mx(*(2/A(3).sqrt()*abs(x.Lt-x.Ip/2)*x.I1+(x.R(A(0), c.mn(12*x.G1, x.r4*x.H.disc(1)*x.H.disc(3)))*x.R1).sqrt() for x in C.S)); return dict(bent=c.mx(*ww), corner=c.mx(*wp), joined=WD, fused=WE)
PL = {0: (0, 1), 1: (0, 1), 2: (0, 2), 3: (0, 2), 4: (1, 2), 5: (1, 2)}; AX = [(0, 1, 2), (1, 0, 2), (0, 2, 1), (2, 0, 1), (1, 2, 0), (2, 1, 0)]; bit = lambda m, n: min(m, n)+max(m, n)-1
for name, bb in (('ov2_0.80.log', '0.80'), ('ov2_0.85.log', '0.85'), ('ov2_1.70.log', '1.70')):
    r = load(name); b = A(bb); C = c.Corr(b); B = {k: f(getattr(C, k)) for k in ('LL', 'ad', 'at', 'dg', 'X', 'in_', 'pr', 'pp', 'p1', 'p2', 'aa', 'par', 'DD', 'ab', 'aD', 'XX', 'X1', 'X2', 'aX', 'aY', 'DX', 'DY', 'cr')}; B.update({k: f(v) for k, v in hexa(b, C).items()})
    masks = sorted({k[0] for k in r}); out = []; Z = {}
    for m in masks: t = [m >> i & 1 for i in range(3)]; Z[m] = tuple(map(f, C.S[t[0]].Z(t[1], t[2])))
    # sampled values are normalised: W_st = Z_3^(m) <s t>; Z_3 from its two bounds (the lower one, so that a violation cannot be hidden by the upper one)
    for q in B:
        best = (-9, 0, 0)
        for (m, k, s), (v, e) in r.items():
            if s != ('ad' if q == 'at' else q): continue
            tw = (m >> bit(AX[k][0], AX[k][1])) & 1
            if q in ('ad', 'at') and tw != (q == 'at'): continue
            best = max(best, (v*Z[m][0], e, m))
        if best[0] > -9: x = best[0]-B[q]; bad += x > 4*best[1]; soft += x > 0; out.append('%s %.4f(%.0f)<=%.4f' % (q, best[0], 1e4*best[1], B[q]))
    print('b = %s (largest over the twists and the orders of the axes; error in 1e-4):' % bb)
    for i in range(0, len(out), 6): print('   ', ' '.join(out[i:i+6]))
    for q in ('tt', 'stair'): z = max((v*Z[m][0], e) for (m, k, s), (v, e) in r.items() if s == q); print('    square of the %s: %.4f(%.0f), straight string %.4f, bound used %.4f' % ({'tt': 'deformed string', 'stair': 'staircase'}[q], z[0], 1e4*z[1], max(v*Z[m][0] for (m, k, s), (v, e) in r.items() if s == 'LL'), B['LL']))
    if bb != '1.70':
        for m in masks:
            for k in (0, 2, 4):
                ax = AX[k]; t = [m >> bit(ax[0], ax[1]) & 1, m >> bit(ax[0], ax[2]) & 1, m >> bit(ax[1], ax[2]) & 1]; l, h = map(f, C.S[t[0]].plaq(t[1], t[2])); v = (r[m, k, 'plaq'][0]+r[m, k+1, 'plaq'][0])/2; e = r[m, k, 'plaq'][1]
                ok = l/Z[m][1]-4*e < v < h/Z[m][0]+4*e; bad += not ok; print('    plaquette, twists %d, plane %s%s: %.4f <= %.4f(%.0f) <= %.4f %s' % (m, *sorted(ax[:2]), l/Z[m][1], v, 1e4*e, h/Z[m][0], '' if ok else 'FAIL'), end='\n' if k == 4 else '')
print('RESULT compare2:', 'no violation' if not bad else '%d VIOLATIONS' % bad, '(%d values above a bound by less than 4 errors)' % soft)
