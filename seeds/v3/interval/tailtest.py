# Does the second program notice a missing factor d_p^(1/2) in the tail bound |error of W_0t| <= d_p^(1/2) (tau_a tau_b)^(1/2)?  (The referee's tests did not.)
# Part 1: the bound of the program against the error of a small cut, t = (a, a; p).  It holds, but it is 6 to 14 times too large, so this part CANNOT see the factor (first version of this test).
# Part 2, sharp: the overlap of a loop with vertical links is compared with the same loop seen along another axis (closed pattern, or another pattern), a reference that does not contain this d_p;
#   tau is replaced by the sum of the missing terms themselves.  Then error = bound up to the terms above the largest cut; without d_p^(1/2) the bound fails by the factor d_p^(1/2).
# usage: tailtest.py second.so
import sys, os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import second as S
bad = dull = num = 0
def at(A, lab): i = np.nonzero((A.l == np.array(lab)).all(1))[0]; assert len(i) == 1; return int(i[0])
def W(p, a, b, e=99, C=None): k = np.ones(p.n, bool) if e == 99 else p.A.E[p.I]+C.E[p.I1] <= e; return float(np.sqrt(p.dj)*np.sum((p.kk*p.x[0][:, a]*p.x[0][:, b])[k]))
for b in ('0.5', '0.91'):
    R = S.Run(b, sys.argv[1], 9, 10); C = R.C; P = {J: R.pattern(J, EM, e) for J, _, EM, e in S.PATTERNS}; c0 = P[0, 0, 0, 0]; px, pd, p2 = (P[J] for J in ((1, 1, 0, 0), (1, 0, 0, 1), (2, 0, 0, 0)))
    for J, _, EM, e1 in S.PATTERNS[1:]:
        full = P[J]; best = 0.
        for e in range(int(full.A.E.min())+(e1-int(full.A.E.min())) % 2, e1, 2):
            p = R.pattern(J, EM, e)
            for tw in (0, 1): d = [np.sqrt(q.dj)*np.sum(q.kk[:, None]*q.x[tw]**2, axis=0) for q in (full, p)]; best = max(best, float(((d[0]-d[1])/(np.sqrt(p.dj)*p.tau[tw])).max()))
        bad += best > 1; print('b %s part 1, outer spins %s, d_p = %d: largest error/bound %.3f' % (b, S.name(J), full.dj, best), flush=True)
    # links: 0..3 = x-links (0,0) (1,0) (0,1) (1,1), 4..7 = y-links
    ref = [('vertical plaquette, against the plaquette of a layer', px, at(px.A, (1, 0, 0, 0, 0, 0, 0, 0)), abs(W(c0, at(C, (1, 0, 1, 0, 1, 1, 0, 0)), 0))),
           ('bent hexagon, against outer spins 1100 with paths of 1 and 3 links', pd, at(pd.A, (1, 0, 0, 0, 0, 1, 0, 0)), abs(W(px, at(px.A, (1, 0, 0, 0, 0, 0, 0, 0)), at(px.A, (0, 0, 1, 0, 1, 1, 0, 0))))),
           ('two strings joined by a link of spin 1, against the layer', p2, at(p2.A, (1, 1, 0, 0, 0, 0, 0, 0)), abs(W(c0, at(C, (1, 1, 1, 1, 2, 0, 0, 0)), 0)))]
    for n, p, a, w in ref:
        top = p.A.E[p.I]+C.E[p.I1]
        for e in sorted(set(int(y) for y in top))[:3]:
            miss = float(np.sum((p.kk*p.x[0][:, a]**2)[top > e])); err = w-W(p, a, a, e, C); q = err/(np.sqrt(p.dj)*(miss+p.tau[0][a])); plain = err/(miss+p.tau[0][a]); num += 1; bad += not q <= 1+1e-9; dull += not plain > 1
            print('b %s part 2, %s, d_p = %d, cut %d: overlap %.6f, error/bound %.4f; without d_p^(1/2) %.4f %s' % (b, n, p.dj, e, w, q, plain, 'REJECTED as it must be' if plain > 1 else 'not noticed'), flush=True)
        print('b %s        full cut against the reference: difference %.1e, stated error %.1e' % (b, abs(w-W(p, a, a)), np.sqrt(p.dj)*p.tau[0][a])); bad += abs(w-W(p, a, a)) > np.sqrt(p.dj)*p.tau[0][a]+1e-9
print('RESULT tail test: %d violations of the bound (part 1, %d sharp cases, full cut); the planted bound without d_p^(1/2) is not noticed in %d of the %d sharp cases' % (bad, num, dull, num)); sys.exit(1 if bad else 0)
