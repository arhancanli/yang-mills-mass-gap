# Entry by entry: every layer table of ilayer.c (exact 6j sums, weights from balls, proved radius) against the double precision table of ../layer.c;
# and block by block (norms over label sets, which do not depend on the basis) against second.c.    usage: tables.py b tmpdir ilayer kern.so layer second.so
import sys, os, subprocess
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); b, tmp, exe, kern, old, so = sys.argv[1:7]; import islice as I, second as S
I.setup(exe, kern); R = S.Run(b, so, 9, 10); bad = 0; os.makedirs(tmp, exist_ok=True)
def order(l): o = np.lexsort(l.T[::-1]); u, st = np.unique(l[o], axis=0, return_index=True); k = np.argsort(st); return o, st[k], u[k]
def norms(X, o, s): return np.sqrt(np.add.reduceat(np.add.reduceat((X**2)[np.ix_(o, o)], s, 0), s, 1))
for J, _, EM, _ in S.PATTERNS:
    lab, V, M, g, N = I.tables(2, 2, J, EM, 9, b, tmp); n = len(lab); f = os.path.join(tmp, 'o.bin'); subprocess.run([old, 'V', '2', '2', *map(str, J), str(EM), str(EM), '9', b, f], check=True, capture_output=True); h = open(f, 'rb'); lo = I.readst(h); I.readst(h); assert (lo == lab).all(); d = r = q = 0.; out = 0
    for p in range(8): O = np.fromfile(h, '<f8', n*n).reshape(n, n); e = np.abs(O-V[p]); rad = g*M[p//2]; d = max(d, float(e.max())); r = max(r, float(rad.max())); q = max(q, float((e/np.maximum(rad, 1e-300))[e > 0].max(initial=0.))); out += int((e > rad).sum()); del O, e, rad
    h.close(); os.remove(f); A = R.C if sum(J) == 0 else R.lib.mk(J, EM); W = R.VC if sum(J) == 0 else R.lib.fuse(A, A, R.D, R.X, sym=True); o1, s1, u1 = order(lab); o2, s2, u2 = order(A.l); assert (u1 == u2).all()
    w = max(float(np.abs(norms(V[p], o1, s1)-norms(W[:, :, p], o2, s2)).max()) for p in range(8)); bad += out+(w > 1e-11)
    print('b %s, outer spins %s, E <= %d: 8 tables %d x %d; proved radius at most %.1e; old table: largest difference %.1e, largest difference/radius %.2g, outside %d; second program: %d x %d label blocks, largest difference of the norms %.1e' % (b, S.name(J), EM, n, n, r, d, q, out, len(s1), len(s1), w), flush=True); del V, M, W
print('RESULT tables b = %s: %s' % (b, 'old tables inside the enclosures, second program agrees' if not bad else '%d OUTSIDE' % bad)); sys.exit(1 if bad else 0)
