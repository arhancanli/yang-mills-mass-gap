# Splitting a layer table into independent pieces (any Linux or macOS machine, plain C, no network) and a checker that does not trust the workers.
# pieces.py plan n dir -- layer arguments (V ...)   writes dir/manifest.json;   pieces.py run k dir layer   computes piece k unless its file is already complete (checkpoint);
# pieces.py join dir out   checks and adds the pieces.
# Checks: all pieces present with the right size and checksum; every row in exactly one piece; V symmetric: <c|V|a> and <a|V|c> come from different pieces;
# Bessel: sum over c of <c|V|a>^2 <= pre <a|V(2b)|a>; exact value of <0|V|0> = sum u_n^4 from the Bessel functions.
import sys, os, json, hashlib, subprocess
import numpy as np
from mpmath import mp, besseli
def rows(f):
    h = open(f, 'rb'); st = []
    for _ in range(2): n, NL = (int(x) for x in np.fromfile(h, '<i4', 4)[:2]); st.append(np.fromfile(h, 'u1', n*NL).reshape(n, NL))
    return st, np.fromfile(h, '<f8').reshape(8, len(st[0]), len(st[1])), h
sha = lambda f: hashlib.sha256(open(f, 'rb').read()).hexdigest()
c, d = sys.argv[1], (sys.argv[3] if sys.argv[1] in ('plan', 'run') else sys.argv[2]); M = os.path.join(d, 'manifest.json'); P = lambda k: os.path.join(d, 'piece_%03d.bin' % k)
if c == 'plan': os.makedirs(d, exist_ok=True); json.dump(dict(n=int(sys.argv[2]), args=sys.argv[5:]), open(M, 'w')); print('manifest: %s pieces of layer %s' % (sys.argv[2], ' '.join(sys.argv[5:]))); sys.exit()
m = json.load(open(M))
if c == 'run':
    k = int(sys.argv[2]); f = P(k)
    if os.path.exists(f+'.sha') and open(f+'.sha').read() == sha(f): print('piece %d is complete' % k); sys.exit()
    r = subprocess.run([sys.argv[4]]+m['args']+[f+'.tmp'], env=dict(os.environ, LAYER_PART='%d/%d' % (k, m['n'])), capture_output=True, text=True)
    if r.returncode: raise SystemExit(r.stderr)
    os.rename(f+'.tmp', f); open(f+'.sha', 'w').write(sha(f)); print('piece %d: %s' % (k, r.stdout.strip())); sys.exit()
tot = None; seen = None
for k in range(m['n']):
    assert open(P(k)+'.sha').read() == sha(P(k)), 'checksum of piece %d' % k
    st, V, _ = rows(P(k)); use = (V[0] != 0).any(1)
    if tot is None: tot, seen, S = V.copy(), use.astype(int), st
    else: assert all((a == b).all() for a, b in zip(S, st)), 'states differ'; tot += V; seen += use
assert (seen == 1).all(), 'rows missing or double: %s' % np.nonzero(seen != 1)[0][:5]
n = min(len(S[0]), len(S[1])); asym = max(abs(tot[q][:n, :n]-tot[q][:n, :n].T).max() for q in range(8)); b = mp.mpf(m['args'][-1]); nf = S[0].shape[1]//2; u = lambda j, x: besseli(j+1, x)/besseli(1, x); c0 = lambda x: 2*besseli(1, x)/x; pre = float((c0(2*b)/c0(b)**2)**nf)
v0 = float(sum(u(j, b)**nf for j in range(12))); bes = max(float((tot[t][:, :n]**2).sum(0).__sub__(pre*(1+1e-6)*np.diag(tot[6+t][:n, :n])).max()) for t in (0, 1))
assert asym < 1e-12, 'not symmetric: %.1e' % asym; assert abs(tot[0][0, 0]-v0) < 1e-9, 'vacuum element'; assert bes <= 0, 'Bessel inequality'
np.save(sys.argv[3], tot); print('RESULT join: %d pieces, %d x %d, asymmetry %.1e, vacuum element %.12f (exact %.12f), Bessel inequality holds' % (m['n'], len(S[0]), len(S[1]), asym, tot[0][0, 0], v0))
