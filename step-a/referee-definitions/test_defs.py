"""Referee test of the Lean definitions finRotate/shift/plaq/chi/wilsonZ (transfer/Lattice.lean, Wilson.lean).
LITERAL  : line-by-line transcription of the Lean text, sum over all configurations.
INDEP-1  : (Z_2) closed-surface expansion from the cubical boundary map in doubled coordinates, no shift, no plaq.
INDEP-2  : Tr K^T, K = slice kernel with gauge average, geometry in doubled coordinates (any finite group).
PLANTED  : wrong transcriptions of plaq / of the pair sum, which must differ.
"""
import itertools, math, signal, time
signal.alarm(100)                                                      # never runs longer than this
import numpy as np
t0 = time.time(); BAD = []

# ---------- finite groups: multiplication table, inverse, Re tr rho, N ----------
def group(mats):
    mats = [np.array(m, complex) for m in mats]
    idx = lambda M: next(i for i, m in enumerate(mats) if np.allclose(m, M))
    mul = np.array([[idx(a @ b) for b in mats] for a in mats], np.uint8)
    inv = np.array([idx(a.conj().T) for a in mats], np.uint8)
    return mul, inv, np.array([np.trace(m).real for m in mats]), mats[0].shape[0]
Z2 = group([[[1]], [[-1]]])
w = np.exp(2j*np.pi/3)
Z3 = group([[[1]], [[w]], [[w*w]]])
c, s = -0.5, math.sqrt(3)/2
r = np.array([[c, -s], [s, c]]); f = np.array([[1, 0], [0, -1]])
S3 = group([np.eye(2), r, r@r, f, r@f, r@r@f])
I, J = np.array([[1j, 0], [0, -1j]]), np.array([[0, 1], [-1, 0]])
Q8 = group([np.eye(2), -np.eye(2), I, -I, J, -J, I@J, -I@J])          # subgroup of SU(2), N = 2

# ---------- LITERAL ----------
def finRotate(n, i): return i if n == 0 else (i + 1) % n               # Mathlib: finRotate (n+1) i = i + 1 in Fin (n+1)
def shift(n, mu, x): y = list(x); y[mu] = finRotate(n[mu], x[mu]); return tuple(y)
def Ioi(i): return [j for j in range(4) if i < j]
class _Inv:
    def __init__(s, t): s.t = t
    def __getitem__(s, a): return s.t.take(a)
def plaq(G, n, U, x, mu, nu, bug=None):
    g = len(G[1]); flat = G[0].ravel(); m = lambda a, b: flat.take(a * g + b)      # uint8 is enough: g*g <= 64
    inv = _Inv(G[1])
    if bug == 'noinv3':  return m(m(m(U[x, mu], U[shift(n, mu, x), nu]), U[shift(n, nu, x), mu]), inv[U[x, nu]])
    if bug == 'noshift': return m(m(m(U[x, mu], U[x, nu]), inv[U[shift(n, nu, x), mu]]), inv[U[x, nu]])
    if bug == 'order':   return m(m(m(U[x, mu], U[shift(n, mu, x), nu]), inv[U[x, nu]]), inv[U[shift(n, nu, x), mu]])
    return m(m(m(U[x, mu], U[shift(n, mu, x), nu]), inv[U[shift(n, nu, x), mu]]), inv[U[x, nu]])
CACHE = {}
def wilsonZ(G, beta, n, bug=None, chunk=1 << 16):
    key = (id(G), tuple(beta), tuple(n), bug)
    if key not in CACHE: CACHE[key] = _wilsonZ(G, beta, n, bug, chunk)
    return CACHE[key]
def _wilsonZ(G, beta, n, bug, chunk):
    chi, N, g = G[2], G[3], len(G[1])
    sites = list(itertools.product(*[range(k) for k in n])); links = [(x, mu) for x in sites for mu in range(4)]
    tot = g ** len(links); acc = np.zeros(len(beta))
    for a in range(0, tot, chunk):
        k = np.arange(a, min(tot, a + chunk), dtype=np.int64); U = {}
        for l in links: k, d = np.divmod(k, g); U[l] = d.astype(np.uint8)
        S = np.zeros(len(k))
        for x in sites:
            for i in range(4):
                for j in ([j for j in range(4) if j != i] if bug == 'pairs' else Ioi(i)):
                    S += 1 - chi[plaq(G, n, U, x, i, j, bug)] / N
        acc += [np.exp(-b * S).sum() for b in beta]
    return acc / tot                                                    # product of normalised Haar = mean

# ---------- INDEP-1: Z_2 surfaces. Cell = point of prod Z/(2 n_i); dimension = number of odd coordinates ----------
def cells(n, d): return [p for p in itertools.product(*[range(2*k) for k in n]) if sum(q & 1 for q in p) == d]
def faces(n, p):
    for i in range(4):
        if p[i] & 1:
            for e in (1, -1): q = list(p); q[i] = (q[i] + e) % (2*n[i]); yield tuple(q)
def popcount(a): return np.bitwise_count(a)
def span(vs):
    out = np.zeros(1, np.uint64)
    for v in vs: out = np.concatenate([out, out ^ np.uint64(v)])
    return out
def z2_surfaces(beta, n):
    E = {e: k for k, e in enumerate(cells(n, 1))}; P = cells(n, 2); rows = []
    for k, p in enumerate(P):
        b = 0
        for e in faces(n, p): b ^= 1 << E[e]                           # mod 2: double links and side-1 loops cancel
        rows.append((b, 1 << k))
    null, piv = [], {}
    for b, t in rows:
        while b:
            h = b.bit_length()
            if h not in piv: piv[h] = (b, t); break
            b ^= piv[h][0]; t ^= piv[h][1]
        else: null.append(t)
    lo, hi = span(null[:20]), span(null[20:]); H = np.zeros(len(P) + 1)
    for v in hi: H += np.bincount(popcount(lo ^ v), minlength=len(P) + 1)
    return np.array([(math.exp(-b)*math.cosh(b))**len(P) * sum(h * math.tanh(b)**k for k, h in enumerate(H)) for b in beta]), len(null)

# ---------- INDEP-2: Tr K^T. Slice = 3-dim torus in doubled coordinates, holonomy = walk along the boundary ----------
def kernel(G, beta, w3):
    mul, inv, chi, N = G; g = len(inv); m = lambda a, b: mul[a, b]
    cell = lambda d: [p for p in itertools.product(*[range(2*k) for k in w3]) if sum(q & 1 for q in p) == d]
    mv = lambda p, i, e: tuple((q + e) % (2*w3[a]) if a == i else q for a, q in enumerate(p))
    L, V = cell(1), cell(0); M = g ** len(L); X = {}; k = np.arange(M)
    for l in L: k, d = np.divmod(k, g); X[l] = d
    S = np.zeros(M)
    for p in cell(2):                                                   # walk round the square centred at p
        i, j = [a for a in range(3) if p[a] & 1]; h = np.zeros(M, int)
        for l, sg in ((mv(p, i, -1), 1), (mv(p, j, 1), 1), (mv(p, i, 1), -1), (mv(p, j, -1), -1)):  # up j, along i, down j, back i
            h = m(h, X[l] if sg > 0 else inv[X[l]])
        S += 1 - chi[h] / N
    K = np.zeros((M, M))
    for gs in itertools.product(range(g), repeat=len(V)):               # links in time direction: average over G^sites
        A = np.zeros((M, M)); gv = dict(zip(V, gs))
        for l in L:
            i = next(a for a in range(3) if l[a] & 1); y = m(m(gv[mv(l, i, -1)], X[l]), inv[gv[mv(l, i, 1)]])
            A += 1 - chi[mul[np.ix_(inv[X[l]], y)]] / N
        K += np.exp(-beta * A)
    e = np.exp(-beta * S / 2)
    return e[:, None] * (K / g ** len(V)) * e[None, :] / M              # /M: probability Haar on the slice
def traces(K, Ts):
    ev = np.linalg.eigvalsh((K + K.T) / 2); assert np.allclose(K, K.T); return ev, [float((ev ** T).sum()) for T in Ts]

def cmp(name, a, b, equal=True):
    d = float(np.max(np.abs(np.asarray(a) - np.asarray(b)) / np.abs(b))); ok = (d < 1e-10) if equal else (d > 1e-3)
    if not ok: BAD.append(name)
    print(f"{'ok ' if ok else 'BAD'} {name:62s} reldiff {d:.1e}  Z={np.round(np.atleast_1d(a), 6)}")

B = [0.3, 1.1]
print("--- Z_2: literal against closed surfaces")
for n in [(2,2,1,1), (1,2,1,2), (2,1,1,1), (1,1,1,1), (3,2,1,1)]:        # the last: 24 links, 1.6e7 configurations
    z = wilsonZ(Z2, B, n)
    ref, dim = z2_surfaces(B, n); cmp(f"Z2 {n} literal = surfaces (2^{dim} closed surfaces)", z, ref)
print("--- Z_2, 2x2x1x1: planted errors")
ref = z2_surfaces(B, (2,2,1,1))[0]
cmp("Z2 pair sum over all ordered pairs MUST DIFFER", wilsonZ(Z2, B, (2,2,1,1), 'pairs'), ref, False)
cmp("Z2 second link not shifted MUST DIFFER", wilsonZ(Z2, B, (2,2,1,1), 'noshift'), ref, False)
cmp("Z2 third link not inverted: Z_2 IS BLIND (equal)", wilsonZ(Z2, B, (2,2,1,1), 'noinv3'), ref, True)
print("--- transfer kernel: one spectrum, every time length; eigenvalues >= 0")
for name, G, w3, Ts in [("Z2", Z2, (2,1,1), (1,2,3)), ("Z2", Z2, (1,2,1), (1,2)), ("Z3", Z3, (1,1,1), (1,2,3)), ("S3", S3, (1,1,1), (1,2)), ("Q8", Q8, (1,1,1), (1,2))]:
    for q, b in enumerate(B):
        ev, tr = traces(kernel(G, b, w3), Ts)
        if ev[0] < -1e-12: BAD.append(name + ' negative eigenvalue')
        for T, x in zip(Ts, tr):
            cmp(f"{name} b={b} sides ({T};{w3}) literal = Tr K^T, min eig {ev[0]:.1e}", wilsonZ(G, B, (T,) + w3)[q], x)
print("--- nonabelian / complex: planted errors, and time along another axis")
s3 = traces(kernel(S3, 1.1, (1,1,1)), (2,))[1]; z3 = traces(kernel(Z3, 1.1, (1,1,1)), (2,))[1]
for n in [(1,2,1,1), (1,1,1,2)]: cmp(f"S3 {n} literal = same value on permuted axes", wilsonZ(S3, [1.1], n), s3)
cmp("S3 third link not inverted MUST DIFFER", wilsonZ(S3, [1.1], (2,1,1,1), 'noinv3'), s3, False)
cmp("S3 last two factors exchanged MUST DIFFER", wilsonZ(S3, [1.1], (2,1,1,1), 'order'), s3, False)
cmp("Z3 third link not inverted MUST DIFFER", wilsonZ(Z3, [1.1], (2,1,1,1), 'noinv3'), z3, False)
print(f"RESULT {'ALL AS EXPECTED' if not BAD else 'FAILED: ' + '; '.join(BAD)}  time {time.time()-t0:.0f}s")
