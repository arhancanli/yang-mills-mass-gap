# Referee program 1 for INDEPENDENCE.md: Theorem 1, Corollary 1, Proposition 2 and section 6 on finite non-abelian groups.
# Method (different from the author's transfer matrices): direct sum over ALL link configurations, stored as an
# integer histogram of the conjugacy classes of all plaquettes; every partition function is a contraction of it.
# Run: python -I ref_groups.py     exact integers where stated, otherwise double precision
import numpy as np, itertools, time
from fractions import Fraction as Fr
from scipy.optimize import linprog
T0 = time.time(); rng = np.random.default_rng(2026); fails = 0
def out(ok, s):
    global fails; fails += (not ok); print(("ok    " if ok else "FAIL  ") + s, flush=True)
def planted(caught, s): out(caught, "[planted, must be refused] " + s)

class Group:
    def __init__(s, name, els, mulf, clsf, chars):
        s.name = name; s.n = len(els); ix = {e: i for i, e in enumerate(els)}
        s.mul = np.array([[ix[mulf(a, b)] for b in els] for a in els], dtype=np.int16)
        e = [i for i in range(s.n) if s.mul[i, i] == i][0]; s.inv = np.argmax(s.mul == e, axis=1); s.e = e
        s.cls = np.array([clsf(x) for x in els]); s.nc = s.cls.max() + 1; s.size = np.bincount(s.cls)
        ch = np.array(chars, float); s.d = ch[:, s.cls[e]].round().astype(int); s.nch = ch / s.d[:, None]   # chi_r/d_r on classes
        G = (ch * s.size) @ ch.T / s.n; assert np.allclose(G, np.eye(len(ch))), name
        assert (s.cls[s.inv] == s.cls).all()
        s.B = s.nch * (s.d ** 2)[:, None]                                         # values = coeff @ B
    def hat(s, w): return s.nch @ (w * s.size) / s.n
def perm_group(n, even):
    P = [p for p in itertools.permutations(range(n)) if not even or sum(p[i] > p[j] for i in range(n) for j in range(i + 1, n)) % 2 == 0]
    return P, lambda a, b: tuple(a[b[i]] for i in range(n))
def cyc(p):
    seen = set(); t = []
    for i in range(len(p)):
        if i in seen: continue
        k = 0; j = i
        while j not in seen: seen.add(j); j = p[j]; k += 1
        t.append(k)
    return tuple(sorted(t))
P3, m3 = perm_group(3, 0); S3 = Group("S3", P3, m3, lambda p: {(1, 1, 1): 0, (1, 2): 1, (3,): 2}[cyc(p)], [[1, 1, 1], [1, -1, 1], [2, 0, -1]])
P4, m4 = perm_group(4, 0); S4 = Group("S4", P4, m4, lambda p: {(1, 1, 1, 1): 0, (1, 1, 2): 1, (2, 2): 2, (1, 3): 3, (4,): 4}[cyc(p)],
    [[1, 1, 1, 1, 1], [1, -1, 1, 1, -1], [2, 0, 2, -1, 0], [3, 1, -1, 0, -1], [3, -1, -1, 0, 1]])
P5, m5 = perm_group(5, 1); g5 = (1, 2, 3, 4, 0); ip = lambda p: tuple(sorted(range(5), key=lambda i: p[i])); A5a = {m5(m5(h, g5), ip(h)) for h in P5}
gr = (1 + 5 ** .5) / 2; A5 = Group("A5", P5, m5, lambda p: {(1,) * 5: 0, (1, 2, 2): 1, (1, 1, 3): 2}.get(cyc(p), 3 if p in A5a else 4),
    [[1, 1, 1, 1, 1], [3, -1, 0, gr, 1 - gr], [3, -1, 0, 1 - gr, gr], [4, 0, 1, -1, -1], [5, 1, -1, 0, 0]])
def qmul(a, b): return (a[0]*b[0]-a[1]*b[1]-a[2]*b[2]-a[3]*b[3], a[0]*b[1]+a[1]*b[0]+a[2]*b[3]-a[3]*b[2], a[0]*b[2]-a[1]*b[3]+a[2]*b[0]+a[3]*b[1], a[0]*b[3]+a[1]*b[2]-a[2]*b[1]+a[3]*b[0])
Qe = [tuple(s * (i == k) for i in range(4)) for k in range(4) for s in (1, -1)]
Q8 = Group("Q8", Qe, qmul, lambda q: 0 if q[0] == 1 else 1 if q[0] == -1 else 1 + [abs(x) for x in q].index(1), [[1, 1, 1, 1, 1], [1, 1, 1, -1, -1], [1, 1, -1, 1, -1], [1, 1, -1, -1, 1], [2, -2, 0, 0, 0]])

def torus(G, sides):
    """integer histogram of the plaquette classes on a torus, tree links set to 1 by a gauge choice"""
    d = len(sides); sites = list(itertools.product(*[range(k) for k in sides])); L = {(x, m): None for x in sites for m in range(d)}
    step = lambda x, m: tuple((c + (i == m)) % sides[i] for i, c in enumerate(x))
    reach = {sites[0]}; tree = set()                                                 # spanning tree, breadth first
    while len(reach) < len(sites):
        for (x, m) in L:
            y = step(x, m)
            if (x in reach) != (y in reach): tree.add((x, m)); reach |= {x, y}
    free = [l for l in L if l not in tree]; k = len(free); N = G.n ** k; code = np.arange(N, dtype=np.int64); val = {}
    for l in L:
        if l in tree: val[l] = None
        else: val[l] = (code % G.n).astype(np.int16); code = code // G.n
    key = np.zeros(N, dtype=np.int64); pl = []
    def mu(a, b): return b if a is None else a if b is None else G.mul[a, b]
    def iv(a): return None if a is None else G.inv[a].astype(np.int16)
    for x in sites:
        for m in range(d):
            for v in range(m + 1, d):
                u = mu(mu(val[(x, m)], val[(step(x, m), v)]), mu(iv(val[(step(x, v), m)]), iv(val[(x, v)])))
                key = key * G.nc + (G.cls[G.e] if u is None else G.cls[u]); pl.append((x, m, v))
    H = np.bincount(key, minlength=G.nc ** len(pl)).reshape((G.nc,) * len(pl)); return H, N, pl
def contract(H, vs, skip=None):
    A = H.astype(float) if H.dtype != object else H; k = 0
    for i, v in enumerate(vs):                                                       # always contract the first remaining axis
        if i == skip: A = np.moveaxis(A, 0, -1); continue
        A = np.tensordot(v, A, axes=(0, 0))
    return A
cases = [(S3, (2, 1, 1)), (Q8, (2, 1, 1)), (S3, (2, 2, 1)), (S4, (1, 1, 1)), (A5, (1, 1, 1)), (S4, (2, 1, 1)), (S3, (1, 1, 1, 1)), (S3, (3, 1, 1)), (S3, (2, 1, 1, 1))]
data = {}
for G, sd in cases: data[(G.name, sd)] = (G, sd) + torus(G, sd)
print("tori:", ", ".join(f"{g} {'x'.join(map(str, s))}: {v[3]} configurations, {len(v[4])} plaquettes" for (g, s), v in data.items()))

def kappa(G):
    while True:
        c = rng.random(len(G.d)) ** rng.choice([.3, 1, 3]); c[0] = 1; w = c @ G.B
        if w.min() >= 0: return c, w
# 1. Theorem 1: random non-negative weights, largest-ratio constant; planted: ratio at the trivial representation
tot = 0
for key, (G, sd, H, N, pl) in data.items():
    worst = 0; viol = 0; cutmax = 0
    for tr in range(60):
        c, k = kappa(G); e = 10 ** rng.uniform(-2, .5); ws = [np.maximum(0, k + e * k.max() * rng.normal(size=G.nc)) * (rng.random(G.nc) > .15 * (tr % 2)) for _ in pl]
        if any(w.sum() == 0 for w in ws) or c.min() < 1e-6: continue
        Zk = contract(H, [k] * len(pl)); Z = contract(H, ws); r = [np.abs(G.hat(w)) / c for w in ws]
        worst = max(worst, Z / (Zk * np.prod([x.max() for x in r]))); viol += Z > Zk * np.prod([x[0] for x in r]) * (1 + 1e-9)
        cut = [np.ones(G.nc) if rng.random() < .5 else k for _ in pl]; cutmax = max(cutmax, contract(H, cut) / Zk)
    tot += viol
    out(worst <= 1 + 1e-10 and cutmax <= 1 + 1e-10, f"Theorem 1, {key[0]} on {'x'.join(map(str, sd))}: largest Z[w]/(prod C_p Z[kappa]) = {worst:.4f}; Corollary 1: largest Z(cut)/Z = {cutmax:.4f}")
planted(tot > 0, f"constant = ratio at the trivial representation: violated {tot} times")
# 2. kappa not of positive type: cutting raises Z (exact fractions)
G, sd, H, N, pl = data[("S3", (3, 1, 1))]; k = [Fr(1, 20), Fr(19, 10), Fr(1, 20)]; Ho = H.astype(object)
one = [Fr(1)] * 3; tm = [i for i, (x, m, v) in enumerate(pl) if m == 0 and x[0] == 0]
Z = contract(Ho, [np.array(k, object)] * len(pl)); avg = sum(a * int(b) for a, b in zip(k, G.size)) / 6
Zc = contract(Ho, [np.array(one if i in tm else k, object) for i in range(len(pl))]) * avg ** len(tm)
planted(Zc > Z, f"Corollary 1 without positive type (S3, 3x1x1, one time step cut): exact ratio Z(cut)/Z = {float(Zc / Z):.3f}")
# 2b. raising couplings: the bound with the trivial ratio is reversed (S3, weight exp(-b(1-chi/2)))
G, sd, H, N, pl = data[("S3", (2, 1, 1))]; hz = lambda b: contract(H, [np.exp(-b * (1 - G.nch[2])) / G.hat(np.exp(-b * (1 - G.nch[2])))[0]] * len(pl)); v = [hz(b) for b in np.linspace(0, 12, 61)]
out(min(np.diff(v)) > 0, "S3: Z/zeta^plaquettes increases with b, so E e^(-nu S) >= prod zeta(b+nu)/zeta(b)"); planted(hz(3.) / hz(2.) > 1 + 1e-6, f"E e^(-S) <= prod zeta(b+1)/zeta(b) at b = 2: ratio {hz(3.)/hz(2.):.3f}")
# 3. reference that depends on the position: search for a plaquette whose removal RAISES Z (all weights of positive type, >= 0)
def lp(G, g):                                                                        # minimise g.values over the admissible weights
    co = G.B @ g; r = linprog(co[1:], A_ub=-G.B[1:].T, b_ub=np.ones(G.nc), bounds=[(0, 1)] * (len(co) - 1), method="highs"); c = np.r_[1., r.x]; return np.clip(c @ G.B, 0, None), c
found = []
for key, (G, sd, H, N, pl) in data.items():
    best = (1, None); t1 = time.time()
    for tr in range(200):
        if time.time() - t1 > 4: break
        p0 = rng.integers(len(pl)); r0 = rng.integers(1, len(G.d)); ws = [kappa(G)[1] for _ in pl]; ws[p0] = G.nch[r0]
        for sw in range(3):
            for q in rng.permutation(len(pl)):
                if q != p0: ws[q] = lp(G, contract(H, ws, skip=q) / N)[0]
        val = contract(H, ws) / N; Z0 = contract(H, [np.ones(G.nc) if i == p0 else w for i, w in enumerate(ws)]) / N
        if val / Z0 < best[0]: best = (val / Z0, (p0, r0, [w.copy() for w in ws]))
    print(f"      position-dependent weights, {key[0]} on {'x'.join(map(str, sd))}: smallest normalised coefficient of one plaquette against the rest: {best[0]:.2e}")
    if best[0] < -1e-6: found.append((best[0], key, best[1]))
if found:
    val, key, (p0, r0, ws) = min(found, key=lambda t: t[0]); G, sd, H, N, pl = data[key]
    # exact certificate: rational coefficients close to the optimum, weights made >= 0 exactly
    ratch = G.name in ("S3", "S4", "Q8")
    if ratch:
        Bx = [[Fr(int(round(G.B[r, c]))) for c in range(G.nc)] for r in range(len(G.d))]
        def rat(w):
            c = [Fr(float(x)).limit_denominator(60) for x in G.hat(w)]; c = [max(x, Fr(0)) for x in c]; c[0] = Fr(1); v = [sum(c[r] * Bx[r][k] for r in range(len(c))) for k in range(G.nc)]
            m = min(v)
            if m < 0: c = [c[0]] + [x / (1 - m) for x in c[1:]]; v = [sum(c[r] * Bx[r][k] for r in range(len(c))) for k in range(G.nc)]
            return v, c
        V = [rat(w) if i != p0 else None for i, w in enumerate(ws)]; lo = min(Bx[r0]); tt = min(Fr(1), Fr(-1) / lo if lo < 0 else Fr(1))
        V[p0] = ([1 + tt * x for x in Bx[r0]], [Fr(1)] + [tt if r == r0 else Fr(0) for r in range(1, len(G.d))])
        Ho = H.astype(object); Zf = contract(Ho, [np.array(v[0], object) for v in V]); Zc = contract(Ho, [np.array([Fr(1)] * G.nc if i == p0 else v[0], object) for i, v in enumerate(V)])
        ok = all(min(v[0]) >= 0 and min(v[1]) >= 0 and v[1][0] == 1 for v in V)
        out(ok and Zc > Zf, f"COUNTEREXAMPLE, exact: {G.name} on {'x'.join(map(str, sd))}, remove plaquette {pl[p0]}: Z(cut)/Z = {float(Zc / Zf):.6f}")
        for i, v in enumerate(V): print("        plaquette", pl[i], "coefficients", [str(x) for x in v[1]])
    else: print("      best negative case in floating point only:", key, val)
# 4. Proposition 2 by exact transfer matrices: S3, slice torus 1x1 (d = 3: two time-like plaquettes a step), weight exp(-b(1-chi/2))
G = S3; st = np.array(list(itertools.product(range(6), repeat=2))); mul, inv = G.mul, G.inv; bad = 0; sharp = 0
com = G.cls[mul[mul[st[:, 0], st[:, 1]], mul[inv[st[:, 0]], inv[st[:, 1]]]]]
Pi = np.zeros((36, 36))
for g in range(6):
    c = mul[mul[g, st], inv[g]]; Pi[np.arange(36), c[:, 0] * 6 + c[:, 1]] += 1 / 6
for b in (.3, 1., 3., 8.):
    s = 1 - G.nch[2]; w = np.exp(-b * s); ze = G.hat(w)[0]; C1 = (w / ze)[G.cls[mul[:, inv]]] / 6; Ds = s[G.cls[mul[:, inv]]]
    K = np.kron(C1, C1); M = (w / ze)[com]; T = Pi @ (K * M[None, :]); lam = np.max(np.linalg.eigvals(T).real)
    dK = np.kron(C1 * Ds, C1)
    for TT in (1, 2, 3, 5):
        Tm = np.linalg.matrix_power(T, TT - 1); Z = np.trace(Tm @ T); sb = np.trace(Tm @ Pi @ (dK * M[None, :])) / Z
        lhs = Z / lam ** TT; rhs = (ze * np.exp(b * sb)) ** (-2); bad += lhs > rhs * (1 + 1e-10); sharp = max(sharp, np.log(lhs) / np.log(rhs))
out(bad == 0, f"Proposition 2 (1 + t <= [zeta e^(b sbar)]^(-2)): 16 cases, largest log ratio {sharp:.3f}")
# 5. rectangles: 1 - W(k) <= k (1 - W(1)), two-dimensional representation of S3 on (n) x 1 x 1, matrix elements by hand
s3 = .75 ** .5; R = [np.eye(2)] * 6; rot = np.array([[-.5, -s3], [s3, -.5]]); fl = np.diag([1., -1.]); gen = {(0, 1, 2): np.eye(2), (1, 2, 0): rot, (0, 2, 1): fl}
ix = {p: i for i, p in enumerate(P3)}; rep = {ix[p]: m for p, m in gen.items()}
while len(rep) < 6:
    for a in list(rep):
        for b_ in list(rep): rep.setdefault(int(mul[a, b_]), rep[a] @ rep[b_])
b = 3.; w = np.exp(-b * (1 - G.nch[2])); C1 = w[G.cls[mul[:, inv]]] / 6; T = np.kron(C1, C1) * w[com][None, :]; n = 8; mp = np.linalg.matrix_power; W = []
for k in range(n + 1):
    W.append(sum(np.trace(Pi @ mp(T, n - k) @ np.diag([rep[a][i, j] for a in st[:, 0]]) @ mp(T, k) @ np.diag([rep[a][i, j] for a in st[:, 0]])) for i in range(2) for j in range(2)) / 2 / np.trace(Pi @ mp(T, n)))
W = np.array(W); out(all(1 - W[k] <= k * (1 - W[1]) + 1e-12 for k in range(n + 1)) and (np.diff(np.log(W), 2) >= -1e-12).all(), f"rectangle means W(0..4) = {W[:5].round(4)}: log-convex, 1 - W(k) <= k(1 - W(1))")
planted((1 - W[3]) > 1.2 * (1 - W[1]), f"1 - W(3) <= 1.2 (1 - W(1)): {(1 - W[3]) / (1 - W[1]):.3f}")
print(f"RESULT {'OK' if not fails else str(fails) + ' FAILED'}  {time.time() - T0:.0f} s")
