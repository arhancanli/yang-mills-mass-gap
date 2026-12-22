"""Referee 1, independent of Lean and of ../../referee-definitions/test_defs.py.
A. LITERAL sums of the Lean definitions of section 1 (next, plaquette, wilsonAction, Z) for S_3 (N = 2) and Z_3
   on boxes with sides 1 and 2, against the transfer kernel and against permuted boxes.
B. Z_2: gauge-invariant transfer matrix written in closed electric flux loops (dimension 2^(links-sites+1)).
   Trace formula, nonnegative weights, symmetry of Z on boxes up to 3x3x2x2, Newton recursion = e_k.
C. The implication of Theorem 1 at L = 1 on transverse sides 2^3 for all beta on a grid.
Weight convention: exp(-beta sum_p (1 - Re tr rho(U_p)/N)).  Run: python -I numeric.py  (about a minute)
"""
import itertools, math, sys, time
import numpy as np
t0 = time.time(); BAD = []
def rep(name, a, b, tol=1e-9):
    d = abs(a - b) / max(abs(b), 1e-300); ok = d < tol
    if not ok: BAD.append(name)
    print(f"{'ok ' if ok else 'BAD'} {name:58s} {a:.12g}  {b:.12g}  reldiff {d:.1e}")

# ---------------------------------------------------------------- A
def group(m):
    m = [np.array(a, complex) for a in m]; ix = lambda M: next(i for i, a in enumerate(m) if np.allclose(a, M))
    return (np.array([[ix(a @ b) for b in m] for a in m]), np.array([ix(a.conj().T) for a in m]),
            np.array([np.trace(a).real for a in m]), m[0].shape[0])
c, s = -.5, math.sqrt(3) / 2; r = np.array([[c, -s], [s, c]]); f = np.diag([1, -1])
S3 = group([np.eye(2), r, r @ r, f, r @ f, r @ r @ f]); w = np.exp(2j * np.pi / 3); Z3 = group([[[1]], [[w]], [[w * w]]])
def literal(G, beta, n):
    mul, inv, tr, N = G; g = len(inv)
    sites = list(itertools.product(*map(range, n))); links = [(x, mu) for x in sites for mu in range(4)]
    nxt = lambda mu, x: tuple((x[i] + 1) % n[i] if i == mu else x[i] for i in range(4))
    k = np.arange(g ** len(links)); U = {}
    for l in links: k, d = np.divmod(k, g); U[l] = d.astype(np.int8)
    act = np.zeros(g ** len(links))
    for x in sites:
        for mu in range(4):
            for nu in range(mu + 1, 4):
                p = mul[mul[mul[U[x, mu], U[nxt(mu, x), nu]], inv[U[nxt(nu, x), mu]]], inv[U[x, nu]]]
                act += 1 - tr[p] / N
    return np.exp(-beta * act).mean()
def kernel111(G, beta):                       # slice = one site with three loops; K(x,y) = e^{-S(x)/2} avg_g ... e^{-S(y)/2}
    mul, inv, tr, N = G; g = len(inv); X = list(itertools.product(range(g), repeat=3)); sl = np.zeros(len(X))
    for i, x in enumerate(X):
        for a, b in ((0, 1), (0, 2), (1, 2)):
            sl[i] += 1 - tr[mul[mul[mul[x[a], x[b]], inv[x[a]]], inv[x[b]]]] / N
    W = np.exp(-beta * (1 - tr / N)); A = np.array(X); K = 0
    for h in range(g):
        P = 1
        for l in range(3): P = P * W[mul[np.ix_(range(g), range(g))][A[:, l][:, None], inv[mul[mul[h, A[:, l]], inv[h]]][None, :]]]
        K = K + P / g
    e = np.exp(-beta * sl / 2); return e[:, None] * K * e[None, :] / len(X)
for nm, G in (("S3", S3), ("Z3", Z3)):
    for be in (0.4, 1.7):
        ev = np.linalg.eigvalsh(kernel111(G, be)); mn = ev.min()
        if mn < -1e-12: BAD.append("negative weight")
        rep(f"{nm} beta={be} Z(1,1,1,1) = sum x_i   (min weight {mn:.0e})", literal(G, be, (1, 1, 1, 1)), ev.sum())
        z = literal(G, be, (2, 1, 1, 1)); rep(f"{nm} beta={be} Z(2,1,1,1) = sum x_i^2", z, (ev ** 2).sum())
        rep(f"{nm} beta={be} Z(1,2,1,1) = Z(2,1,1,1)", literal(G, be, (1, 2, 1, 1)), z)
# U(1), weights known in closed form: Z(T,1,1,1) = (sum_n (e^-b I_n(b))^T)^3; plaquettes of a one-site slice are trivial
def I(n, b): t = (np.arange(4096) + .5) * 2 * np.pi / 4096; return float((np.exp(b * np.cos(t)) * np.cos(n * t)).mean())
for be in (0.7, 2.0):
    q = np.array([math.exp(-be) * I(n, be) for n in range(-30, 31)])
    rep(f"U(1) beta={be} Z(1,1,1,1) = 1", (q.sum()) ** 3, 1.0)
    # literal (2,1,1,1): the two (0,k) plaquettes are U(x+e0,k)/U(x,k) and its inverse, so Z = (int exp(-2b(1-cos)))^3
    rep(f"U(1) beta={be} Z(2,1,1,1)", (q ** 2).sum() ** 3, (math.exp(-2 * be) * I(0, 2 * be)) ** 3)

# ---------------------------------------------------------------- B: Z_2
def fwht(v):                                  # unnormalised, blocks of 5 bits
    n = v.size.bit_length() - 1; v = v.reshape(-1); done = 0
    while done < n:
        m = min(5, n - done); H = np.array([[1.0]])
        for _ in range(m): H = np.block([[H, H], [H, -H]])
        v = (v.reshape(1 << m, -1).T @ H).reshape(-1); done += m     # moves the block to the end; after n bits order is restored
    return v
class Slice:
    """Transverse box w. Gauge-invariant functions of the spatial links = functions of c = links - sites + 1 holonomies."""
    def __init__(S, w):
        sites = list(itertools.product(*map(range, w))); ix = {x: i for i, x in enumerate(sites)}
        up = lambda x, k: tuple((x[i] + (i == k)) % w[i] for i in range(3))
        links = [(x, k) for x in sites for k in range(3)]; li = {l: i for i, l in enumerate(links)}
        ends = [(ix[x], ix[up(x, k)]) for x, k in links]
        path = {0: 0}; tree = set(); grow = True                                  # path[v] = bit mask of tree links from 0 to v
        while grow:
            grow = False
            for l, (a, b) in enumerate(ends):
                for p, q in ((a, b), (b, a)):
                    if p in path and q not in path: path[q] = path[p] ^ (1 << l); tree.add(l); grow = True
        S.free = [l for l in range(len(links)) if l not in tree]; S.c = len(S.free); S.w = w; S.nl = len(links)
        cyc = [(1 << l) ^ path[ends[l][0]] ^ path[ends[l][1]] for l in S.free]     # basis of closed loops
        S.len = np.zeros(1 << S.c, np.uint8)                                      # number of links of each closed loop
        idx = np.arange(1 << S.c, dtype=np.int64)
        for l in range(len(links)):                                              # parity of link l in the loop sum
            m = sum(1 << j for j, cy in enumerate(cyc) if cy >> l & 1); S.len += (np.bitwise_count(idx & m) & 1).astype(np.uint8)
        # tree gauge: links of the tree are 1, the j-th free link is bit j; plaquette = parity of its free links
        S.frus = np.zeros(1 << S.c, np.uint8); fr = {l: j for j, l in enumerate(S.free)}; S.np = 0
        for x in sites:
            for a in range(3):
                for b in range(a + 1, 3):
                    m = 0
                    for l in (li[x, a], li[up(x, a), b], li[up(x, b), a], li[x, b]): m ^= (1 << fr[l]) if l in fr else 0
                    S.frus += (np.bitwise_count(idx & m) & 1).astype(np.uint8); S.np += 1
        S.sites = len(sites)
    def set(S, be):
        S.D = np.exp(-2 * be * np.arange(S.np + 1))[S.frus]                       # slice weight e^{-beta(1-sigma_p)}
        S.L = (math.exp(-be) * math.cosh(be)) ** S.nl * np.power(math.tanh(be), np.arange(S.nl + 1))[S.len]
    def tr1(S): return S.D.mean() * S.L.sum()
    def tr2(S):                                                                   # sum_{z,z'} L L' |D^(z+z')|^2 / 4^c
        h = fwht(S.D) / S.D.size; h2 = fwht(h * h); l = fwht(S.L.astype(float)); return float((h2 * l * l).sum() / S.D.size)
    def top(S, it=60, tol=1e-13):
        r = np.sqrt(S.D); v = r / np.linalg.norm(r); old = 0
        for _ in range(it):
            u = r * fwht(S.L * fwht(r * v)) / r.size; lam = float(v @ u); v = u / np.linalg.norm(u)
            if abs(lam - old) < tol * lam: break
            old = lam
        return lam
    def full(S):
        n = S.D.size; H = np.array([[1.0]])
        for _ in range(S.c): H = np.block([[H, H], [H, -H]])
        r = np.sqrt(S.D); return np.linalg.eigvalsh(r[:, None] * ((H * S.L) @ H / n) * r[None, :])[::-1]
def lit2(be, n): return literal(group([[[1]], [[-1]]]), be, n)
sl = {w: Slice(w) for w in ((1, 1, 1), (2, 1, 1), (2, 2, 1), (3, 2, 1), (2, 2, 2))}
for be in (0.15, 0.6):
    for S in sl.values(): S.set(be)
    ev = {w: sl[w].full() for w in ((1, 1, 1), (2, 1, 1), (2, 2, 1))}
    print(f"Z2 beta={be}: smallest weights {[float(f'{e[-1]:.1e}') for e in ev.values()]}  (all >= 0: {all(e[-1] > -1e-14 for e in ev.values())})")
    if min(e[-1] for e in ev.values()) < -1e-14: BAD.append("neg")
    rep(f"Z2 {be} literal Z(2,2,1,1) = Tr T^2 on (2,1,1)", lit2(be, (2, 2, 1, 1)), (ev[2, 1, 1] ** 2).sum())
    rep(f"Z2 {be} literal Z(1,2,2,1) = Tr T on (2,2,1)", lit2(be, (1, 2, 2, 1)), ev[2, 2, 1].sum())
    rep(f"Z2 {be} Z(2;2,2,1) = Z(1;2,2,2)", (ev[2, 2, 1] ** 2).sum(), sl[2, 2, 2].tr1())
    rep(f"Z2 {be} Z(3;2,2,1) = Z(2;3,2,1)", (ev[2, 2, 1] ** 3).sum(), sl[3, 2, 1].tr2())
    rep(f"Z2 {be} Z(3;2,1,1) = Z(1;3,2,1)", (ev[2, 1, 1] ** 3).sum(), sl[3, 2, 1].tr1())
    p = [0] + [(ev[2, 2, 1] ** T).sum() for T in (1, 2, 3)]; e = np.poly(ev[2, 2, 1])
    rep("   newton p 2 = e_2", (p[1] ** 2 - p[2]) / 2, e[2]); rep("   newton p 3 = -e_3 of prod(z - x_i)", (p[1] ** 3 - 3 * p[1] * p[2] + 2 * p[3]) / 6, -e[3], 1e-6)

# ---------------------------------------------------------------- C: Theorem 1 at L = 1, k = 0
print("Z2, L = 1.  P(1) = 2 log Z(1;2,2,2) - log Z(2;2,2,2);  D(1) = 16 log Z(1,1,1,1) - log Z(2;2,2,2) = -log Z(2;2,2,2)")
print("  beta      P(1)       test    tail(T=1)=sum_{i>=2} x_i/x_1   bound 0.9891/90=0.01099   x_2/x_1 <= tail <= e^-0.0109")
S = sl[2, 2, 2]
for be in (1 / 8832, .01, .05, .08, .1, .11, .12, .15, .2, .3, .44, .6, 1., 1.5):
    S.set(be); z1, z2 = S.tr1(), S.tr2(); P = 2 * math.log(z1) - math.log(z2); lam = S.top(); tail = z1 / lam - 1
    test = P <= 1 / 46; good = (not test) or (tail <= .9891 / 90 and tail <= math.exp(-.0109))
    if not good: BAD.append(f"implication at {be}")
    print(f"  {be:<9.5g} {P:<10.4g} {str(test):6s} {tail:<12.5g} {'conclusion holds' if good and test else ('no claim' if not test else 'VIOLATED')}   D(1) = {-math.log(z2):.4g}")
lo, hi = .01, .05
for _ in range(25):
    m = (lo + hi) / 2; S.set(m); lo, hi = (m, hi) if 2 * math.log(S.tr1()) - math.log(S.tr2()) <= 1 / 46 else (lo, m)
S.set(lo); print(f"largest beta with P(1) <= 1/46 on this branch: {lo:.5f} (1/8832 = {1/8832:.5f});  tail there {S.tr1()/S.top()-1:.5f}  bound {.9891/90:.5f}")
# ---------------------------------------------------------------- D: a transverse box that is not a cube, sides (3,2,2)
if "shape" in sys.argv:                                                         # 2^25 states, about 1.5 GB
    print("Z2, L = 1, transverse (3,2,2): all sides in [2L, 8L], so for T >= 2 the sum over i >= 2 is claimed <= 0.9891^2 = 0.97832")
    S = Slice((3, 2, 2)); be = .03; S.set(be); S.D = S.D.astype(np.float32); S.L = S.L.astype(np.float32); del S.len, S.frus
    z1 = float(S.D.mean(dtype=float) * S.L.sum(dtype=float)); lam = S.top(6, 1e-6); tail = z1 / lam - 1
    sl[2, 2, 2].set(be); P = 2 * math.log(sl[2, 2, 2].tr1()) - math.log(sl[2, 2, 2].tr2())
    print(f"  beta = {be}: P(1) = {P:.5f} (test {P <= 1/46});  Z(1;3,2,2)/x_1 - 1 = {tail:.5f}, which bounds x_2/x_1 (claimed <= e^-0.0109 = {math.exp(-.0109):.5f}) and the sum at T = 2")
    if not (P <= 1/46 and tail <= .97): BAD.append("shape")
# ---------------------------------------------------------------- E: constants of the q-level test
print("q-level test: r = e_(q+1)/Z^(q+1) must be below tau = (2q)^-(q+1) A^-6 on all w in {1..B}^3 (log10 tau; boxes up to permutation)")
for q, K in ((1, 2), (2, 10), (3, 51)):
    row = []
    for nm, B, lA in (("paper", max(q + K - 1, 8 * q), 0), ("Lean ", q + (q + 1) ** (q + 1) - 1, math.log10(q + 1))):
        lA += math.log10(3) + B * math.log10(9) + (q + 1) * math.log10(2 * q * (q + 1))
        row.append(f"{nm} B={B:<4d} log10 A={lA:7.2f} log10 tau={-(q+1)*math.log10(2*q) - 6*lA:9.2f} boxes={math.comb(B+2,3)}")
    print(f"  q={q}: " + "  |  ".join(row))
print("RESULT", "ALL AS EXPECTED" if not BAD else "FAILED " + "; ".join(BAD), f"time {time.time()-t0:.0f}s")
