"""Independent check of referee1/REPORT.md 6.1 and 6.3 (classical limit b -> oo).

Cell [0,L]^4, fixed wall links (links lying in a face of the cell), interior links
integrated. For a pure-gauge wall W = g(x) g(y)^-1 the problem reduces to W = 1 with
the rotated field X'_l = g(y)^-1 X_l g(y). For g in {1, rotation taking Y to -Y} this is
abelian (one colour), and H_c / b -> min over the interior of Q(A) = sum_p w_p (dA)_p^2,
with A = X' on the wall links.
X_l = theta * (x_1 - L/2) * Y on direction-2 wall links (constant field strength
theta in the (1,2) plane, centred), theta = 1. The sign s(y) is +1 (flat wall in the
covariant frame), (-1)^{y_1} (the referee's proof), or (-1)^{y_1+y_2+y_3+y_4}.
Wall plaquettes: weight 1/2 per face they lie in (1/2, 1/4, ...), weight 1, or 0.
N = the value for s = +1 (the constant field). Prints Q/N. Solver: conjugate gradient
on the normal equations (numpy only).
"""
import numpy as np, itertools

def build(L):
    n = L + 1
    sites = np.array(list(itertools.product(range(n), repeat=4)))
    idx = lambda x: ((x[..., 0] * n + x[..., 1]) * n + x[..., 2]) * n + x[..., 3]
    links = []  # (site index, mu)
    lid = -np.ones((n ** 4, 4), dtype=np.int64)
    for mu in range(4):
        ok = sites[:, mu] < L
        for s in np.where(ok)[0]:
            lid[s, mu] = len(links); links.append((s, mu))
    links = np.array(links)
    ls = sites[links[:, 0]]; lmu = links[:, 1]
    # wall link: some nu != mu with x_nu in {0, L}
    onb = (sites == 0) | (sites == L)
    wall = np.array([any(onb[s, nu] for nu in range(4) if nu != mu) for s, mu in links])
    plaq = []; wts = {0: [], 1: []}
    for mu, nu in itertools.combinations(range(4), 2):
        ok = (sites[:, mu] < L) & (sites[:, nu] < L)
        for s in np.where(ok)[0]:
            x = sites[s]
            e_mu = np.eye(4, dtype=int)[mu]; e_nu = np.eye(4, dtype=int)[nu]
            l1 = lid[s, mu]; l2 = lid[idx(x + e_mu), nu]
            l3 = lid[idx(x + e_nu), mu]; l4 = lid[s, nu]
            k = sum(1 for r in range(4) if r not in (mu, nu) and x[r] in (0, L))
            plaq.append((l1, l2, l3, l4, mu, nu, k))
    plaq = np.array(plaq)
    return sites, links, ls, lmu, wall, plaq, idx

def solve(L, pattern, wall_weight):
    sites, links, ls, lmu, wall, plaq, idx = build(L)
    nl = len(links)
    k = plaq[:, 6]
    w = np.where(k == 0, 1.0, {1: 0.5 ** k, 0: 0.0 * k, 2: 1.0 + 0.0 * k}[wall_weight])
    # signed incidence: dA_p = A1 + A2 - A3 - A4
    rows = np.repeat(np.arange(len(plaq)), 4)
    cols = plaq[:, :4].ravel()
    sg = np.tile([1.0, 1.0, -1.0, -1.0], len(plaq))
    def D(a):
        return np.add.reduceat((sg * a[cols]), np.arange(0, len(cols), 4))
    def DT(v):
        out = np.zeros(nl); np.add.at(out, cols, sg * np.repeat(v, 4)); return out
    a = np.zeros(nl)
    y = ls + np.eye(4, dtype=int)[lmu]  # endpoint of each link
    if pattern == 'flat':
        s = np.ones(nl)
    elif pattern == 'alt1':
        s = (-1.0) ** y[:, 0]
    else:
        s = (-1.0) ** y.sum(1)
    sel = wall & (lmu == 1)
    a[sel] = (ls[sel, 0] - L / 2) * s[sel]
    free = ~wall
    def Aop(u):
        full = np.zeros(nl); full[free] = u
        return DT(w * D(full))[free]
    rhs = -DT(w * D(a))[free]
    u = np.zeros(free.sum()); r = rhs - Aop(u); p = r.copy(); rr = r @ r
    it = 0
    for it in range(5000):
        if rr == 0:
            break
        Ap = Aop(p); alpha = rr / (p @ Ap)
        u += alpha * p; r -= alpha * Ap; rn = r @ r
        if rn < 1e-24 * max(1.0, rhs @ rhs):
            break
        p = r + (rn / rr) * p; rr = rn
    full = a.copy(); full[free] = u
    dA = D(full)
    return (w * dA ** 2).sum(), it

print(f"{'L':>2} {'weights':>8} {'N/L^4':>7} {'alt x1':>8} {'alt all':>8} {'(alt x1)/L':>10}")
for L in (2, 3, 4, 5, 6, 8):
    for ww in (1, 2, 0):
        N, _ = solve(L, 'flat', ww)
        q1, _ = solve(L, 'alt1', ww)
        q2, _ = solve(L, 'altall', ww)
        print(f"{L:2d} {['none', '1/2,1/4', '1'][ww]:>8} {N/L**4:7.4f} {q1/N:8.3f} {q2/N:8.3f} {q1/N/L:10.3f}")
