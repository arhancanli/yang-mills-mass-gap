"""Sanity checks for ML2_PROOF.md. One program, floating point. NOT a proof.
A: graph recursion + telescoping identity of section 4 on random linear source recursions at two 'periods'.
B: level counting of section 7 on exact 2D Ising transfer spectra (2D version: one transverse side)."""
import numpy as np, math
rng = np.random.default_rng(7)
nrm = lambda M: np.linalg.norm(M, 2)
# ---------- A  (40 digits: the condition number of the products reaches 27^7)
import mpmath as mp
mp.mp.dps = 40
def fro(X): return mp.sqrt(sum(abs(v) ** 2 for v in X))
def rnd(a, b, size):
    X = mp.matrix(a, b)
    for i in range(a):
        for k in range(b): X[i, k] = mp.mpf(float(rng.normal()))
    return X * (mp.mpf(size) / fro(X))
def partA(trials, rate, use_cond=True):
    """step maps at two periods differ by g_j = 1e-2 * rate^j (relative). Returns identity error, |delta_m|/bound, |A_N-1|/bound, max |A_N-1|"""
    wi = wd = wA = big = mp.mpf(0)
    for _ in range(trials):
        n, q, M = 3, 5, int(rng.integers(4, 8)); K = 8
        Dd = mp.diag([27, 3, 1]); g = [mp.mpf(10) ** -2 * mp.mpf(rate) ** j for j in range(M)]
        S1, S2 = [], []
        for j in range(M):
            B = mp.eye(n)
            for a in range(n):
                for b in range(a + 1, n): B[a, b] = mp.mpf(0.1 * float(rng.normal()))
            parts = [rnd(n, n, .005), rnd(n, q, .005), rnd(q, n, 1), rnd(q, q, .05)]     # b(c), b(R), C, Q : margins of Assumptions 17.6 with C_m=1.3, K=8
            S1.append((B, *parts)); S2.append((B, *[X + rnd(X.rows, X.cols, float(1)) * (g[j] * fro(X)) for X in parts]))
        def run(S):
            Y = mp.zeros(q, n); Ds = [None] * M
            for j in range(M - 1, -1, -1):
                B, b1, b2, C, Q = S[j]; D = B * Dd + b1 + b2 * Y; Y = (C * Dd + Q * Y) * D ** -1; Ds[j] = D
            return Ds
        D1, D2 = run(S1), run(S2); P1 = P2 = mp.eye(n); tot = mp.zeros(n); bound = mp.mpf(0)
        for j in range(M):
            dl = (D1[j] - D2[j]) * D2[j] ** -1; tot += P1 * dl * P2 ** -1; sg = 8 * sum(g[j:])
            wd = max(wd, fro(dl) / sg); bound += (fro(P1) * fro(P2 ** -1) if use_cond else 1) * sg
            P1, P2 = P1 * D1[j], P2 * D2[j]
        A = P1 * P2 ** -1 - mp.eye(n); wi = max(wi, fro(A - tot) / fro(A)); wA = max(wA, fro(A) / bound); big = max(big, fro(A))
    return [float(v) for v in (wi, wd, wA, big)]
a = partA(60, 1e-3); a2 = partA(60, 1.0); a3 = partA(60, 1.0, use_cond=False)
print("A  fast decay (as in section 4): identity err %.1e, |delta|/bound %.4f, |A-1|/bound %.4f, max|A-1| %.1e" % tuple(a))
print("A' planted, no decay in m:       identity err %.1e, |delta|/bound %.4f, |A-1|/bound %.4f, max|A-1| %.1e" % tuple(a2))
print("A'' same, condition number left out of the bound: |A-1|/bound %.2f" % a3[2])
# ---------- B
def spec(n, beta, h):
    s = 1 - 2 * ((np.arange(2 ** n)[:, None] >> np.arange(n)) & 1).astype(float)
    if n == 1: ring = s[:, 0] * s[:, 0]
    else: ring = (s * np.roll(s, 1, axis=1)).sum(1)
    d = 0.5 * beta * ring + 0.5 * h * s.sum(1)
    T = np.exp(beta * (s @ s.T) + d[:, None] + d[None, :] - 2 * beta * n)
    e = np.linalg.eigvalsh(T)[::-1]; return np.clip(e, 0, None)
def partB(beta, h, ells, q=2):
    out = []
    for l in ells:
        e1, e2 = spec(l, beta, h), spec(2 * l, beta, h)
        x1, x2 = e1 ** l, e2 ** l                               # x_i(1), x_i(2), time unit l
        # reference energy 2*beta*n per step was subtracted linearly in n, so it stays extensive
        L1, L2 = x1[0], x2[0]; u, v = x1 / L1, x2 / L2
        ext = abs(math.log(L2) - 2 * math.log(L1))              # extensivity defect (2D: Lambda(2) = Lambda(1)^2)
        sym = abs(v.sum() - (u ** 2).sum())                     # s_1(2) = s_2(1)
        S, S2 = u.sum(), (v ** 2).sum()                         # cube numbers at l and 2l
        dl, d2 = (1 - u[:q]).sum(), (1 - v[:q] ** 2).sum(); tail = u[q:].sum()
        out.append((l, ext, sym, S, S2, dl, d2, tail))
        print("  l=%d ext %.1e sym %.1e S(l) %.5f S(2l) %.5f delta(l) %.2e delta(2l) %.2e tail %.1e" % out[-1])
    return out
print("B1 ordered, h=0 (two exact vacua):");           r1 = partB(0.70, 0.0, (2, 3, 4, 5, 6))
print("B2 ordered, tiny field (2 levels -> 1):");      r2 = partB(0.70, 4e-4, (2, 3, 4, 5, 6))
print("B3 planted: critical point (test must fail):"); r3 = partB(0.5 * math.log(1 + math.sqrt(2)), 0.0, (2, 3, 4, 5, 6))
r4 = None
print("B4 ordered, beta=0.9, h=0:"); r4 = partB(0.90, 0.0, (2, 3, 4, 5, 6))
rate = lambda r: max(r[-1][1] / r[-3][1], r[-1][2] / r[-3][2])      # decay of both defects from l=4 to l=6 (claim: exponential in l)
print("decay l=4 -> 6 of the defects: ordered %.3f, field %.3f, beta=0.9 %.3f, critical %.3f" % (rate(r1), rate(r2), rate(r4), rate(r3)))
ok1 = max(rate(r1), rate(r2), rate(r4)) < 0.3
ok2 = all(x[5] <= (2 / 3) * x[6] + 4 * (x[1] + x[2] + x[7]) for x in r1 + r2 + r4) and all(x[4] <= x[3] * math.exp(4 * x[1]) + 1e-12 for x in r1 + r2 + r4)
print("RESULT A ok:", a[0] < 1e-12 and a[1] < 1 and a[2] < 1, "| plant A' (maps differ by O(1) or more):", a2[3] > 1, "| plant A'' violates bound:", a3[2] > 1,
      "| B defects decay:", ok1, "| B contraction+monotone:", ok2, "| plant B3 (critical, no decay):", rate(r3) > 0.9)
