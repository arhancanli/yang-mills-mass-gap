"""Finite checks of the algebra in REPORT.md (numpy only, a few seconds).

X = Y x Z2^2 (finite set), G = Z2^2 acting on the second factor.
k = B B^T with B >= 0 entrywise and G-equivariant, so k >= 0, k has a
pointwise non-negative kernel and commutes with G.
Checks, for G-invariant partitions of X (lifts of partitions of Y):
  (a) Dc <= P                                  (Section 1)
  (b) Dc grows under refinement                 (Lemma 2)
  (c) F = -2 log E_pi[1/r_u]                    (Lemma 3)
  (d) F >= -log p0, p0 = Tr(k P_G)/Tr k         (Theorem 4)
and that (d) can fail for a partition that is NOT G-invariant, and fails
without the sign condition on the kernel.
"""
import numpy as np
rng = np.random.default_rng(1)
G = [(0, 0), (0, 1), (1, 0), (1, 1)]

def lift(ny):
    idx = lambda y, g: 4 * y + 2 * g[0] + g[1]
    perms = []
    for h in G:
        p = np.zeros(4 * ny, int)
        for y in range(ny):
            for g in G:
                p[idx(y, g)] = idx(y, ((g[0] + h[0]) % 2, (g[1] + h[1]) % 2))
        perms.append(p)
    return perms

def equivariant(B, perms):
    S = np.zeros_like(B)
    for p in perms:
        Pm = np.eye(len(p))[p]
        S += Pm @ B @ Pm.T
    return S

def quantities(k, cells):
    trk = np.trace(k); hs = np.linalg.norm(k)
    P = 2 * np.log(trk / hs)
    blocks = [k[np.ix_(c, c)] for c in cells]
    hsb = np.array([np.linalg.norm(b) for b in blocks])
    trb = np.array([np.trace(b) for b in blocks])
    Dc = 2 * np.log(hsb.sum() / hs)
    pi = trb / trk; r = trb / hsb
    return P, Dc, -2 * np.log((pi / r).sum())

worst = {'a': 1e9, 'b': 1e9, 'c': 0.0, 'd': 1e9}
viol_noninv = 0; viol_sign = 0
for trial in range(300):
    ny = rng.integers(3, 9)
    perms = lift(ny)
    B = rng.random((4 * ny, 4 * ny)) ** rng.integers(1, 6)
    B = equivariant(B, perms)
    k = B @ B.T
    PG = sum(np.eye(4 * ny)[p] for p in perms) / 4
    p0 = np.trace(k @ PG) / np.trace(k)
    # random partition of Y, lifted; and a refinement of it
    lab = rng.integers(0, rng.integers(1, ny + 1), ny)
    cells = [np.array([4 * y + j for y in range(ny) if lab[y] == c for j in range(4)])
             for c in np.unique(lab)]
    fine = [np.array([4 * y + j for j in range(4)]) for y in range(ny)]
    P, Dc, Fh = quantities(k, cells)
    _, Dcf, _ = quantities(k, fine)
    worst['a'] = min(worst['a'], P - Dc)
    worst['b'] = min(worst['b'], Dcf - Dc)
    worst['c'] = max(worst['c'], abs((P - Dc) - Fh))
    worst['d'] = min(worst['d'], (P - Dc) + np.log(p0))
    # non-invariant partition: singletons of X (finest possible): F = 0 there
    sing = [np.array([i]) for i in range(4 * ny)]
    Ps, Dcs, _ = quantities(k, sing)
    if (Ps - Dcs) + np.log(p0) < -1e-9:
        viol_noninv += 1
    # sign condition dropped: k = C C^T with C equivariant but signed
    C = equivariant(rng.standard_normal((4 * ny, 4 * ny)), perms)
    kk = C @ C.T
    p0s = np.trace(kk @ PG) / np.trace(kk)
    Pk, Dk, _ = quantities(kk, fine)
    if (Pk - Dk) + np.log(p0s) < -1e-9:
        viol_sign += 1

print("min (P - Dc)                 =", f"{worst['a']:.3e}", "(must be >= 0)")
print("min (Dc_fine - Dc)           =", f"{worst['b']:.3e}", "(must be >= 0)")
print("max |F - (-2 log E[1/r])|    =", f"{worst['c']:.3e}", "(must be ~0)")
print("min (F + log p0), G-inv cells=", f"{worst['d']:.3e}", "(must be >= 0)")
print("non-invariant cells violating F >= -log p0:", viol_noninv, "of 300")
print("signed kernels violating F >= -log p0     :", viol_sign, "of 300")
ok = worst['a'] > -1e-12 and worst['b'] > -1e-12 and worst['c'] < 1e-10 and worst['d'] > -1e-12
print("RESULT", "OK" if ok else "FAIL")
